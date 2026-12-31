"""Upsilon response with independent UL, A0, A1 and A2 cross sections.

Process standard compact histmaker shards. A shared four-POI truth grid serves
all three states. MC quantile training and its test fold retain the signed
production DY weights and the stitched branching-fraction-weighted signal.

Run prepare once, accumulate per MC sample, train once, fill per sample
(including data), and combine once. Each stage takes INPUT_SHARDS and OUTDIR.
In prepare, --detector-pt-edges fixes the detector cells directly and
--gen-pt-edges sets the measured truth grid used for the response and prior.
Both lists include their endpoints, with inf for the open last interval.
Set --abs-y-edges in prepare to measure separate folded rapidity intervals
at detector and generator level. With multiple bins the output generator
axes are resonance, pT, |Y|, helicity. The physical signed angles are preserved.
For the joint barrel/highPT selection, use the original two-category shards and
set --highpt-absy-min to the shared boundary between the two trigger categories.
combine --gen-source takes the directory containing the unfiltered gen/ replicas.
For fixed |phi|/pi bands, use train --fold-abs-phi --n-costheta-bins N.
Pass --abs-phi-edges-over-pi 0 .25 .375 .5 .625 .75 1 to split the central bands.
The fitted index within each cell is the signed polar quantile times the number
of azimuth bins, plus the azimuth bin. Fill and combine read both bin counts
from the saved angular map.
To repeat with a rotated reconstructed azimuth, run train in a new OUTDIR
with --training-directory pointing to the first OUTDIR and --phi-origin in radians,
then fill and combine using that new OUTDIR. All helicity cross sections include
the physical dimuon branching fraction and use the original Collins–Soper axes.
For fixed |φ|/π bands with conditional cosθ quantiles, train with --fold-abs-phi.
"""

import argparse
import hashlib
import json
from pathlib import Path

import h5py
import numpy as np
import uproot
from scipy import linalg

from build_upsilon_quantiles import (
    BR_MUMU,
    MC,
    PT_SCAN,
    FINE,
    MASS_EDGES,
    AngularMap,
    DetectorCells,
    chunks,
    fold,
    fine_coordinates,
    inputs,
    quantile_histogram,
)
from wremnants.upsilon_samples import PB_PER_GEN_WEIGHT
from upsilon_refined_templates import background_samples, combine_backgrounds, fill_background

PROCESS = ("Y1S", "Y2S", "Y3S", "DY2to10", "DY10to50", "UpsilonFeedIn")
HELICITY = ("UL", "A0", "A1", "A2")
# Nested grid provides alternative common truth binnings without another event scan.
FINE_PT = np.array([13.0, 20.0, 21.0, 22.5, 24.0, 26.0, 28.0, 30.5, 34.0, 39.0, np.inf])
PILOT_PT = np.array([13.0, 20.0, 26.0, 39.0, np.inf])
NQ = 4
NS = 3
BARREL_ABSY = np.array([0., 1.4])
DY_INDEX = {"dy2to10": 3, "dy10to50": 4}


def pt_edges(values, start=None):
    edges = np.asarray(values, dtype=float)
    if (edges.ndim != 1 or len(edges) < 2 or edges[0] < 0 or not np.all(np.diff(edges) > 0)
            or edges[-1] != np.inf or (start is not None and edges[0] != start)):
        raise ValueError(f"Invalid pT edges {edges}, expected increasing nonnegative edges ending at infinity")
    return edges


def category_mask(cat, y, regions, absolute):
    if regions is None:
        return cat == 1
    rapidity = np.abs(y) if absolute else y
    mask = np.zeros(cat.shape, dtype=bool)
    for category, lower, upper in regions:
        mask |= (cat == category) & (rapidity >= lower) & (rapidity < upper)
    return mask


def make_cells(source, directory, detector_pt=None, generator_pt=None, abs_y_edges=None, highpt_absy_min=None):
    scan = PT_SCAN if detector_pt is None else pt_edges(detector_pt, start=13.)
    gen_edges = PILOT_PT if generator_pt is None else pt_edges(generator_pt)
    # Store the measured truth grid plus finer intervals for independent MC tests
    # and for separating the subthreshold production contributing to the first bin.
    extra = np.r_[8, FINE_PT]
    fine_edges = np.union1d(gen_edges, extra[extra >= gen_edges[0]])
    absy = BARREL_ABSY if abs_y_edges is None else np.asarray(abs_y_edges, dtype=float)
    if len(absy) < 2 or absy[0] != 0 or not np.all(np.diff(absy) > 0):
        raise ValueError("The |Y| edges must increase strictly from zero")
    if highpt_absy_min is not None:
        if highpt_absy_min not in absy[1:-1] or absy[-1] > 2.4:
            raise ValueError("The highPT boundary must be an internal |Y| edge, with acceptance up to 2.4")
    elif absy[-1] > 1.4:
        raise ValueError("Barrel-only shards cover |Y| up to 1.4")
    absolute = abs_y_edges is not None
    intervals = list(zip(absy[:-1], absy[1:])) if absolute else [(-1.4, 1.4)]
    regions = [(2 if highpt_absy_min is not None and lo >= highpt_absy_min else 1, lo, hi)
               for lo, hi in intervals]
    count = np.zeros((len(absy) - 1, len(scan) - 1, len(MASS_EDGES) - 1), dtype=np.int64)
    for a in chunks(inputs(source, "data"), ["cat", "pt", "mass", "y"]):
        mask = category_mask(a["cat"], a["y"], regions, absolute)
        pc = np.searchsorted(scan, a["pt"][mask], side="right") - 1
        mc = np.searchsorted(MASS_EDGES, a["mass"][mask], side="right") - 1
        yc = np.searchsorted(absy, np.abs(a["y"][mask]), side="right") - 1
        np.add.at(count, (yc, pc, mc), 1)
    if detector_pt is None:
        edges = [0, 1]
        start = 1
        for stop in range(2, len(scan)):
            if np.min(count[:, start:stop].sum(axis=1)) > 500:
                edges.append(stop)
                start = stop
        if len(edges) < 3:
            raise ValueError("Underpopulated signal region")
        edges[-1] = len(scan) - 1
    else:
        edges = np.arange(len(scan))
    counts = np.stack([count[:, a:b].sum(axis=1) for a, b in zip(edges, edges[1:])], axis=1).ravel()
    if counts.sum() != count.sum() or (detector_pt is None and counts.min() <= 500):
        raise ValueError("Inconsistent detector partition")
    rows = np.array(
        [
            [cat, yl, yh, scan[a], scan[b], m]
            for cat, yl, yh in regions
            for a, b in zip(edges, edges[1:])
            for m in range(len(MASS_EDGES) - 1)
        ]
    )
    np.savez(
        directory / "detector_cells.npz",
        cells=rows,
        data_counts=counts,
        pt_edges=scan[edges],
        gen_pt_edges=gen_edges,
        fine_gen_pt_edges=fine_edges,
        gen_absy_edges=absy,
        absolute_rapidity=abs_y_edges is not None,
    )
    print(
        "Barrel detector pT edges",
        scan[edges],
        "minimum occupancy",
        counts.min(),
        flush=True,
    )


def sample_chunks(source, sample, columns, detector=None):
    sig = sample in PB_PER_GEN_WEIGHT
    names = list(
        dict.fromkeys(
            [
                "cat",
                "pt",
                "y",
                "mass",
                "costheta",
                "phi",
                "event",
                "weight",
                *(["matched", "state"] if sig else []),
                *columns,
            ]
        )
    )
    regions = None if detector is None else np.unique(detector.cells[:, :3], axis=0)
    absolute = detector is not None and detector.absolute_rapidity
    for a in chunks(inputs(source, sample), names):
        selected = category_mask(a["cat"], a["y"], regions, absolute)
        if sig:
            selected &= a["matched"] & (a["state"] >= 1) & (a["state"] <= 3)
        if not np.any(selected):
            continue
        a = {k: v[selected] for k, v in a.items()}
        w = a["weight"].astype(float)
        if sig:
            w *= PB_PER_GEN_WEIGHT[sample] * BR_MUMU[a["state"]]
        if not np.all(np.isfinite(w)):
            raise ValueError("Nonfinite weights")
        yield a, w


def accumulate(source, directory, sample):
    with np.load(directory / "detector_cells.npz") as f:
        cells = DetectorCells(f["cells"], absolute_rapidity=bool(f.get("absolute_rapidity", False)))
    fine = np.zeros((2, len(cells.cells), FINE, FINE))
    var = np.zeros_like(fine[0])
    for a, w in sample_chunks(source, sample, [], cells):
        cell = cells.cell_index(a["cat"], a["pt"], a["y"], a["mass"])
        if np.any(cell < 0):
            raise ValueError("Selected candidate outside barrel detector grid")
        ic, _ = fine_coordinates(a["costheta"], -1.0, 1.0, FINE)
        ip, _ = fine_coordinates(
            (a["phi"] + np.pi) % (2 * np.pi) - np.pi, -np.pi, np.pi, FINE
        )
        which = fold(a["event"])
        np.add.at(fine, (which, cell, ic, ip), w)
        test = which == 1
        np.add.at(var, (cell[test], ic[test], ip[test]), w[test] ** 2)
    with h5py.File(directory / f"training_{sample}.hdf5", "w") as out:
        out.create_dataset("fine", data=fine, compression="lzf")
        out.create_dataset("holdout_sumw2", data=var, compression="lzf")
    print(sample, np.sum(fine), flush=True)


def angular_flatness(histogram, folded):
    """RMS relative to equal cosθ counts within a band, or to all-bin equality."""
    axes = 1 if folded else (1, 2)  # cell × cosθ quantile × φ band
    mean = histogram.mean(axis=axes, keepdims=True)
    if np.any(mean <= 0):
        raise ValueError("Angular occupancy has a nonpositive normalization")
    return np.sqrt(np.mean((histogram / mean - 1) ** 2, axis=(1, 2)))


def train(directory, training, phi_origin, fold_abs_phi=False, n_costheta_bins=NQ, abs_phi_edges_over_pi=None):
    if fold_abs_phi and phi_origin != 0.0:
        raise ValueError("Fixed |φ|/π bands require an unshifted azimuth")
    with np.load(training / "detector_cells.npz") as f:
        cells, data_counts = f["cells"], f["data_counts"]
        gen_pt = f.get("gen_pt_edges", PILOT_PT)
        fine_pt = f.get("fine_gen_pt_edges", FINE_PT)
        absy = f.get("gen_absy_edges", BARREL_ABSY)
        absolute_rapidity = bool(f.get("absolute_rapidity", False))
    fine = np.zeros((2, len(cells), FINE, FINE))
    var = np.zeros_like(fine[0])
    for sample in MC:
        with h5py.File(training / f"training_{sample}.hdf5") as src:
            fine += src["fine"][:]
            var += src["holdout_sumw2"][:]
    # Rotating by an integer number of physical fine bins is exact, including
    # signed event weights. Physical generator angles and helicity axes stay fixed.
    offset = phi_origin * FINE / (2 * np.pi)
    if not np.isclose(offset, np.round(offset), atol=1.0e-9, rtol=0.0):
        raise ValueError(
            "The chosen azimuthal origin must coincide with a training bin edge"
        )
    if offset:
        fine = np.roll(fine, -round(offset), axis=-1)
        var = np.roll(var, -round(offset), axis=-1)
    if abs_phi_edges_over_pi is not None and not fold_abs_phi:
        raise ValueError("Explicit |φ|/π edges apply to folded azimuth only")
    nphi = NQ if abs_phi_edges_over_pi is None else len(abs_phi_edges_over_pi) - 1
    options = dict(fold_abs_phi=fold_abs_phi, n_costheta_bins=n_costheta_bins,
                   abs_phi_edges_over_pi=abs_phi_edges_over_pi, absolute_rapidity=absolute_rapidity)
    testmap = AngularMap.train(cells, MASS_EDGES, fine[0], nphi, **options)
    held = quantile_histogram(fine[1], testmap)
    eff = held.sum(axis=(1, 2)) ** 2 / quantile_histogram(var, testmap).sum(axis=(1, 2))
    rms = angular_flatness(held, fold_abs_phi)
    model = AngularMap.train(cells, MASS_EDGES, fine.sum(axis=0), nphi, **options)
    with h5py.File(directory / "angular_map.hdf5", "w") as out:
        out.attrs["phi_origin_rad"] = phi_origin
        out.attrs["absolute_rapidity"] = absolute_rapidity
        out.attrs["n_costheta_bins"] = model.n_costheta_bins
        out.attrs["n_phi_bins"] = model.n_phi_bins
        if fold_abs_phi:
            out.attrs["phi_binning"] = "fixed_abs_phi_over_pi"
            out["abs_phi_edges_over_pi"] = model.abs_phi_edges_over_pi
        else:
            out["phi_cdf"] = model.phi_cdf
        for name, values in (
            ("gen_pt_edges", gen_pt),
            ("gen_absy_edges", absy),
            ("detector_absy_edges", absy),
            ("fine_gen_pt_edges", fine_pt),
            ("cells", cells),
            ("data_counts", data_counts),
            ("mass_edges", MASS_EDGES),
            ("costheta_cdf", model.costheta_cdf),
            ("heldout_quantile_pb", held),
            ("heldout_effmc", eff),
            ("heldout_fractional_rms", rms),
        ):
            out[name] = values
    print("heldout RMS median/worst", np.median(rms), rms.max(), flush=True)


def basis(c, phi):
    sin2 = np.maximum(0.0, 1.0 - c * c)
    mixed = 2 * c * np.sqrt(sin2) * np.cos(phi)
    transverse = sin2 * np.cos(2 * phi)
    return 0.75 * np.stack(
        (1.0 + c * c, 0.5 * (1.0 - 3 * c * c), mixed, 0.5 * transverse), axis=-1
    )


def projectors(c, phi):
    """csAngularMoments for UL, 0, 1 and 2 in theoryTools.hpp."""
    sin2 = np.maximum(0.0, 1.0 - c * c)
    return np.stack(
        (
            np.ones_like(c),
            4.0 - 10.0 * c * c,
            10 * c * np.sqrt(sin2) * np.cos(phi),
            10 * sin2 * np.cos(2 * phi),
        ),
        axis=-1,
    )


def verify_angular_basis():
    # Integrate each normalized angular factor against its four projectors.
    c, weights = np.polynomial.legendre.leggauss(12)
    c, phi = np.meshgrid(c, np.arange(16) * 2 * np.pi / 16, indexing="ij")
    angular = basis(c, phi)
    response = np.einsum("cpk,cpl,c->kl", projectors(c, phi), angular, weights / 32.0)
    np.testing.assert_allclose(response, np.eye(4), atol=1e-13)
    np.testing.assert_allclose(
        angular[:, :, 0] + 2.0 / 3 * angular[:, :, 1], 1.0, atol=2e-15
    )
    return float(np.max(abs(response - np.eye(4))))


def signal_prefiring_metadata(paths):
    """Require a common detector weight prescription across a signal sample."""
    prescriptions = set()
    for path in paths:
        with uproot.open(path, handler=uproot.source.file.MemmapSource) as root:
            meta = json.loads(str(root["metadata"]))
            info = meta.get("signal_muon_prefiring")
            if info is None and meta.get("native_prefiring"):
                info = {"source": "native"}
            names = meta.get("syst_weight_names", [])
            if bool(info) != bool(names) or len(set(names)) != len(names):
                raise ValueError(f"Inconsistent signal detector-weight metadata in {path}")
            prescriptions.add(json.dumps([info, names], sort_keys=True))
    if len(prescriptions) != 1:
        raise ValueError("Signal shards have inconsistent prefiring weights")
    return json.loads(prescriptions.pop())


def fill(source, directory, sample):
    lookup = AngularMap.load(directory / "angular_map.hdf5")
    with h5py.File(directory / "angular_map.hdf5") as mapping:
        fine_pt = np.array(mapping.get("fine_gen_pt_edges", FINE_PT))
        absy = np.array(mapping.get("gen_absy_edges", BARREL_ABSY))
        gen_pt = np.array(mapping.get("gen_pt_edges", PILOT_PT))
    ny = len(absy) - 1
    nc, nr = len(fine_pt) - 1, len(lookup.cells) * lookup.n_costheta_bins * lookup.n_phi_bins
    counts = np.zeros((2, len(PROCESS), nr))
    variances = np.zeros_like(counts)
    signal = np.zeros((2, NS, nc, ny, 4, nr))
    data = np.zeros(nr, dtype=int)
    strip = np.zeros((NS, nc, ny))
    feedin = np.zeros((NS, 2))
    inside_old_data = 0
    is_sig = sample in PB_PER_GEN_WEIGHT
    gen = ["genpt", "geny", "gencostheta", "genphi"] if is_sig else []
    prefiring, variations = signal_prefiring_metadata(inputs(source, sample)) if is_sig else (None, [])
    if prefiring:
        gen += ["prefireNom", "systWeights"]
        nt = len(gen_pt) - 1
        varied_counts = np.zeros((len(variations), len(PROCESS), nr))
        # Keep each helicity component contiguous for sparse event-level filling.
        varied_response = np.zeros((len(variations), 4, NS * nt * ny * nr))
    for a, weights in sample_chunks(source, sample, gen, lookup):
        det, u, v = lookup.indices(
            *(a[k] for k in ("cat", "pt", "y", "mass", "costheta", "phi"))
        )
        if np.any(det < 0):
            raise ValueError("Selected candidate outside detector grid")
        r = (det * lookup.n_costheta_bins + u) * lookup.n_phi_bins + v
        if sample == "data":
            data += np.bincount(r, minlength=nr)
            inside_old_data += np.sum(np.abs(a["y"]) < 1.25)
            continue
        # A second event hash partitions the split-response test, independently
        # of the training/validation split used to quantify angular flatness.
        split = fold(a["event"] ^ np.uint64(0xDF900294D8F554A5))
        if is_sig:
            s = a["state"] - 1
            gy = np.abs(a["geny"])
            c = np.searchsorted(fine_pt, a["genpt"], side="right") - 1
            iy = np.searchsorted(absy, gy, side="right") - 1
            good = (iy >= 0) & (iy < ny) & (c >= 0) & (c < nc)
            proc = np.where(good, s, PROCESS.index("UpsilonFeedIn"))
            ang = basis(a["gencostheta"][good], a["genphi"][good])
            if prefiring:
                central = a["prefireNom"]
                varied = np.stack(a["systWeights"])
                if (varied.shape != (len(central), len(variations))
                        or not np.all(np.isfinite(varied))
                        or not np.all(np.isfinite(central) & (central > 0) & (central <= 1))):
                    raise ValueError(f"Invalid signal prefiring weights in {sample}")
                igen = np.searchsorted(gen_pt, a["genpt"][good], side="right") - 1
                response_index = np.ravel_multi_index(
                    (s[good], igen, iy[good], r[good]), (NS, nt, ny, nr))
                reco_index = proc * nr + r
                for j, shifted in enumerate(varied.T):
                    delta = weights * (shifted - central)
                    changed = delta != 0
                    np.add.at(varied_counts[j].reshape(-1), reco_index[changed], delta[changed])
                    changed_good = changed[good]
                    dg = delta[good][changed_good]
                    chosen = response_index[changed_good]
                    for h, component in enumerate(ang[changed_good].T):
                        np.add.at(varied_response[j, h], chosen, dg * component)
                weights = weights * central
            # Categorize pT feed-in even when the same event also fails rapidity.
            np.add.at(feedin, (s[~good], (c[~good] < 0).astype(int)), weights[~good])
            edge = good & (gy >= 1.25)
            np.add.at(strip, (s[edge], c[edge], iy[edge]), weights[edge])
            w = weights[good]
            if not np.isfinite(ang).all():
                raise ValueError("Selected, matched signal lacks finite preFSR angles")
            # Aggregate one column at a time to avoid an event x detector tensor.
            idx = np.ravel_multi_index(
                (split[good], s[good], c[good], iy[good], r[good]), (2, NS, nc, ny, nr)
            )
            for h, angular_weight in enumerate(ang.T):
                signal[..., h, :] += np.bincount(
                    idx, weights=w * angular_weight, minlength=2 * NS * nc * ny * nr
                ).reshape(2, NS, nc, ny, nr)
        else:
            proc = np.full(len(r), DY_INDEX[sample])
        idx = (split * len(PROCESS) + proc) * nr + r
        counts += np.bincount(idx, weights=weights, minlength=counts.size).reshape(
            counts.shape
        )
        variances += np.bincount(
            idx, weights=weights**2, minlength=counts.size
        ).reshape(counts.shape)
    outpath = directory / f"fill_{sample}.hdf5"
    with h5py.File(outpath.with_suffix(".part"), "w") as out:
        for name, array in (
            ("nominal_pb", counts),
            ("sumw2_pb2", variances),
            ("response", signal.squeeze(axis=3) if ny == 1 else signal),
            ("data", data),
            ("gen_rapidity_strip_selected_pb", strip.squeeze(axis=2) if ny == 1 else strip),
            ("feedin_pb", feedin),
        ):
            out.create_dataset(name, data=array, compression="lzf")
        out.attrs["inside_original_barrel_data"] = int(inside_old_data)
        out.attrs["fine_gen_pt_edges"] = fine_pt
        out.attrs["gen_absy_edges"] = absy
        out.attrs["map_sha256"] = hashlib.sha256(
            (directory / "angular_map.hdf5").read_bytes()
        ).hexdigest()
        if prefiring:
            out.attrs["signal_muon_prefiring"] = json.dumps(prefiring, sort_keys=True)
            out.attrs["signal_prefiring_names"] = json.dumps(variations)
            out.create_dataset("signal_prefiring_delta_pb", data=varied_counts, compression="lzf")
            response_group = out.create_group("signal_prefiring_response_pb")
            for name, values in zip(variations, varied_response):
                array = values.reshape(4, NS, nt, ny, nr).transpose(1, 2, 3, 0, 4)
                response_group.create_dataset(name, data=array.squeeze(axis=2) if ny == 1 else array,
                                              compression="lzf")
    outpath.with_suffix(".part").replace(outpath)
    print(sample, counts.sum(), data.sum(), flush=True)


def prior(source, fine_pt=FINE_PT, absy=BARREL_ABSY):
    # Re-evaluate the official normalization in the requested rapidity domain
    # using the unfiltered Pythia sample, including the generator-only strip.
    strata, xsecs = {}, {}
    npt = len(fine_pt) - 1
    ny = len(absy) - 1
    for path in sorted((source / "gen").glob("gen_*.csv.json")):
        meta = json.loads(path.read_text())
        a = np.genfromtxt(path.with_suffix(""), delimiter=",", names=True)
        if len(a) != meta["decays"] or not np.isfinite(a["weight"]).all():
            raise ValueError(f"Incomplete generator replica {path}")
        state = a["state"].astype(int)
        w = a["weight"] * BR_MUMU[state] * meta["sigma_pb"] / meta["sumw"]
        y = np.abs(a["y"])
        pt = np.searchsorted(fine_pt, a["pt"], side="right") - 1
        iy = np.searchsorted(absy, y, side="right") - 1
        inside = (pt >= 0) & (pt < npt) & (iy >= 0) & (iy < ny)
        i = np.ravel_multi_index((state[inside] - 1, pt[inside], iy[inside]), (NS, npt, ny))
        c, phi = a["costheta"][inside], a["phi"][inside]
        # Moment projectors yield (UL, H0, H1, H2) in the repository convention.
        components = [*projectors(c, phi).T, (y[inside] >= 1.25).astype(float)]
        moments = np.stack(
            [
                np.bincount(i, weights=w[inside] * p, minlength=NS * npt * ny)
                for p in components
            ],
            axis=-1,
        ).reshape(NS, npt, ny, 5)
        key = tuple(meta["pthat"])
        strata.setdefault(key, []).append(moments)
        xsecs.setdefault(key, []).append(meta["sigma_pb"])
    if len(strata) != 7 or not all(len(rep) == 4 for rep in strata.values()):
        raise ValueError("Incomplete unfiltered generator production")
    norm = sum(np.mean(xs) for xs in xsecs.values())
    mean = sum(np.mean(rep, axis=0) for rep in strata.values())
    frac = mean / norm
    norm_scale = 658100.0 / norm
    covariance = np.zeros((NS * npt * ny, NS * npt * ny))
    for key, rep in strata.items():
        total = np.array(rep)[..., 0].reshape(len(rep), -1)
        # Normalize differential yields to the same McM scale as the response.
        residual = total - np.outer(xsecs[key], frac[..., 0].ravel())
        covariance += np.cov(residual, rowvar=False) * norm_scale**2 / len(rep)
    if ny == 1:
        mean = mean.squeeze(axis=2)
    return mean * norm_scale, covariance


def merge_pt(x, edges, axis, fine_pt=FINE_PT):
    np.testing.assert_equal([edges[0], edges[-1]], [fine_pt[0], fine_pt[-1]])
    np.testing.assert_equal(x.shape[axis], len(fine_pt) - 1)
    start = np.searchsorted(fine_pt, edges[:-1])
    np.testing.assert_equal(fine_pt[start], edges[:-1])
    return np.add.reduceat(x, start, axis=axis)


def diagnostics(signal, counts, edges, fine_pt=FINE_PT, absy=BARREL_ABSY):
    design = merge_pt(signal, edges, axis=2, fine_pt=fine_pt)
    physical_shape = design.shape[1:-1]
    design = design.reshape(2, -1, design.shape[-1])
    mu = counts.sum(axis=(0, 1))
    half_yield = counts.sum(axis=(1, 2))
    design = design / np.sqrt(mu)
    mean = design.sum(axis=0)
    diff = (design[0] / half_yield[0] - design[1] / half_yield[1]) * (
        half_yield.sum() / 2
    )
    lengths = np.linalg.norm(mean, axis=1)
    mean = mean / lengths[:, None]
    diff = diff / lengths[:, None]
    g = mean @ mean.T
    split, vec = linalg.eigh(diff @ diff.T, g, subset_by_index=[len(g) - 1, len(g) - 1])
    eig = linalg.eigvalsh(g)
    dominant = np.argsort(np.abs(vec[:, 0]))[-4:][::-1]
    y_labels = [""] if len(absy) == 2 else [f" |Y| {a:g}-{b:g}" for a, b in zip(absy, absy[1:])]
    names = [
        f"{s+1}S pT {pl:g}-{ph:g}{ylabel} {h}"
        for s in range(NS)
        for pl, ph in zip(edges, edges[1:])
        for ylabel in y_labels
        for h in HELICITY
    ]
    # Fisher information from Poisson data per unit luminosity for H_i / sigma_ref,
    # profiled over every other cross-section parameter. Undo the conditioning scale.
    inv = linalg.solve(g, np.eye(len(g)), assume_a="pos")
    profile_info = lengths**2 / inv.diagonal()
    profiled_split = np.linalg.norm(inv @ diff, axis=1) / np.sqrt(inv.diagonal())
    return dict(
        gen_pt_GeV=[float(x) if np.isfinite(x) else None for x in edges],
        rank=int(np.sum(eig > eig[-1] * 1.0e-12)),
        columns=len(eig),
        condition=float(np.sqrt(eig[-1] / eig[0])),
        split_fraction=float(np.sqrt(split[0])),
        worst_split_components=[names[i] for i in dominant],
        profiled_info_per_inv_pb=profile_info.reshape(physical_shape).tolist(),
        split_on_profiled_direction=profiled_split.reshape(physical_shape).tolist(),
    )


def combine(source, directory):
    basis_error = verify_angular_basis()
    fsum = {}
    signal_prescriptions = set()
    map_hash = hashlib.sha256((directory / "angular_map.hdf5").read_bytes()).hexdigest()
    with h5py.File(directory / "angular_map.hdf5") as mapping:
        fine_pt = np.array(mapping.get("fine_gen_pt_edges", FINE_PT))
        edges = np.array(mapping.get("gen_pt_edges", PILOT_PT))
        absy = np.array(mapping.get("gen_absy_edges", BARREL_ABSY))
        absolute_rapidity = bool(mapping.attrs.get("absolute_rapidity", False))
    for sample in ["data", *MC]:
        with h5py.File(directory / f"fill_{sample}.hdf5") as f:
            np.testing.assert_array_equal(f.attrs.get("fine_gen_pt_edges", FINE_PT), fine_pt)
            np.testing.assert_array_equal(f.attrs.get("gen_absy_edges", BARREL_ABSY), absy)
            if f.attrs["map_sha256"] != map_hash:
                raise ValueError(f"{sample} uses a different angular map")
            if sample == "data":
                old_data = int(f.attrs["inside_original_barrel_data"])
            if sample in PB_PER_GEN_WEIGHT:
                signal_prescriptions.add((f.attrs.get("signal_muon_prefiring"),
                                          f.attrs.get("signal_prefiring_names")))
            for key in f:
                if key == "signal_prefiring_response_pb":
                    continue  # Combine one varied response at a time below.
                if key not in fsum:
                    fsum[key] = f[key][:]
                else:
                    fsum[key] += f[key][:]
    if len(signal_prescriptions) != 1:
        raise ValueError("Signal samples use different prefiring prescriptions")
    prefiring, label_json = signal_prescriptions.pop()
    counts, variances, signal, data = (
        fsum[k] for k in ("nominal_pb", "sumw2_pb2", "response", "data")
    )
    np.testing.assert_allclose(
        (signal[..., 0, :] + (2 / 3) * signal[..., 1, :]).sum(axis=tuple(range(2, signal.ndim - 2))),
        counts[:, :NS, :],
        rtol=2e-11,
        atol=1e-12,
    )
    prior_moments, cov = prior(source, fine_pt, absy)
    truth = merge_pt(prior_moments, edges, axis=1, fine_pt=fine_pt)
    sigma = truth[..., 0]
    npt = len(edges) - 1
    merge = np.zeros((npt, len(fine_pt) - 1))
    fine_bin = np.searchsorted(edges, fine_pt[:-1], side="right") - 1
    merge[fine_bin, np.arange(len(fine_bin))] = 1.0
    cov_merge = np.kron(np.eye(NS), np.kron(merge, np.eye(len(absy) - 1)))
    grouped_signal = merge_pt(signal.sum(axis=0), edges, axis=1, fine_pt=fine_pt)
    matrix = grouped_signal / sigma[..., None, None]
    np.testing.assert_allclose(
        (sigma[..., None] * (matrix[..., 0, :] + 2 / 3 * matrix[..., 1, :])).sum(
            axis=tuple(range(1, sigma.ndim))
        ),
        counts.sum(axis=0)[:NS],
        rtol=2e-11,
        atol=1e-12,
    )
    with h5py.File(directory / "angular_map.hdf5") as lookup:
        cells = lookup["cells"][:]
        data_count = lookup["data_counts"][:]
        rms = lookup["heldout_fractional_rms"][:]
        phi_origin = float(lookup.attrs.get("phi_origin_rad", 0.0))
        phi_binning = lookup.attrs.get("phi_binning", "signed_phi_quantiles")
        folded = phi_binning == "fixed_abs_phi_over_pi"
        abs_phi_edges = lookup["abs_phi_edges_over_pi"][:] if folded else None
        nphi = lookup["costheta_cdf"].shape[1]
        ncostheta = int(lookup.attrs.get("n_costheta_bins", nphi))
    np.testing.assert_equal(data.reshape(len(cells), ncostheta*nphi).sum(axis=1), data_count)
    path = directory / "barrel_response.hdf5"
    with h5py.File(path.with_suffix(".part"), "w") as out:
        for k, x in (
            ("gen_pt_edges", edges),
            ("gen_absy_edges", absy),
            ("detector_absy_edges", absy),
            ("fine_gen_pt_edges", fine_pt),
            ("reference_ul_pb", sigma),
            ("response_per_pb", matrix),
            ("nominal_pb", counts.sum(axis=0)),
            ("sumw2_pb2", variances.sum(axis=0)),
            ("data", data),
            ("detector_cells", cells),
            ("gen_moment_estimates_pb", truth[..., :4]),
            ("reference_ul_cov_pb2", cov_merge @ cov @ cov_merge.T),
            ("reference_strip_pb", truth[..., 4]),
            (
                "selected_strip_pb",
                merge_pt(fsum["gen_rapidity_strip_selected_pb"], edges, 1, fine_pt),
            ),
        ):
            out.create_dataset(k, data=x, compression="lzf")
        out.attrs.update(
            n_costheta_bins=ncostheta,
            n_phi_bins=nphi,
            map_sha256=map_hash,
            gen_absy_max=absy[-1],
            absolute_rapidity=absolute_rapidity,
            phi_origin_rad=phi_origin,
            phi_binning=phi_binning,
            processes=json.dumps(PROCESS),
            helicity_order=json.dumps(HELICITY),
            fit_model="mu = sum_s,b,h H_sbh [pb] * response_per_pb[s,b,h,:] + Y feed-in + DY",
        )
        if ncostheta == nphi:
            out.attrs["nquantiles"] = nphi
        if folded:
            out["abs_phi_edges_over_pi"] = abs_phi_edges
        if prefiring:
            out.attrs["signal_muon_prefiring"] = prefiring
            delta_pb = fsum["signal_prefiring_delta_pb"]
            variations = json.loads(label_json)
            response_group = out.create_group("signal_prefiring_response_per_pb")
            shifts = out.create_group("detector_systematics_pb")
            signal_procs = {i: shifts.create_group(proc) for i, proc in enumerate(PROCESS)
                            if i < NS or proc == "UpsilonFeedIn"}
            for i, name in enumerate(variations):
                delta = np.zeros_like(matrix)
                for sample in PB_PER_GEN_WEIGHT:
                    with h5py.File(directory / f"fill_{sample}.hdf5") as signal_file:
                        delta += signal_file["signal_prefiring_response_pb"][name][:]
                delta /= sigma[..., None, None]
                ref = sigma[..., None] * np.array([1., 2. / 3, 0., 0.])
                reference_shift = np.einsum("sk,skr->sr", ref.reshape(NS, -1), delta.reshape(NS, -1, len(data)))
                np.testing.assert_allclose(reference_shift, delta_pb[i, :NS], rtol=1e-8, atol=1e-13)
                response_group.create_dataset(name, data=delta, compression="lzf")
                for iproc, group in signal_procs.items():
                    group.create_dataset(name, data=delta_pb[i, iproc], compression="lzf")
    path.with_suffix(".part").replace(path)
    mu = counts.sum(axis=(0, 1))
    if np.any(mu <= 0):
        raise ValueError("Nonpositive nominal detector expectation")
    mc = mu.reshape(len(cells), ncostheta, nphi)
    flatness = angular_flatness(mc, folded)
    trials = [PILOT_PT, np.r_[13, 20, 24, 26, 34, 39, np.inf], FINE_PT] if (
        np.array_equal(fine_pt, FINE_PT) and np.array_equal(edges, PILOT_PT)
    ) else [edges]
    report = dict(
        processes=list(PROCESS),
        data=int(data.sum()),
        old_barrel_data=old_data,
        phi_origin_rad=phi_origin,
        phi_binning=phi_binning,
        n_costheta_bins=ncostheta,
        n_phi_bins=nphi,
        occupancy_target="equal cosθ quantiles within each φ band" if folded else "equal angular-bin yields",
        max_angular_factor_projector_identity_error=basis_error,
        n_detector_cells=len(cells),
        n_detector_bins=len(mu),
        min_data_per_cell=int(data_count.min()),
        min_data_per_angular_bin=int(data.min()),
        detector_pt_GeV=np.unique(cells[:, 3]).tolist() + [None],
        abs_y_edges=absy.tolist(),
        min_expectation_pb=float(mu.min()),
        total_nominal_pb=counts.sum(axis=(0, 2)).tolist(),
        median_worst_holdout_cell_rms=[float(np.median(rms)), float(rms.max())],
        median_worst_event_cell_rms=[float(np.median(flatness)), float(flatness.max())],
        selected_feed_in_pb=fsum["feedin_pb"].tolist(),
        feed_in_columns=[f"outside |Y| and pT>={edges[0]:g}", f"pT below {edges[0]:g}"],
        fraction_generator_in_strip=(truth[..., 4] / sigma).tolist(),
        selected_in_strip_pb=merge_pt(
            fsum["gen_rapidity_strip_selected_pb"], edges, 1, fine_pt
        ).tolist(),
        nominal_generator_rate_pb=sigma.tolist(),
        generator_grid_trials=[diagnostics(signal, counts, e, fine_pt, absy) for e in trials],
    )
    if folded:
        report["abs_phi_edges_over_pi"] = abs_phi_edges.tolist()
    if np.all(cells[:, 0] == 1):
        report["added_rapidity_strip_data"] = int(data.sum() - old_data)
    else:
        report["detector_category_by_absy"] = [int(c) for c in np.unique(cells[:, :3], axis=0)[:, 0]]
    (directory / "barrel_response.json").write_text(
        json.dumps(report, indent=2, allow_nan=False) + "\n"
    )
    print(json.dumps(report, indent=2), flush=True)


def main():
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument(
        "stage", choices=("prepare", "accumulate", "train", "fill", "combine")
    )
    p.add_argument("source", type=Path)
    p.add_argument("directory", type=Path)
    p.add_argument("--sample", help="Physical signal, continuum or background sample key, or data")
    p.add_argument("--refined", action="store_true",
                   help="Fill detector-level background variations or combine the full background model")
    p.add_argument("--baseline-response", type=Path,
                   help="Original signal response with the identical angular map for refined combine")
    p.add_argument("--photon-complements", action="store_true",
                   help="Use mutually exclusive generator-filtered and inclusive photon-induced skims")
    p.add_argument("--gen-source", type=Path)
    p.add_argument("--training-directory", type=Path)
    p.add_argument("--detector-pt-edges", type=float, nargs="+", help="Fixed reconstructed pT edges for prepare")
    p.add_argument("--gen-pt-edges", type=float, nargs="+", help="Measured pre-FSR pT edges for prepare")
    p.add_argument("--abs-y-edges", type=float, nargs="+", help="Shared detector and pre-FSR |Y| edges for prepare")
    p.add_argument("--highpt-absy-min", type=float, help="First |Y| edge assigned to the highPT category in joint shards")
    p.add_argument("--n-costheta-bins", type=int, default=NQ, help="Number of conditional signed cosθ* bins, used in train")
    p.add_argument("--fold-abs-phi", action="store_true", help="Use fixed physical |φ|/π bands")
    p.add_argument("--abs-phi-edges-over-pi", type=float, nargs="+", help="Folded azimuth edges, including 0 and 1 (default: quartiles)")
    p.add_argument(
        "--phi-origin",
        type=float,
        default=0.0,
        help="Azimuthal origin in radians; applied to the reconstructed CDF only",
    )
    args = p.parse_args()
    if args.photon_complements and not args.refined:
        p.error("--photon-complements requires --refined")
    samples = background_samples(args.photon_complements)
    if args.sample and args.sample not in ("data", *PB_PER_GEN_WEIGHT, *samples):
        p.error(f"Unknown sample {args.sample} for this configuration")
    if args.baseline_response and not (args.refined and args.stage == "combine"):
        p.error("--baseline-response applies to refined combine")
    if args.refined and (args.stage not in ("fill","combine") or
                         (args.stage == "fill" and args.sample not in samples) or
                         (args.stage == "combine" and args.baseline_response is None)):
        p.error("--refined requires a background --sample for fill or --baseline-response for combine")
    if args.sample and args.sample not in ("data", *MC) and not args.refined:
        p.error("Use --refined for the additional background samples")
    if args.stage != "prepare" and any(x is not None for x in (args.detector_pt_edges, args.gen_pt_edges, args.abs_y_edges, args.highpt_absy_min)):
        p.error("Set momentum and rapidity edges in prepare; subsequent stages read the frozen grids")
    if args.stage in ("accumulate", "fill") and not args.sample:
        p.error("--sample is required when accumulating or filling")
    if args.stage == "accumulate" and args.sample == "data":
        p.error("The angular CDF is trained on Monte Carlo")
    args.directory.mkdir(parents=True, exist_ok=True)
    if args.refined and args.stage == "fill":
        fill_background(args.source, args.directory, args.sample, args.photon_complements)
    elif args.refined:
        combine_backgrounds(args.directory, args.baseline_response, args.photon_complements)
    elif args.stage == "prepare":
        make_cells(args.source, args.directory, args.detector_pt_edges, args.gen_pt_edges, args.abs_y_edges, args.highpt_absy_min)
    elif args.stage == "accumulate":
        accumulate(args.source, args.directory, args.sample)
    elif args.stage == "train":
        train(
            args.directory, args.training_directory or args.directory, args.phi_origin, args.fold_abs_phi,
            args.n_costheta_bins, args.abs_phi_edges_over_pi
        )
    elif args.stage == "fill":
        fill(args.source, args.directory, args.sample)
    else:
        combine(args.gen_source or args.source, args.directory)


if __name__ == "__main__":
    main()
