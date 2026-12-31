"""Build the event-level 8–12 GeV pre-FSR DY response for the joint Υ measurement."""

import argparse
import hashlib
import json
from pathlib import Path

import h5py
import numpy as np
import uproot

from build_upsilon_quantiles import AngularMap, inputs
from upsilon_refined_templates import DY_PROCESSES, weight_names
from wremnants.upsilon_systematics import ALPHAS_NAMES, PDF_NAMES, SCALE_NAMES

THEORY = tuple(PDF_NAMES + ALPHAS_NAMES + SCALE_NAMES)
KEYS = ("run", "luminosityBlock", "event")
RECO = ("cat", "pt", "y", "mass", "costheta", "phi")
PROCS = ("DY", "DYFeedIn")
NANG = 24


def angular(c, phi):
    """Canonical WRemnants basis in (UL,0,..,7) order and its dual projectors."""
    s = np.sqrt(np.maximum(1.0 - c * c, 0))
    x = s * np.cos(phi)
    y = s * np.sin(phi)
    p = np.stack(
        (
            1 + c * c,
            0.5 * (1 - 3 * c * c),
            2 * c * x,
            0.5 * (x * x - y * y),
            x,
            c,
            2 * x * y,
            2 * c * y,
            y,
        ),
        axis=-1,
    )
    m = p * np.array([0, 20 / 3, 5, 20, 4, 4, 5, 5, 4]) + np.array(
        [1, 2 / 3, 0, 0, 0, 0, 0, 0, 0]
    )
    return p, m


def angular_checks(h, angles, files, slices):
    # The density relative to isotropic is 3/4 sum_i P_i H_i/H_UL.
    # Its exact angular integral with each dual projector gives the identity.
    c, w = np.polynomial.legendre.leggauss(24)
    cc, pp = np.meshgrid(c, np.arange(64) * 2 * np.pi / 64, indexing="ij")
    poly, mom = angular(cc, pp)
    dual = 0.75 * np.einsum("cpj,cpk,c->jk", mom, poly, w) / 128
    np.testing.assert_allclose(dual, np.eye(9), atol=1e-12)
    # Unconditional full-MC closure using its signed 24 x 24 angular histogram.
    # Integrate the target and source analytically within each angular bin by
    # quadrature to avoid a center-evaluation bias near |cos(theta)|=1.
    c0 = np.linspace(-1.0, 1.0, NANG + 1)[:-1]
    p0 = np.linspace(-np.pi, np.pi, NANG + 1)[:-1]
    nodes, weights = np.polynomial.legendre.leggauss(10)
    avg_p = np.zeros((NANG, NANG, 9))
    avg_mp = np.zeros((NANG, NANG, 9, 4))
    for i, xi in enumerate(nodes):
        for j, xj in enumerate(nodes):
            cg, pg = np.meshgrid(
                c0 + (xi + 1) / NANG, p0 + np.pi * (xj + 1) / NANG, indexing="ij"
            )
            p, m = angular(cg, pg)
            avg_p += weights[i] * weights[j] * p / 4.0
            avg_mp += weights[i] * weights[j] * m[..., None] * p[..., None, :4] / 4.0
    density = np.einsum("cpk,gk->gcp", avg_p, h)
    if np.min(density) <= 0:
        raise ValueError("Nonpositive binwise unconditional DY density")
    empirical = np.einsum("gcp,cpij->gij", angles / density, avg_mp)
    # Independent shard fluctuations, including the covariance between the
    # estimated source angular density and the closure histogram in each slice.
    # Linearize both numerator and denominator about the full-statistics spectra.
    moment_gradient = -np.einsum(
        "gcp,cph,cpij->gijh", angles / density**2, avg_p, avg_mp, optimize=True
    )
    shifts = {s: [] for s in slices}
    fractions = {s: [] for s in slices}
    for sample, norm, _, prefix, status in files:
        factor = norm["pb_per_signed_event"]
        da = np.fromfile(prefix.with_suffix(".ang"), "d").reshape(angles.shape) * factor
        dh = (
            np.fromfile(prefix.with_suffix(".mom"), "d").reshape(len(h), -1)[:, :9]
            * factor
        )
        direct = np.einsum("gcp,cpij->gij", da / density, avg_mp, optimize=True)
        shifts[sample].append(direct + np.einsum("gijh,gh->gij", moment_gradient, dh))
        fractions[sample].append(status["sign_sum"] / norm["sign_sum"])
    var = np.zeros_like(empirical)
    for sample in shifts:
        part = np.stack(shifts[sample])
        frac = np.asarray(fractions[sample])
        delta = part - frac[:, None, None, None] * part.sum(axis=0)
        var += np.square(delta).sum(axis=0) / (1.0 - np.square(frac).sum())
    # Use all nine central angular components also for the event weight.
    cgrid, pgrid = np.meshgrid(
        np.linspace(-1.0, 1.0, 301), np.linspace(-np.pi, np.pi, 513), indexing="ij"
    )
    p, _ = angular(cgrid, pgrid)
    minima = np.min(0.75 * (p.reshape(-1, 9) @ h.T) / h[:, 0], axis=0)
    if np.any(minima <= 0):
        raise ValueError(f"Nonpositive fitted generator angular density: {minima}")
    return empirical, np.sqrt(var), minima


def input_shards(args):
    for sample in DY_PROCESSES:
        norm = json.loads((args.source / f"{sample}_normalization.json").read_text())
        for p in inputs(args.source, sample):
            prefix = args.truth / p.stem
            st = json.loads(prefix.with_suffix(".json").read_text())
            if st["vp_sha256"] != norm["vacuum_polarization"]["sha256"]:
                raise ValueError(f"Generator VP differs from reco for {p}")
            yield sample, norm, p, prefix, st


def generator(files, n):
    h = np.zeros((n, 9))
    theory = np.zeros((n, len(THEORY), 4))
    ang = np.zeros((n, NANG, NANG))
    slices = {}
    stats = {}
    for sample, norm, _, prefix, st in files:
        factor = norm["pb_per_signed_event"]
        row = np.fromfile(prefix.with_suffix(".mom"), "d").reshape(n, -1) * factor
        h += row[:, :9]
        theory += row[:, 9:].reshape(theory.shape)
        ang += np.fromfile(prefix.with_suffix(".ang"), "d").reshape(ang.shape) * factor
        if sample not in stats:
            slices[sample] = np.zeros_like(h)
            stats[sample] = {
                k: 0
                for k in ("input_entries", "sign_sum", "missing_truth", "selected_rows")
            }
        slices[sample] += row[:, :9]
        for k in stats[sample]:
            stats[sample][k] += st[k]
    for sample, norm, *_ in files:
        if (
            stats[sample]["input_entries"] != norm["input_entries"]
            or stats[sample]["sign_sum"] != norm["sign_sum"]
        ):
            raise ValueError("Generator normalization differs from the frozen DY skim")
    np.testing.assert_allclose(ang.sum(axis=(1, 2)), h[:, 0], rtol=2e-10)
    return h, theory, ang, slices, stats


def selected(source, friend):
    with uproot.open(source) as f, uproot.open(friend) as ff:
        meta = json.loads(str(f["metadata"]))
        a = f["Events"].arrays(
            [*RECO, *KEYS, "weight", "prefireNom", "systWeights"], library="np"
        )
        t = ff["Events"].arrays(library="np")
    # RDF can reorder events between scans with different thread counts.
    # Use the mass and event identifiers to disambiguate repeated CMS MC IDs.
    ia = np.lexsort([a["mass"], *(a[k] for k in reversed(KEYS))])
    it = np.lexsort([t["recoMass"], *(t[k] for k in reversed(KEYS))])
    for k in KEYS:
        np.testing.assert_array_equal(a[k][ia], t[k][it])
    np.testing.assert_allclose(a["mass"][ia], t["recoMass"][it], rtol=1e-11, atol=1e-12)
    duplicate = np.ones(len(ia) - 1 if len(ia) else 0, dtype=bool)
    for k in (*KEYS, "mass"):
        duplicate &= np.diff(a[k][ia]) == 0
    if duplicate.any():
        for k in ("truthCell", "truthCos", "truthPhi", "truthMatched"):
            np.testing.assert_array_equal(
                t[k][it][1:][duplicate], t[k][it][:-1][duplicate]
            )
    sorter = np.empty_like(ia)
    sorter[ia] = it
    return a, {k: v[sorter] for k, v in t.items() if k.startswith("truth")}, meta


def fill(args, files, grid, n, h):
    nr = len(grid.cells) * grid.n_phi_bins * grid.n_costheta_bins
    names = weight_names(files[0][0], files[0][1])
    nsys = len(names)
    nd = nsys - len(THEORY)
    assert tuple(names[nd:]) == THEORY
    raw = np.zeros((2, nsys, nr))
    count = np.zeros((2, nr))
    w2 = np.zeros_like(count)
    rsp = np.zeros((n, nr, 4))
    drsp = np.zeros((nd, n, nr, 4))
    reason_names = (
        "in_domain_matched",
        "in_domain_unmatched",
        "preFSR_mass_below8",
        "preFSR_mass_atleast12",
        "preFSR_rapidity_outside",
        "missing_preFSR_pair",
    )
    reasons = np.zeros((len(reason_names), nr))
    selected_counts = np.zeros((n, nr))
    observed_min = 10.0
    for sample, _, src, base, _stat in files:
        a, t, meta = selected(src, base.with_suffix(".root"))
        if weight_names(sample, meta) != names:
            raise ValueError(f"Variation schema changed in {src}")
        cell, pol, phi = grid.indices(*(a[k] for k in RECO))
        use = cell >= 0
        ri = (cell[use] * grid.n_costheta_bins + pol[use]) * grid.n_phi_bins + phi[use]
        gen = np.asarray(a["weight"][use], float)
        det = np.asarray(a["prefireNom"][use], float)
        variations = np.asarray(a["systWeights"][use], float)
        tw = {k: v[use] for k, v in t.items()}
        g = tw["truthCell"]
        fid = g >= 0
        reasons_id = np.select(
            [
                fid & tw["truthMatched"],
                fid,
                tw["truthMass"] < 0,
                tw["truthMass"] < 8,
                tw["truthMass"] >= 12,
            ],
            [0, 1, 5, 2, 3],
            default=4,
        )
        w = gen * det
        np.add.at(reasons, (reasons_id, ri), w)
        delta = gen[:, None] * (variations - det[:, None])
        for proc, mask in enumerate([fid, ~fid]):
            idx = ri[mask]
            count[proc] += np.bincount(idx, weights=w[mask], minlength=nr)
            w2[proc] += np.bincount(idx, weights=w[mask] ** 2, minlength=nr)
            for v, dv in enumerate(delta[mask].T):
                raw[proc, v] += np.bincount(idx, weights=dv, minlength=nr)
        if not np.any(fid):
            continue
        gf, rf = g[fid], ri[fid]
        poly, _ = angular(tw["truthCos"][fid], tw["truthPhi"][fid])
        den = np.einsum("nk,nk->n", poly, h[gf])
        observed_min = min(observed_min, float(np.min(0.75 * den / h[gf, 0])))
        if observed_min <= 0:
            raise ValueError("Nonpositive angular density at a selected event")
        jac = poly[:, :4] / den[:, None]
        np.add.at(selected_counts, (gf, rf), w[fid])
        np.add.at(rsp, (gf, rf), jac * w[fid, None])
        for v, dv in enumerate(delta[fid, :nd].T):
            np.add.at(drsp[v], (gf, rf), jac * dv[:, None])
    np.testing.assert_allclose(
        reasons[:2].sum(axis=0), count[0], rtol=1e-11, atol=1e-14
    )
    np.testing.assert_allclose(
        reasons[2:].sum(axis=0), count[1], rtol=1e-11, atol=1e-14
    )
    return dict(
        count=count,
        w2=w2,
        raw=raw,
        rsp=rsp.transpose(0, 2, 1),
        drsp=drsp.transpose(0, 1, 3, 2),
        names=names,
        reason_names=reason_names,
        reasons=reasons,
        min_selected=observed_min,
        selected=selected_counts,
    )


def main(args):
    grid = AngularMap.load(args.map)
    with h5py.File(args.baseline) as old:
        pt = old["gen_pt_edges"][:]
        y = old["gen_absy_edges"][:]
        sha = hashlib.sha256(args.map.read_bytes()).hexdigest()
        if old.attrs["map_sha256"] != sha:
            raise ValueError("Wrong angular map")
        procs = json.loads(old.attrs["processes"])
        dy = [procs.index(p) for p in DY_PROCESSES.values()]
        old_c = old["nominal_pb"][:][dy].sum(axis=0)
        old_w = old["sumw2_pb2"][:][dy].sum(axis=0)
        raw_old = {
            k: sum(
                old[f"detector_systematics_pb/{s}/{k}"][:]
                for s in DY_PROCESSES.values()
            )
            for k in old["detector_systematics_pb/DY2to10"]
        }
    shape = (len(pt) - 1, len(y) - 1)
    n = int(np.prod(shape))
    files = list(input_shards(args))
    h, theory, ang, slices, stats = generator(files, n)
    empirical, closure_error, minima = angular_checks(h, ang, files, slices)
    b = fill(args, files, grid, n, h)
    for arr, target in ((b["count"].sum(axis=0), old_c), (b["w2"].sum(axis=0), old_w)):
        np.testing.assert_allclose(arr, target, atol=2e-14, rtol=3e-10)
    names = b["names"]
    nd = len(names) - len(THEORY)
    raw = b["raw"]
    nr = len(old_c)
    # Remove the component generated by the four independently floated truth
    # moments. At the generator-shifted H, the original varied count is recovered.
    conditional = raw.copy()
    shift = np.einsum("ghr,gvh->vr", b["rsp"], theory)
    conditional[0, nd:] -= shift
    np.testing.assert_allclose(conditional[0, nd:] + shift, raw[0, nd:], atol=1e-16)
    scales = [names.index(v) for v in SCALE_NAMES]
    to_write = {
        v: conditional[:, i] for i, v in enumerate(names) if v not in SCALE_NAMES
    }
    for mode, variations in [("reference", raw), ("conditional", conditional)]:
        paths = np.concatenate([np.zeros((2, 1, nr)), variations[:, scales]], axis=1)
        total = paths.sum(axis=0)
        for side, getext in (("Down", np.argmin), ("Up", np.argmax)):
            idx = getext(total, axis=0)
            val = paths[:, idx, np.arange(nr)]
            if mode == "conditional":
                to_write["DYscale" + side] = val
            else:
                np.testing.assert_allclose(
                    val.sum(axis=0), raw_old["DYscale" + side], atol=2e-11
                )
    for j, k in enumerate(names):
        if k not in SCALE_NAMES:
            np.testing.assert_allclose(raw[:, j].sum(axis=0), raw_old[k], atol=2e-11)
    args.output.parent.mkdir(parents=True, exist_ok=True)
    temp = args.output.with_suffix(".part")
    with h5py.File(temp, "w") as f:
        f.attrs.update(
            map_sha256=sha,
            dy_phase_space="8 <= pre-FSR m(mumu) < 12 GeV, |Y|<2.4; 2–10 GeV production has POWHEG bornktmin=10 GeV; first bin is production-supported",
            dy_gen_mass_edges_GeV=[8.0, 12.0],
            missing_truth_in_feed_in=True,
            projection_order="UL,A0,A1,A2,A3,A4,A5,A6,A7",
            conditional_theory="PDF,alphaS,muR/F central yield shifts minus R times generator four-moment shifts; fixed feed-in. Seven-point envelope on combined conditional detector shift.",
        )
        f["gen_pt_edges"] = pt
        f["gen_absy_edges"] = y
        f["dy_gen_mass_edges_GeV"] = [8.0, 12.0]
        f["reference_helicity_pb"] = h[:, :4].reshape(*shape, 4)
        f["reference_all_moments_pb"] = h.reshape(*shape, 9)
        f.create_dataset(
            "response_per_pb", data=b["rsp"].reshape(*shape, 4, nr), compression="lzf"
        )
        f.create_dataset(
            "detector_nominal_minus_RHref_pb",
            data=b["count"][0] - np.einsum("ghr,gh->r", b["rsp"], h[:, :4]),
        )
        f.create_dataset(
            "gen_to_reco_pb", data=b["selected"].reshape(*shape, nr), compression="lzf"
        )
        f["source_angular_bins_pb"] = ang.reshape(*shape, NANG, NANG)
        f["generator_closure"] = empirical.reshape(*shape, 9, 4)
        f["generator_closure_mc_error"] = closure_error.reshape(*shape, 9, 4)
        f["minimum_density_relative_to_isotropic"] = minima.reshape(*shape)
        f.attrs["minimum_selected_density_relative_to_isotropic"] = b["min_selected"]
        f.attrs["scan_statistics"] = json.dumps(stats)
        for k, values in slices.items():
            f["source_slices_pb/" + k] = values.reshape(*shape, 9)
        for i, name in enumerate(b["reason_names"]):
            f["truth_assignment_pb/" + name] = b["reasons"][i]
        for i, name in enumerate(PROCS):
            f["measured_pb/" + name] = b["count"][i]
            f["sumw2_pb2/" + name] = b["w2"][i]
            products = f.create_group("detector_systematics_pb/" + name)
            for k, val in to_write.items():
                products.create_dataset(k, data=val[i], compression="lzf")
        variations = f.create_group("dy_response_systematics_per_pb")
        for i, name in enumerate(names[:nd]):
            variations.create_dataset(
                name, data=b["drsp"][i].reshape(*shape, 4, nr), compression="lzf"
            )
        gen_syst = f.create_group("generator_shifts_pb")
        for i, name in enumerate(THEORY):
            gen_syst[name] = theory[:, i].reshape(*shape, 4)
        raw_var = f.create_group("raw_detector_shifts_pb")
        for i, name in enumerate(names):
            raw_var.create_dataset(name, data=raw[:, i], compression="lzf")
    temp.replace(args.output)
    print(
        "Overall DY truth, selected and feed-in pb",
        h[:, 0].sum(),
        b["count"].sum(axis=1),
        flush=True,
    )
    print(
        "Minimum density",
        minima.min(),
        "maximum full-generator four-column closure error",
        np.max(np.abs(empirical - np.eye(9)[:, :4])),
        flush=True,
    )


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--source", type=Path, default=Path(".upsilon_barrel/prefire_bkg"))
    p.add_argument(
        "--truth", type=Path, default=Path(".upsilon_barrel/dy_unfolded/truth")
    )
    p.add_argument(
        "--baseline",
        type=Path,
        default=Path(".upsilon_barrel/prefire_lumi/barrel_response.hdf5"),
    )
    p.add_argument(
        "--map",
        type=Path,
        default=Path(".upsilon_barrel/prefire_lumi/angular_map.hdf5"),
    )
    p.add_argument(
        "--output",
        type=Path,
        default=Path(".upsilon_barrel/dy_unfolded/dy_response.hdf5"),
    )
    main(p.parse_args())
