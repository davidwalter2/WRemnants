"""Derive the Upsilon pT binning from data and angular quantiles from signal + DY.

Run prepare on all data shards, accumulate once per MC sample, and finalize to
make the data-independent conditional CDFs and compare an independent MC half
against the quantiles determined from the other half.
"""

import argparse
import hashlib
import json
import re
from pathlib import Path
import sys

import h5py
import numpy as np
import uproot

REPO = Path(__file__).resolve().parents[3]
sys.path.insert(0, str(REPO))
from wremnants.upsilon_samples import LUMINOSITY_FB, PB_PER_GEN_WEIGHT, discover
from wremnants.upsilon_quantiles import (
    AngularMap,
    DetectorCells,
    MASS_EDGES,
    costheta_in_phi_bins,
    fine_coordinates,
)
from wremnants.utilities.quantiles import conditional_weights

MC = [*PB_PER_GEN_WEIGHT, "dy2to10", "dy10to50"]
# PDG dimuon branching fractions used in the WRemnants onium samples.
BR_MUMU = np.array([0.0, 0.0248, 0.0193, 0.0218])
PT_SCAN = np.r_[13.0, np.arange(20.0, 201.0, 0.5), np.inf]
Y_SCAN = np.array([-2.4, -1.8, -1.6, -1.4, -1.25, 0.0, 1.25, 1.4, 1.6, 1.8, 2.4])
FINE = 128
RAW = dict(
    mass=MASS_EDGES,
    pt=np.r_[
        13.0, np.arange(20.0, 42.0, 2.0), 45.0, 50.0, 60.0, 80.0, 100.0, 150.0, 200.0
    ],
    y=np.linspace(-2.4, 2.4, 49),
    costheta=np.linspace(-1, 1, 33),
    phi=np.linspace(-np.pi, np.pi, 33),
)
PROCESSES = ["data", "1S", "2S", "3S", "dy2to10", "dy10to50"]


def inputs(directory, sample):
    found = {}
    n = None
    for path in sorted(directory.glob(sample + "_*.root")):
        match = re.fullmatch(sample + r"_(\d+)of(\d+)\.root", path.name)
        if match:
            i, count = map(int, match.groups())
            if n is not None and n != count or i in found:
                raise ValueError(f"Inconsistent shard set for {sample}")
            n = count
            found[i] = path
    if n is None or set(found) != set(range(n)):
        raise ValueError(f"Incomplete {sample} shards ({len(found)}/{n})")
    paths = list(found.values())
    if sample == "data" or sample in PB_PER_GEN_WEIGHT:
        origins = []
        for p in paths:
            with uproot.open(p, handler=uproot.source.file.MemmapSource) as f:
                origins.extend(json.loads(str(f["metadata"]))["files"])
        if sorted(origins) != sorted(discover(sample)):
            raise ValueError(f"Incomplete or overlapping NanoAOD coverage in {sample}")
    return paths


def chunks(paths, cols):
    for path in paths:
        with uproot.open(path, handler=uproot.source.file.MemmapSource) as f:
            yield from f["Events"].iterate(cols, step_size=180000, library="np")


def raw_arrays():
    return {
        var: np.zeros((2, len(PROCESSES), len(edges) - 1)) for var, edges in RAW.items()
    }


def fill_raw(raw, a, w, process):
    ok = (a["cat"] > 0) & (a["pt"] >= 13)
    cat = a["cat"][ok] - 1
    for var, edges in RAW.items():
        values = a[var][ok]
        if var == "phi":
            values = (values + np.pi) % (2 * np.pi) - np.pi
        i = np.searchsorted(edges, values, side="right") - 1
        i[values == edges[-1]] = len(edges) - 2
        keep = (i >= 0) & (i < len(edges) - 1)
        indices = (cat[keep] * len(PROCESSES) + process[ok][keep]) * (
            len(edges) - 1
        ) + i[keep]
        arr = raw[var]
        arr.flat[:] += np.bincount(indices, weights=w[ok][keep], minlength=arr.size)


def prepare(args):
    wd = args.directory
    files = inputs(wd, "data")
    count = np.zeros((2, len(Y_SCAN) - 1, len(PT_SCAN) - 1, 10), dtype="int64")
    raw = raw_arrays()
    total = 0
    for a in chunks(files, ["cat", *RAW]):
        fill_raw(raw, a, np.ones(len(a["cat"])), np.zeros(len(a["cat"]), dtype=int))
        total += int(np.sum((a["cat"] > 0) & (a["pt"] >= 13)))
        keys = [a["cat"] - 1] + [
            np.searchsorted(edges, a[var], side="right") - 1
            for edges, var in [(Y_SCAN, "y"), (PT_SCAN, "pt"), (MASS_EDGES, "mass")]
        ]
        ok = np.logical_and.reduce(
            [(k >= 0) & (k < size) for k, size in zip(keys, count.shape)]
        )
        idx = np.ravel_multi_index(tuple(k[ok] for k in keys), count.shape)
        count.flat[:] += np.bincount(idx, minlength=count.size)
    rows = []
    yields = []

    def save(cat, groups, p_edges):
        for ylo, yhi in groups:
            for lo, hi in zip(p_edges[:-1], p_edges[1:]):
                region = count[
                    cat - 1,
                    ylo:yhi,
                    np.searchsorted(PT_SCAN, lo) : np.searchsorted(PT_SCAN, hi),
                ].sum(axis=(0, 1))
                if not np.all(region > 500):
                    raise ValueError(f"Underpopulated measurement cell {region}")
                for im, n in enumerate(region):
                    rows.append((cat, Y_SCAN[ylo], Y_SCAN[yhi], lo, hi, im))
                    yields.append(n)

    central = np.searchsorted(Y_SCAN, 0.0)
    upper = len(Y_SCAN) - 1

    def intervals(edge):
        return [
            (np.searchsorted(Y_SCAN, -edge), central),
            (central, np.searchsorted(Y_SCAN, edge)),
        ]

    for cat in (1, 2):
        if cat == 1:
            bands = [intervals(1.25)]
        else:
            bands = [intervals(2.4)]
            for edge in (1.25, 1.4, 1.6, 1.8):
                inn = intervals(edge)
                trial = [inn, [(0, inn[0][0]), (inn[1][1], upper)]]
                if all(
                    count[1, lo:hi, 1:].sum(axis=(0, 1)).min() > 500
                    for pair in trial
                    for lo, hi in pair
                ):
                    bands = trial
                    break
        control = [item for pair in bands for item in pair]
        if min(count[cat - 1, lo:hi, 0].sum(axis=0).min() for lo, hi in control) <= 500:
            control = [
                (min(lo for lo, hi in control), central),
                (central, max(hi for lo, hi in control)),
            ]
        if min(count[cat - 1, lo:hi, 0].sum(axis=0).min() for lo, hi in control) <= 500:
            control = [(control[0][0], control[-1][1])]
        save(cat, control, [13, 20])
        for pair in bands:
            counts = np.stack(
                [count[cat - 1, ylo:yhi].sum(axis=0) for ylo, yhi in pair]
            )
            start = 1
            edges = [PT_SCAN[start]]
            for stop in range(start + 1, len(PT_SCAN)):
                if np.all(counts[:, start:stop].sum(axis=1) > 500):
                    edges.append(PT_SCAN[stop])
                    start = stop
            if len(edges) == 1:
                raise ValueError(
                    f"Insufficient data for pT >= 20 in category {cat}, bands {pair}"
                )
            # Add the residual tail to the last qualifying bin.
            edges[-1] = np.inf
            save(cat, pair, edges)
    rows = np.array(rows)
    order = np.lexsort(rows[:, ::-1].T)
    rows, yields = rows[order], np.array(yields)[order]
    paths = wd / "detector_cells.npz"
    np.savez(paths, cells=rows, data_counts=yields, total_data_above_13=total, **raw)
    print(
        "Cells",
        rows.shape,
        "min count",
        yields.min(),
        "total selected",
        total,
        "in cells",
        yields.sum(),
        flush=True,
    )
    for cat, ylo, yhi in np.unique(rows[:, :3], axis=0):
        s = rows[np.all(rows[:, :3] == [cat, ylo, yhi], axis=1) & (rows[:, 5] == 0)]
        print(int(cat), ylo, yhi, s[:, 3:5].tolist(), flush=True)


def fold(event):
    # Independent parity assignment after a reversible 64-bit integer mix.
    x = np.asarray(event, dtype=np.uint64)
    x = (x ^ (x >> 30)) * np.uint64(0xBF58476D1CE4E5B9)
    x = (x ^ (x >> 27)) * np.uint64(0x94D049BB133111EB)
    return ((x ^ (x >> 31)) & 1).astype(np.int8)


def accumulate(args):
    wd, sample = args.directory, args.sample
    with np.load(wd / "detector_cells.npz") as f:
        cells = DetectorCells(f["cells"])
    sig = sample in PB_PER_GEN_WEIGHT
    files = inputs(wd, sample)
    n = len(cells.cells)
    shape = (2, n, FINE, FINE)
    fine = np.zeros(shape)
    # Only the held-out fold needs variance for the flatness check.
    fine2 = np.zeros(shape[1:])
    raw = raw_arrays()
    nreco = excluded = 0
    nominal_out = 0.0
    cols = ["cat", *RAW, "event", "weight"] + (["state", "matched"] if sig else [])
    for a in chunks(files, cols):
        keep = (a["cat"] > 0) & (a["pt"] >= 13)
        nreco += int(keep.sum())
        if sig:
            match = a["matched"] & (a["state"] > 0) & (a["state"] <= 3)
            excluded += int(np.sum(keep & ~match))
            keep &= match
        if not np.any(keep):
            continue
        a = {k: v[keep] for k, v in a.items()}
        w = a["weight"].astype(float)
        if sig:
            process = a["state"]
            w *= PB_PER_GEN_WEIGHT[sample] * BR_MUMU[process]
        else:
            process = np.full(len(w), PROCESSES.index(sample))
        if not np.all(np.isfinite(w)):
            raise ValueError(f"Nonfinite nominal weights in {sample}")
        fill_raw(raw, a, w, process)
        cell = cells.cell_index(a["cat"], a["pt"], a["y"], a["mass"])
        ok = cell >= 0
        nominal_out += w[~ok].sum()
        costh, phi = a["costheta"][ok], a["phi"][ok]
        if not np.all(np.isfinite(costh) & np.isfinite(phi)):
            raise ValueError("Undefined selected Collins-Soper angles")
        ic, _ = fine_coordinates(costh, -1.0, 1.0, FINE)
        ip, _ = fine_coordinates(
            (phi + np.pi) % (2 * np.pi) - np.pi, -np.pi, np.pi, FINE
        )
        ifold = fold(a["event"][ok])
        ix = cell[ok] * (FINE * FINE) + ic * FINE + ip
        weights = w[ok]
        for j in (0, 1):
            ids = np.flatnonzero(ifold == j)
            # Avoid a full dense temporary for each input chunk.
            np.add.at(fine[j].reshape(-1), ix[ids], weights[ids])
            if j == 1:
                np.add.at(fine2.reshape(-1), ix[ids], weights[ids] ** 2)
    out = wd / f"quantiles_{sample}.hdf5"
    tmp = out.with_suffix(".part.hdf5")
    with h5py.File(tmp, "w") as f:
        f["cells"] = cells.cells
        f.create_dataset("fine", data=fine, compression="lzf")
        f.create_dataset("holdout_sumw2", data=fine2, compression="lzf")
        for var, h in raw.items():
            f["raw/" + var] = h
        f.attrs.update(
            shards=len(files),
            nreco=nreco,
            unmatched_signal=excluded,
            outside_pb=nominal_out,
            signed_pb_in_grid=fine.sum(),
        )
    tmp.replace(out)
    print(sample, nreco, excluded, "selected pb within grid", fine.sum(), flush=True)


def quantile_histogram(weights, mapping):
    """Integrate validation fine bins against the frozen, interpolated CDF map."""
    nc, nphi = mapping.n_costheta_bins, mapping.n_phi_bins
    result = np.zeros((len(mapping.cells), nc, nphi))
    for k, hist in enumerate(weights):
        phi_cdf = None if mapping.phi_cdf is None else mapping.phi_cdf[k]
        for j, cproj in enumerate(costheta_in_phi_bins(hist, phi_cdf, nphi, mapping.abs_phi_edges_over_pi)):
            for i, (_, value) in enumerate(
                conditional_weights(
                    cproj[None, :], mapping.costheta_cdf[k, j, 1:], nc, interpolate=True
                )
            ):
                result[k, i, j] = value[0]
    return result


def finalize(args):
    wd = args.directory
    with np.load(wd / "detector_cells.npz") as data:
        cells, counts = data["cells"], data["data_counts"]
        raw = {var: data[var] for var in RAW}
        total_data = int(data["total_data_above_13"])
    info = {}
    fsum = fvar = None
    for sample in MC:
        with h5py.File(wd / f"quantiles_{sample}.hdf5", "r") as f:
            if not np.array_equal(f["cells"][:], cells):
                raise ValueError(f"{sample} was accumulated with different cells")
            if fsum is None:
                fsum = f["fine"][:]
                fvar = f["holdout_sumw2"][:]
            else:
                # Bound memory when reading a large dense array.
                for start in range(0, len(cells), 32):
                    sel = slice(start, start + 32)
                    fsum[:, sel] += f["fine"][:, sel]
                    fvar[sel] += f["holdout_sumw2"][sel]
            for var in RAW:
                raw[var] += f["raw/" + var][:]
            info[sample] = {k: np.asarray(v).item() for k, v in f.attrs.items()}
    n = args.nquantiles
    train = AngularMap.train(cells, MASS_EDGES, fsum[0], n)
    held = quantile_histogram(fsum[1], train)
    variance = quantile_histogram(fvar, train)
    fsum[0] += fsum[1]
    final = AngularMap.train(cells, MASS_EDGES, fsum[0], n)
    all_q = quantile_histogram(fsum[0], final)
    norm = held.sum(axis=(1, 2))
    if np.any(norm <= 0):
        raise ValueError("A cell has nonpositive held-out MC support")
    ratios = held * (n * n) / norm[:, None, None]
    # The bin integrals use the same uniform-within-fine-bin interpolation
    # as the lookup. The validation fold never participates in training.
    neff = norm**2 / variance.sum(axis=(1, 2))
    rms = np.sqrt(np.mean((ratios - 1.0) ** 2, axis=(1, 2)))
    max_delta = np.max(np.abs(ratios - 1.0), axis=(1, 2))
    neg_fine = int(np.sum(fsum[0] < 0))
    neg_marginal = int(np.sum(fsum[0].sum(axis=1) < 0))
    qc = pd_phi = 0
    for k, h in enumerate(fsum[0]):
        pd_phi += int(np.any(h.sum(axis=0) < 0))
        qc += sum(
            int(np.any(arr < 0))
            for _, arr in conditional_weights(
                h, final.phi_cdf[k, 1:], n, interpolate=True
            )
        )
    tmp = wd / "angular_map.part.hdf5"
    with h5py.File(tmp, "w") as f:
        f["cells"] = cells
        f["mass_edges"] = MASS_EDGES
        f["phi_cdf"] = final.phi_cdf
        f["costheta_cdf"] = final.costheta_cdf
        f["data_counts"] = counts
        f["nominal_quantile_yields_pb"] = all_q
        f["validation/fold1_yields_pb"] = held
        f["validation/fold1_sumw2"] = variance
        f["validation/cell_neff"] = neff
        f["validation/cell_rms_from_flat"] = rms
        f.attrs.update(
            nquantiles=n,
            fine_angle_bins_per_axis=FINE,
            cell_columns="cat,y_lo,y_hi,pt_lo,pt_hi,mass_index",
            normalization=json.dumps(
                dict(BR_MUMU=BR_MUMU.tolist(), PB_PER_GEN_WEIGHT=PB_PER_GEN_WEIGHT)
            ),
            source_counts=json.dumps(info),
            validation="event hash split. Train CDF on fold zero and evaluate fine-bin integrals of fold one. Production CDF uses both folds.",
        )
    tmp.replace(wd / "angular_map.hdf5")
    out = args.outdir or wd / "plots"
    out.mkdir(parents=True, exist_ok=True)
    worst = int(np.argmax(rms))

    def logical_pt(x):
        return float(x) if np.isfinite(x) else "inf"

    regions = []
    for cat, y0, y1 in np.unique(cells[:, :3], axis=0):
        selected = (cells[:, :3] == [cat, y0, y1]).all(axis=1) & (cells[:, 5] == 0)
        regions.append(
            dict(
                category=int(cat),
                y=[y0, y1],
                pt_intervals=[
                    [float(lo), logical_pt(hi)] for lo, hi in cells[selected, 3:5]
                ],
            )
        )
    summary = dict(
        data_above_13=total_data,
        counts_in_grid=int(counts.sum()),
        total_cells=len(cells),
        min_data_count=int(counts.min()),
        max_data_count=int(counts.max()),
        regions=regions,
        mass_edges=MASS_EDGES.tolist(),
        angular_quantiles_per_axis=n,
        signed_mc=info,
        nominal_event_yields={
            cat: {process: float(raw["mass"][ic, ip].sum() * (1000 * LUMINOSITY_FB if ip else 1.))
                  for ip,process in enumerate(PROCESSES)}
            for ic,cat in enumerate(("barrel","high"))
        },
        measured_nominal_max_cell_rms=float(np.max(np.sqrt(np.mean(
            (all_q/all_q.mean(axis=(1,2),keepdims=True)-1.)**2, axis=(1,2))))),
        negative_fine_bins=neg_fine,
        negative_phi_projection_bins=neg_marginal,
        cells_with_signed_phi_increments=pd_phi,
        conditional_projections_with_signed_costheta_increments=qc,
        effective_heldout_mc_percentiles=np.percentile(
            neff, [0, 10, 50, 90, 100]
        ).tolist(),
        heldout_rms_fractional_deviation_percentiles=np.percentile(
            rms, [0, 50, 90, 95, 99, 100]
        ).tolist(),
        heldout_max_bin_fractional_deviation=float(max_delta.max()),
        worst_cell=worst,
        worst_cell_neff=neff[worst],
        probability_repair="Isotonic 1D CDF projections with fixed endpoints on signed MC where needed",
        fine_bins=FINE,
        map_source="wremnants.upsilon_quantiles.AngularMap",
        map_sha256=hashlib.sha256((wd / "angular_map.hdf5").read_bytes()).hexdigest(),
    )
    (out / "quantile_summary.json").write_text(
        json.dumps(summary, indent=2, allow_nan=False) + "\n"
    )
    with (out / "quantile_cells.csv").open("w") as dest:
        dest.write(
            "cell,category,y_lo,y_hi,pt_lo,pt_hi,mass_lo,mass_hi,data_count,heldout_effMC,heldout_RMS_flat,heldout_max_abs_deviation\n"
        )
        for k, (cat, y0, y1, p0, p1, im) in enumerate(cells):
            lo, hi = MASS_EDGES[int(im) : int(im) + 2]
            dest.write(
                f"{k},{int(cat)},{y0:g},{y1:g},{p0:g},{p1:g},{lo:g},{hi:g},{counts[k]},{neff[k]:.5g},{rms[k]:.5g},{max_delta[k]:.5g}\n"
            )
    print(
        "Frozen",
        len(cells),
        "cells; min data",
        counts.min(),
        "heldout RMS percentiles",
        summary["heldout_rms_fractional_deviation_percentiles"],
        flush=True,
    )
    draw(out, raw, counts, cells, held, neff, rms, summary, args)


def draw(out, raw, counts, cells, held, neff, rms, summary, args):
    import matplotlib

    matplotlib.use("Agg")
    import matplotlib.pyplot as plt
    import mplhep as hep
    from matplotlib.ticker import NullLocator
    from wums import output_tools, plot_tools

    hep.style.use(hep.style.ROOT)
    source_files = [
        Path(__file__),
        REPO / "wremnants/upsilon_quantiles.py",
        REPO / "wremnants/utilities/quantiles.py",
        REPO / "wremnants/production/histmaker_tools.py",
        REPO / "scripts/histmakers/upsilon_unfolding.py",
        REPO / "scripts/histmakers/upsilon_dy.py",
    ]
    from plot_upsilon_unfolding import source_diff

    log_args = argparse.Namespace(
        **{k: str(v) if isinstance(v, Path) else v for k, v in vars(args).items()}
    )
    meta = dict(
        git_diff=source_diff([p for p in source_files if p.is_file()]),
        map_sha256=summary["map_sha256"],
        inputs=summary["signed_mc"],
        lumi_fb=LUMINOSITY_FB,
        BR_MUMU=BR_MUMU.tolist(),
        pb_per_gen_weight=PB_PER_GEN_WEIGHT,
        source_hashes={
            str(path.relative_to(REPO)): hashlib.sha256(path.read_bytes()).hexdigest()
            for path in source_files
            if path.is_file()
        },
    )

    def save(fig, name):
        plot_tools.save_pdf_and_png(out, name, fig)
        output_tools.write_logfile(
            out, name, args=log_args, wd=str(REPO), meta_info=meta
        )
        plt.close(fig)

    labels = [
        r"$\Upsilon(1S)$",
        r"$\Upsilon(2S)$",
        r"$\Upsilon(3S)$",
        "DY 2–10",
        "DY 10–50",
    ]
    palette = ["#377eb8", "#e08a18", "#40a55f", "#a968b1", "#ba5661"]
    axes_labels = dict(
        mass=r"$m_{\mu\mu}$ [GeV]",
        pt=r"$p_{\mathrm{T}}^{\mu\mu}$ [GeV]",
        y=r"$Y_{\mu\mu}$",
        costheta=r"$\cos\theta^*_{\rm CS}$",
        phi=r"$\phi^*_{\rm CS}$ [rad]",
    )
    for var, h in raw.items():
        edges = RAW[var]
        fig, axs = plt.subplots(1, 2, figsize=(12.4, 5.2), layout="constrained")
        for cat, ax in enumerate(axs):
            x = (edges[:-1] + edges[1:]) * 0.5
            width = np.diff(edges)
            ax.errorbar(
                x,
                h[cat, 0] / width,
                yerr=np.sqrt(h[cat, 0]) / width,
                fmt="k.",
                markersize=4,
                label="Data",
                zorder=3,
            )
            sim = h[cat, 1:] * (1000 * LUMINOSITY_FB) / width[None, :]
            for s, color, label in zip(sim, palette, labels):
                ax.stairs(s, edges, color=color, lw=1.4, label=label)
            ax.stairs(
                sim.sum(axis=0),
                edges,
                color="#555555",
                lw=1.9,
                ls="--",
                label="Total MC",
            )
            ax.set_xlabel(axes_labels[var], fontsize=17)
            ax.set_ylabel(
                "Candidates / "
                + (
                    "GeV"
                    if var in ("mass", "pt")
                    else ("rad" if var == "phi" else "unit")
                ),
                fontsize=15,
            )
            ax.set_title(
                ["Barrel", "High $p_{\mathrm{T}}$"][cat], loc="left", fontsize=15
            )
            ax.tick_params(labelsize=12)
            if var == "pt":
                ax.set_yscale("log")
                ax.set_ylim(bottom=max(0.01, ax.get_ylim()[0]))
            else:
                ax.set_ylim(bottom=min(0.0, sim.min() * 1.1))
            if cat == 0:
                ax.legend(ncol=2, fontsize=10, loc="upper right")
        fig.suptitle(
            "CMS work in progress   ·   2016 post-VFP   ·   16.8 fb$^{-1}$ (13 TeV)   ·   Nominal simulation",
            fontsize=16,
        )
        save(fig, "kalman_reco_" + var)
    from matplotlib.collections import PatchCollection
    from matplotlib.colors import LogNorm
    from matplotlib.patches import Rectangle

    fig, axs = plt.subplots(1, 2, sharey=True, figsize=(12, 5.0), layout="constrained")
    minimum = []
    polygons = []
    for cat in (1, 2):
        values = []
        boxes = []
        for row in cells[(cells[:, 0] == cat) & (cells[:, 5] == 0)]:
            _, y0, y1, p0, p1, _ = row
            selected = (cells[:, :5] == row[:5]).all(axis=1)
            boxes.append(Rectangle((p0, y0), min(55.0, p1) - p0, y1 - y0))
            values.append(counts[selected].min())
        minimum.append(values)
        polygons.append(boxes)
    norm = LogNorm(500, max(max(v) for v in minimum))
    for j, (ax, values, boxes) in enumerate(zip(axs, minimum, polygons)):
        mesh = PatchCollection(
            boxes, cmap="viridis", norm=norm, edgecolor="white", linewidth=0.7
        )
        mesh.set_array(np.array(values))
        ax.add_collection(mesh)
        ax.set(
            xlim=(13, 55), ylim=(-2.4, 2.4), xlabel=r"$p_{\mathrm{T}}^{\mu\mu}$ [GeV]"
        )
        ax.set_title(["Barrel", "High $p_{\mathrm{T}}$"][j], loc="left", fontsize=16)
        ax.tick_params(labelsize=12)
    axs[0].set_ylabel(r"$Y_{\mu\mu}$")
    cb = fig.colorbar(mesh, ax=axs, shrink=0.84)
    cb.set_label("Minimum data count across mass bins", fontsize=13)
    fig.suptitle(
        "Detector bins   ·   Last bin in each rapidity band extends to infinity",
        fontsize=16,
    )
    save(fig, "kalman_detector_grid")
    fig, axs = plt.subplots(1, 2, figsize=(12.0, 5.6), layout="constrained")
    for c, color, label in (
        (1, "#377eb8", "Barrel"),
        (2, "#d67622", r"High $p_{\mathrm{T}}$"),
    ):
        ok = cells[:, 0] == c
        axs[0].hist(
            counts[ok],
            np.geomspace(500, np.max(counts) * 1.005, 30),
            histtype="step",
            lw=1.8,
            color=color,
            label=label,
        )
        axs[1].scatter(neff[ok], 100 * rms[ok], s=9, alpha=0.65, c=color, label=label)
    axs[0].axvline(500, color="gray", ls="--")
    axs[0].set(xscale="log", xlabel="Data candidates per cell", ylabel="Detector cells")
    axs[1].set(
        xscale="log",
        xlabel="Held-out MC effective entries per cell",
        ylabel="RMS departure from flat [%]",
    )
    for ax in axs:
        ax.legend(fontsize=12)
        ax.tick_params(labelsize=12)
    fig.suptitle(
        "Detector occupancy and independent angular quantile closure", fontsize=17
    )
    save(fig, "quantile_cell_validation")
    n = held.shape[1]
    fig, axs = plt.subplots(1, 3, figsize=(13, 4.6), layout="constrained")
    for ax, index, title in zip(
        axs,
        (cells[:, 0] == 1, cells[:, 0] == 2, [np.argmax(rms)]),
        ("Barrel", "High $p_{\mathrm{T}}$", "Largest cell RMS"),
    ):
        h = held[index].sum(axis=0)
        h = h / h.mean()
        lim = max(0.03, np.max(np.abs(h - 1)))
        im = ax.imshow(
            h,
            origin="lower",
            extent=(0, 1, 0, 1),
            cmap="RdBu_r",
            vmin=1 - lim,
            vmax=1 + lim,
            aspect="equal",
        )
        fig.colorbar(im, ax=ax, shrink=0.66)
        ax.set(
            title=title, xlabel=r"$\phi^*$ quantile", ylabel=r"$\cos\theta^*$ quantile"
        )
        ax.tick_params(labelsize=10)
        ax.xaxis.set_minor_locator(NullLocator())
        ax.yaxis.set_minor_locator(NullLocator())
    fig.suptitle("Held-out nominal MC yield / uniform-bin expectation", fontsize=16)
    save(fig, "angular_quantile_closure")


def check_events(args):
    """Compare the actual event-level quantile occupancy with the training histogram."""
    wd = args.directory
    with h5py.File(wd/"angular_map.hdf5") as model:
        expected = model["nominal_quantile_yields_pb"][:]
        observed_data = model["data_counts"][:]
    counts = np.zeros_like(expected)
    data = np.zeros_like(expected)
    with h5py.File(wd/"templates_quantiles.hdf5") as joint:
        if joint.attrs["map_sha256"] != hashlib.sha256((wd/"angular_map.hdf5").read_bytes()).hexdigest():
            raise ValueError("Event histograms used a different angular map")
        for name,shard in joint["shards"].items():
            target = data if name.startswith("data_") else counts
            target.flat[:] += np.bincount(shard["reco_index"][:],weights=shard["sumw"][:,0],minlength=counts.size)
    if not np.allclose(counts.sum(axis=(1,2)), expected.sum(axis=(1,2)), rtol=1e-8, atol=1e-10):
        raise ValueError("MC cell totals differ from the signed MC used to train the map")
    np.testing.assert_array_equal(data.sum(axis=(1,2)), observed_data)
    def stats(hist):
        ratio = hist/hist.mean(axis=(1,2),keepdims=True)
        rms = np.sqrt(np.mean((ratio-1.)**2,axis=(1,2)))
        return dict(cell_rms_percentiles=np.percentile(rms,[0,50,90,95,99,100]).tolist(),
                    largest_cell_rms_index=int(np.argmax(rms)),maximum_absolute_departure=float(np.max(abs(ratio-1))),
                    minimum_angular_yield=float(hist.min()),
                    per_cell_rms=rms.tolist())
    output = dict(percentile_order=[0,50,90,95,99,100],data=stats(data),nominal_mc=stats(counts))
    (wd/"plots/event_quantile_validation.json").write_text(json.dumps(output,indent=2)+"\n")
    print("Actual MC RMS percentiles",output["nominal_mc"]["cell_rms_percentiles"],flush=True)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("directory", type=Path)
    sub = parser.add_subparsers(dest="action", required=True)
    sub.add_parser("prepare")
    build = sub.add_parser("accumulate")
    build.add_argument("sample", choices=MC)
    finish = sub.add_parser("finalize")
    finish.add_argument("--nquantiles", type=int, default=4)
    finish.add_argument("--outdir", type=Path)
    sub.add_parser("check-events")
    args = parser.parse_args()
    if args.action == "prepare":
        prepare(args)
    elif args.action == "accumulate":
        accumulate(args)
    elif args.action == "finalize":
        finalize(args)
    else:
        check_events(args)
