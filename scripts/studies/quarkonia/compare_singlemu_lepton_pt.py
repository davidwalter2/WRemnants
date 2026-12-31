"""Compare the single-muon 60 and 200 GeV cuts and screen high-pT bins using MC."""

import argparse
import csv
import json
from pathlib import Path

import h5py
import numpy as np
import uproot

from build_upsilon_dy_response import angular
from singlemu_upsilon_binning import (
    ABS_Y_EDGES,
    DetectorGrid,
    GEN_PT_EDGES,
    MASS_EDGES,
    RECO_COLUMNS,
    RECO_PT_EDGES,
    power,
)

STATES = ("Y1S", "Y2S", "Y3S", "DY")
TRUTH = ["singleMuTruth" + k for k in ("Valid", "Pt", "AbsY", "Cos", "Phi", "Mass")]
TAIL = [65, 72.5, 80, 87.5, 95, 105, 115, 130, 150, 180, np.inf]
THRESHOLDS = [0, 65, 80, 100, 120, 150, 200]
GEN_TRIALS = [
    (),
    (70,),
    (72,),
    (72.5,),
    (75,),
    (78,),
    (80,),
    (85,),
    (90,),
    (100,),
    (110,),
    (70, 80),
    (72, 85),
    (75, 90),
    (80, 95),
    (80, 100),
    (80, 110),
    (70, 80, 95),
    (75, 90, 105),
    (75, 90, 110),
    (80, 95, 115),
    (80, 100, 125),
    (75, 90, 110, 130),
]


def read_selected(info, cap, include_data=True, data_only=False):
    parts = {}
    for shard in info["shards"]:
        if shard["is_data"] and not include_data:
            continue
        if data_only and not shard["is_data"]:
            continue
        proc = "data" if shard["is_data"] else shard["process"]
        cols = list(RECO_COLUMNS)
        if data_only:
            cols.extend(["run", "luminosityBlock", "event"])
        if cap == 200:
            cols.extend(["trigMuons_pt0", "nonTrigMuons_pt0"])
        if not shard["is_data"]:
            cols.append("nominal_weight")
        if proc in STATES:
            cols.extend(TRUTH)
        scale = shard["pb_per_weight"] * info["lumi_fb"] * 1000.0
        with uproot.open(shard["path"], handler=uproot.source.file.MemmapSource) as f:
            for a in f["Events"].iterate(cols, step_size="24 MB", library="np", how=dict):
                weight = (
                    np.ones(len(a["ptll"]))
                    if shard["is_data"]
                    else a.pop("nominal_weight").astype(float) * scale
                )
                if np.any(~np.isfinite(weight)):
                    raise ValueError(f"Nonfinite weight in {shard['path']}")
                a["weight"] = weight
                if data_only:
                    a["shard"] = np.full(len(weight), int(Path(shard["path"]).parent.name), dtype=np.int32)
                if proc not in parts:
                    parts[proc] = {k: [] for k in a}
                for k, v in a.items():
                    parts[proc][k].append(v)
    return {p: {k: np.concatenate(vals) for k, vals in cols.items()} for p, cols in parts.items()}


def validate_data_subset(old, wide):
    nested = (wide["trigMuons_pt0"] < 60) & (wide["nonTrigMuons_pt0"] < 60)
    keys = ("event", "luminosityBlock", "run", "shard")
    old_order = np.lexsort(tuple(old[k] for k in keys))
    wide_rows = np.flatnonzero(nested)
    new_order = wide_rows[np.lexsort(tuple(wide[k][wide_rows] for k in keys))]
    for field in (*keys, *RECO_COLUMNS):
        np.testing.assert_array_equal(old[field][old_order], wide[field][new_order], err_msg=field)


def write_counts(path, old, wide, check_counts):
    rows = []
    for label, members in [
        ("data", ["data"]),
        ("all_MC", sorted(set(wide) - {"data"})),
        *((p, [p]) for p in sorted(set(wide) - {"data"})),
    ]:
        if not members or any(p not in old or p not in wide for p in members):
            continue
        for edge in THRESHOLDS:
            sums = np.zeros(7)
            for proc in members:
                a, b = old[proc], wide[proc]
                w = b["weight"][b["ptll"] >= edge]
                tag = b["trigMuons_pt0"][b["ptll"] >= edge]
                probe = b["nonTrigMuons_pt0"][b["ptll"] >= edge]
                code = (tag >= 60).astype(int) + 2 * (probe >= 60).astype(int)
                if np.any(tag >= 200) or np.any(probe >= 200):
                    raise ValueError("Skim includes a lepton above the cap")
                sums[0] += a["weight"][a["ptll"] >= edge].sum()
                sums[1:5] += np.bincount(code, w, minlength=4)
                sums[5] += w.sum()
                sums[6] += (w * w).sum()
            archived, bothlow, tagonly, probeonly, bothhigh, allwide, var = sums
            np.testing.assert_allclose(sums[1:5].sum(), allwide, rtol=2e-10, atol=1e-9)
            if label == "data" and check_counts:
                np.testing.assert_equal(bothlow, archived)
            rows.append(
                [
                    label,
                    edge,
                    archived,
                    bothlow,
                    tagonly,
                    probeonly,
                    bothhigh,
                    allwide,
                    allwide - bothlow,
                    allwide / archived if archived else None,
                    np.sqrt(var),
                ]
            )
    with path.open("w") as f:
        out = csv.writer(f)
        out.writerow(
            [
                "process",
                "reco_pt_at_least_GeV",
                "original_60",
                "both_below60_in_wide",
                "only_tag_ge60",
                "only_probe_ge60",
                "both_ge60",
                "full_200",
                "newly_accepted",
                "ratio_200_to_original60",
                "stat_error_full_200",
            ]
        )
        out.writerows(rows)


def train_detector(samples, min_parent_power=10, tail=TAIL):
    base = [x for x in RECO_PT_EDGES if x < 65]
    if tail[0] != 65 or not np.isposinf(tail[-1]):
        raise ValueError("The detector tail must start at 65 GeV and end at infinity")
    seed = DetectorGrid([*base, *tail], GEN_PT_EDGES)
    fine_cos = np.linspace(-1.0, 1.0, 241)
    shape = (len(seed.cells), seed.nphi, len(fine_cos) - 1)
    sums = np.zeros((2, *shape))
    for proc, a in samples.items():
        if proc == "data":
            continue
        cell, phi, c = seed.coordinates(*(a[k] for k in RECO_COLUMNS))
        if np.any(cell < 0):
            raise ValueError("Input contains candidates outside detector grid")
        idx = (cell * seed.nphi + phi) * shape[2] + np.searchsorted(fine_cos[1:-1], c, side="right")
        w = a["weight"]
        for i, wt in enumerate((w, w * w)):
            sums[i] += np.bincount(idx, wt, minlength=np.prod(shape)).reshape(shape)
    full = sums.reshape(2, len(ABS_Y_EDGES) - 1, -1, len(MASS_EDGES) - 1, *shape[1:])
    parents = full.sum(axis=(-2, -1))
    # Recombine adjacent high-pT intervals until all mass and rapidity parents
    # have enough expected statistics for at least one angular bin.
    starts = list(range(len(base))) + [len(base)]
    for end in range(len(base) + 1, parents.shape[2]):
        mu, v = parents[:, :, starts[-1] : end].sum(axis=2)
        if np.min(power(mu, v)) >= min_parent_power:
            starts.append(end)
    while (
        len(starts) > len(base) + 1
        and np.min(power(*parents[:, :, starts[-1] :].sum(axis=2))) < min_parent_power
    ):
        starts.pop()
    pt = np.r_[seed.reco_pt_edges[starts], np.inf]
    grid = DetectorGrid(pt, GEN_PT_EDGES)
    merged = np.add.reduceat(full, starts, axis=2).reshape(2, len(grid.cells), *shape[1:])
    grid.train(*merged, fine_cos)
    return grid


def dy_moments(inventory):
    from wums import ioutils

    native = values = None
    for row in inventory["shards"]:
        if row["process"] != "DY":
            continue
        with h5py.File(row["stats"]) as f:
            h = ioutils.pickle_load_h5py(f[row["sample"]])["output"]["singleMuDYGenMoments"].get()
            if native is None:
                native = h.axes[0].edges
                values = np.zeros((len(native), len(ABS_Y_EDGES) - 1, 9))
            np.testing.assert_allclose(h.axes[0].edges, native)
            values += h.values(flow=True)[..., :9] * row["pb_per_weight"]
    if native is None:
        raise ValueError("Missing unconditional DY moments")
    return native, values


def truth_screen(info, output):
    """Check a common unconditional source for all proposed generator boundaries."""
    from diagnose_upsilon_barrel import minimum_angular_density
    from export_upsilon_reweighting import reference

    points = np.unique(np.r_[GEN_PT_EDGES, [v for trial in GEN_TRIALS for v in trial]])
    y = np.asarray(ABS_Y_EDGES)
    native, values = dy_moments(info)
    ix = np.abs(native[:, None] - points[None, :-1]).argmin(axis=0)
    np.testing.assert_allclose(native[ix], points[:-1], atol=1e-10, rtol=0)
    dy = np.add.reduceat(values, ix, axis=0)
    src = Path(".upsilon_mz_reweight/reference")
    rates = []
    covs = []
    for i, state in enumerate(STATES[:3], 1):
        xsec = next(s["fit_xsec_pb"] for s in info["shards"] if s["process"] == state)
        rate, cov, _ = reference(src, i, points, y, 4, xsec)
        rates.append(rate)
        covs.append(cov)
    bands = sorted(set((lo, hi) for extra in GEN_TRIALS for lo, hi in zip((65, *extra), (*extra, np.inf))))
    with output.open("w") as f:
        out = csv.writer(f)
        out.writerow(
            [
                "process",
                "gen_pt_low",
                "gen_pt_high",
                "absY_low",
                "absY_high",
                "unconditional_rate_pb",
                "reference_integration_error_pb",
                "minimum_density_relative_to_isotropic",
            ]
        )
        for lo, hi in bands:
            keep = (points[:-1] >= lo) & (points[:-1] < hi)
            for j in range(len(y) - 1):
                flat = np.flatnonzero(keep) * (len(y) - 1) + j
                for i, state in enumerate(STATES[:3]):
                    v = covs[i][np.ix_(flat, flat)].sum()
                    out.writerow([state, lo, hi, y[j], y[j + 1], rates[i][keep, j].sum(), np.sqrt(v), 1.0])
                h = dy[keep, j].sum(axis=0)
                out.writerow(["DY", lo, hi, y[j], y[j + 1], h[0], None, minimum_angular_density(h)[0] / h[0]])


def select_signals(samples, grid):
    selected = []
    for state in STATES:
        a = samples[state]
        valid = a[TRUTH[0]].astype(bool) & (a[TRUTH[2]] >= 0) & (a[TRUTH[2]] < ABS_Y_EDGES[-1])
        if state == "DY":
            valid &= (a[TRUTH[5]] >= 8) & (a[TRUTH[5]] < 12)
        reco = grid.indices(*(a[k][valid] for k in RECO_COLUMNS))
        poly, _ = angular(a[TRUTH[3]][valid], a[TRUTH[4]][valid])
        iy = np.searchsorted(ABS_Y_EDGES[1:-1], a[TRUTH[2]][valid], side="right")
        selected.append((a[TRUTH[1]][valid], iy, reco, a["weight"][valid], poly))
    return selected


def precision(grid, selected, moments, gen):
    native, dy = moments
    indices = np.abs(native[:, None] - gen[None, :-1]).argmin(axis=0)
    np.testing.assert_allclose(native[indices], gen[:-1], atol=1e-10, rtol=0)
    dy = np.add.reduceat(dy, indices, axis=0)
    ng, ny = len(gen) - 1, len(ABS_Y_EDGES) - 1
    reference = np.zeros((4, ng, ny, 9))
    reference[..., 0] = 1
    reference[:3, ..., 1] = 2 / 3
    if np.any(dy[..., 0] <= 0):
        return []
    reference[3] = dy / dy[..., :1]
    derivatives = np.zeros((4, ng, ny, 4, grid.nreco))
    for s, (pt, y, reco, w, poly) in enumerate(selected):
        gp = np.searchsorted(gen[1:-1], pt, side="right")
        ref = reference[s, gp, y]
        den = np.einsum("ij,ij->i", poly, ref)
        if np.any(den <= 0):
            return []
        score = poly[:, :4].copy()
        score[:, 0] = np.einsum("ij,ij->i", poly[:, :4], ref[:, :4])
        dx = score * (w / den)[:, None]
        idx = (gp * ny + y) * grid.nreco + reco
        for j in range(4):
            derivatives[s, :, :, j] = np.bincount(idx, dx[:, j], minlength=ng * ny * grid.nreco).reshape(
                ng, ny, grid.nreco
            )
    mu, v = grid.leaves[:, -2:].T
    jac = derivatives.reshape(-1, grid.nreco) / np.sqrt(mu + v)
    gram = jac @ jac.T
    norm = np.sqrt(np.diag(gram))
    if (norm <= 0).any():
        return []
    fisher = gram / np.outer(norm, norm)
    eig = np.linalg.eigvalsh(fisher)
    if eig[0] <= 1e-10 * eig[-1]:
        return []
    cov = np.linalg.inv(fisher) / np.outer(norm, norm)
    err = np.sqrt(cov.diagonal())
    corr = cov / np.outer(err, err)
    indices = np.arange(err.size).reshape(4, ng, ny, 4)
    rows = []
    for s, state in enumerate(STATES):
        for i in np.flatnonzero(gen[:-1] >= 65):
            for j in range(ny):
                cols = indices[s, i, j]
                rows.append(
                    [
                        state,
                        gen[i],
                        gen[i + 1],
                        ABS_Y_EDGES[j],
                        ABS_Y_EDGES[j + 1],
                        *err[cols],
                        corr[cols[0], cols[3]],
                        eig[-1] / eig[0],
                    ]
                )
    return rows


def finalize(outdir, path, extra, info, alternative_grid=None):
    """Write the chosen full-sample grid and its selected- versus expected-yield tables."""
    if not info["complete"]:
        raise ValueError("The final detector grid requires the complete inventory")
    gen = [*GEN_PT_EDGES[:-1], *extra, np.inf]
    grid = DetectorGrid.read(outdir / "candidate_reco.hdf5")
    with (outdir / "generator_precision.csv").open() as f:
        edge_key = ",".join(f"{edge:g}" for edge in extra)
        all_rows = list(csv.DictReader(f))
        precision_rows = [r for r in all_rows if r["extra_edges_above65"] == edge_key]
        inclusive_rows = [r for r in all_rows if r["extra_edges_above65"] == ""]
    with (outdir / "unconditional_tail.csv").open() as f:
        truth_rows = list(csv.DictReader(f))
    with (outdir / "lepton_pt_acceptance.csv").open() as f:
        counts = list(csv.DictReader(f))
    n = len(extra) + 1
    if len(precision_rows) != n * 3 * len(STATES):
        raise ValueError("The selected grid did not pass the simultaneous Fisher-rank check")
    for lo, hi in zip(gen[-n - 1 : -1], gen[-n:]):
        truth = [r for r in truth_rows if float(r["gen_pt_low"]) == lo and float(r["gen_pt_high"]) == hi]
        values = np.asarray(
            [
                [float(r["unconditional_rate_pb"]), float(r["minimum_density_relative_to_isotropic"])]
                for r in truth
            ]
        )
        if len(truth) != 12 or not np.all(np.isfinite(values) & (values > 0)):
            raise ValueError(f"Undefined generator reference or nonpositive DY density in {lo}–{hi} GeV")

    def edge_values(edges):
        return [float(x) if np.isfinite(x) else None for x in edges]

    def edge_text(edges):
        return ", ".join(f"{x:g}" if np.isfinite(x) else "∞" for x in edges)

    def table(head, rows):
        return (
            "<table><thead><tr>"
            + "".join(f"<th>{x}</th>" for x in head)
            + "</tr></thead><tbody>"
            + "".join("<tr>" + "".join(f"<td>{x}</td>" for x in row) + "</tr>" for row in rows)
            + "</tbody></table>"
        )

    selected = [r for r in counts if r["process"] == "data"]
    expected = {r["reco_pt_at_least_GeV"]: r for r in counts if r["process"] == "all_MC"}
    yields = []
    for r in selected:
        threshold = r["reco_pt_at_least_GeV"]
        d = lambda key: f"{float(r[key]):,.0f}"
        ratio = float(r["ratio_200_to_original60"]) if r["ratio_200_to_original60"] else None
        yields.append(
            [
                threshold,
                d("original_60"),
                d("full_200"),
                d("newly_accepted"),
                f"{ratio:.2f}" if ratio else "—",
                d("only_tag_ge60"),
                d("only_probe_ge60"),
                d("both_ge60"),
                f"{float(expected[threshold]['full_200']):,.0f}",
            ]
        )
    forecast = []
    bins = [(lo, hi, precision_rows, "") for lo, hi in zip(gen[-n - 1 : -1], gen[-n:])]
    if extra:
        bins.insert(0, (65.0, np.inf, inclusive_rows, " (inclusive comparison)"))
    for lo, hi, input_rows, suffix in bins:
        for proc in STATES:
            rows = [r for r in input_rows if r["process"] == proc and float(r["gen_pt_low"]) == lo]

            def span(key, scale=1):
                a = [float(r[key]) * scale for r in rows]
                return f"{min(a):.2f}–{max(a):.2f}"

            label = f"{lo:g}–{hi:g}" if np.isfinite(hi) else f"≥{lo:g}"
            forecast.append(
                [
                    label + suffix,
                    proc,
                    span("relative_error_UL", 100),
                    span("error_A0"),
                    span("error_A1"),
                    span("error_A2"),
                    span("corr_UL_A2"),
                ]
            )
    text = [
        '<!doctype html><meta charset="utf-8"><meta name="viewport" content="width=device-width"><title>Raising the single-muon lepton pT cap</title>',
        "<style>body{font:16px/1.5 system-ui,sans-serif;color:#202124;max-width:75rem;margin:2rem auto;padding:0 1rem}table{border-collapse:collapse}th,td{text-align:right;padding:.35rem .65rem;border-bottom:1px solid #ccc}</style>",
        "<h1>Raising the lepton pT ceiling from 60 to 200 GeV</h1>",
        f"<p>Both selections use the same {info['lumi_fb']:.4f} fb⁻¹ of 2016 post-VFP SingleMuon data and the same dimuon mass window, 8.8–10.8 GeV, with |Y| &lt; 2.4. The tag threshold is 26 GeV and the loose probe threshold is 3 GeV.</p>",
        "<p>Threshold rows are cumulative in reconstructed dimuon pT. The tag-only, probe-only and both columns partition the added events according to which lepton reaches 60 GeV. Applying the original ceiling to both leptons in the 200 GeV selection reproduces the original observed counts at every threshold.</p>",
        table(
            [
                "pT(μμ) ≥ [GeV]",
                "Observed, 60",
                "Observed, 200",
                "Added",
                "Gain",
                "Tag only",
                "Probe only",
                "Both",
                "Expected, 200",
            ],
            yields,
        ),
        f"<h2>Unfolding bins</h2><p>The chosen pre-FSR pT edges in GeV are [{edge_text(gen)}]. The detector edges are [{edge_text(grid.reco_pt_edges)}]. Both use |Y| edges [{edge_text(ABS_Y_EDGES)}]. The expected MC mixture determines the high-pT detector bins and angular merges.</p>",
        "<p>This comparison propagates the four-state binned detector response at nominal helicities using variance μ + Σw² in each reconstructed bin. The expected errors profile all other helicity parameters while keeping the systematic nuisance parameters fixed. Each range spans the three generator rapidity intervals.</p>",
        table(
            ["Gen pT [GeV]", "Process", "Rate error [%]", "σ(A₀)", "σ(A₁)", "σ(A₂)", "ρ(rate,A₂)"], forecast
        ),
        '<p><a href="lepton_pt_acceptance.csv">Counts by process and threshold</a> · <a href="generator_precision.csv">Candidate generator binning scan</a> · <a href="unconditional_tail.csv">Generator rates and angular-density checks</a></p>',
    ]
    if alternative_grid is not None:
        alternative = DetectorGrid.read(alternative_grid / "candidate_reco.hdf5")
        with (alternative_grid / "generator_precision.csv").open() as f:
            alt_rows = [r for r in csv.DictReader(f) if r["extra_edges_above65"] == edge_key]
        rows = []
        for name, detector, candidates in [
            ("Chosen", grid, precision_rows), ("Finer detector pT", alternative, alt_rows)
        ]:
            tail_edges = detector.reco_pt_edges[detector.reco_pt_edges >= 65]
            upper = [r for r in candidates if float(r["gen_pt_low"]) == gen[-2]]
            rows.append([
                name, edge_text(tail_edges), f"{100*max(float(r['relative_error_UL']) for r in upper):.1f}",
                *(f"{max(float(r[k]) for r in upper):.2f}" for k in ("error_A0", "error_A1", "error_A2")),
            ])
        text.extend([
            "<h2>Tradeoff between detector pT and angular resolution</h2>",
            f"<p>For the generator bin above {gen[-2]:g} GeV, the table shows the largest expected error "
            "across the four processes and three rapidity intervals. Combining detector pT intervals "
            "allows more bins in the Collins–Soper angles at the same minimum statistical power.</p>",
            table(["Detector grid", "Detector tail edges [GeV]", "Rate error [%]", "σ(A₀)", "σ(A₁)", "σ(A₂)"],
                  rows),
        ])
    (outdir / "cut_comparison.html").write_text("\n".join(text) + "\n")
    obj = {"gen_pt": edge_values(gen), "reco_pt": edge_values(grid.reco_pt_edges)}
    tmp = path.with_suffix(".part.json")
    tmp.write_text(json.dumps(obj, indent=2) + "\n")
    tmp.replace(path)


def main():
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("inventory", type=Path)
    p.add_argument("outdir", type=Path)
    p.add_argument("--original", type=Path, default=Path(".upsilon_singlemu/inventory.json"))
    p.add_argument("--counts-only", action="store_true")
    p.add_argument(
        "--data-only", action="store_true", help="Write observed cut gains once every data shard has finished"
    )
    p.add_argument(
        "--truth-only", action="store_true", help="Screen unconditional MC before new detector processing"
    )
    p.add_argument(
        "--baseline-scan",
        action="store_true",
        help="Screen generator precision with the archived 60 GeV candidate selection",
    )
    p.add_argument("--final-grid", type=Path, help="Finalize a grid after reviewing the completed scan")
    p.add_argument("--alternative-grid", type=Path, help="Include a finer detector grid in the final report")
    p.add_argument("--extra-gen", type=float, nargs="*", help="Selected generator boundaries above 65 GeV")
    p.add_argument("--no-scan", action="store_true", help="Write counts and candidate reco grid only")
    p.add_argument(
        "--min-parent-power",
        type=float,
        default=10,
        help="Minimum expected power before splitting any high-pT detector mass and rapidity parent",
    )
    p.add_argument(
        "--tail",
        type=float,
        nargs="+",
        default=TAIL,
        help="Candidate detector pT boundaries from 65 GeV through infinity",
    )
    args = p.parse_args()
    args.outdir.mkdir(parents=True, exist_ok=True)
    previous = json.loads(args.original.read_text())
    if args.truth_only:
        truth_screen(previous, args.outdir / "unconditional_tail.csv")
        return
    current = json.loads(args.inventory.read_text())
    if args.final_grid is not None:
        if args.extra_gen is None:
            p.error("--final-grid requires --extra-gen")
        finalize(args.outdir, args.final_grid, args.extra_gen, current, args.alternative_grid)
        return
    if args.data_only:
        required = {s["sample"] for s in previous["shards"] if s["is_data"]}
        for sample in required:
            if current["input_file_counts"].get(sample) != previous["input_file_counts"][sample]:
                raise ValueError(f"Incomplete SingleMuon input for {sample}")
        np.testing.assert_allclose(
            previous["processed_data_lumi_fb"], current["processed_data_lumi_fb"], rtol=0.0, atol=1e-8
        )
        wide = read_selected(current, 200, data_only=True)
        old = read_selected(previous, 60, data_only=True)
        validate_data_subset(old["data"], wide["data"])
        write_counts(args.outdir / "lepton_pt_acceptance.csv", old, wide, True)
        return
    if args.baseline_scan:
        wide = read_selected(previous, 60, include_data=False)
    else:
        wide = read_selected(current, 200)
        old = read_selected(previous, 60)
        write_counts(args.outdir / "lepton_pt_acceptance.csv", old, wide, current["complete"])
        if args.counts_only:
            return
    grid = train_detector(wide, args.min_parent_power, args.tail)
    leaf_power = power(*grid.leaves[:, -2:].T)
    if current["complete"] and not np.all(np.isfinite(leaf_power) & (leaf_power >= grid.min_power)):
        raise ValueError("The complete MC mixture has a detector bin below the required statistical power")
    print(
        "Candidate reco edges",
        grid.reco_pt_edges.tolist(),
        "minimum power",
        leaf_power.min(),
        flush=True,
    )
    grid.write(args.outdir / "candidate_reco.hdf5")
    if args.no_scan:
        return
    selected = select_signals(wide, grid)
    moments = dy_moments(previous)  # the lepton cut does not affect the unconditional generator sample
    if current["complete"] and not args.baseline_scan:
        truth_screen(previous, args.outdir / "unconditional_tail.csv")
    with (args.outdir / "generator_precision.csv").open("w") as f:
        out = csv.writer(f)
        out.writerow(
            [
                "extra_edges_above65",
                "process",
                "gen_pt_low",
                "gen_pt_high",
                "absY_low",
                "absY_high",
                "relative_error_UL",
                "error_A0",
                "error_A1",
                "error_A2",
                "corr_UL_A2",
                "normalized_fisher_condition",
            ]
        )
        for extra in GEN_TRIALS:
            gen = np.r_[GEN_PT_EDGES[:-1], extra, np.inf]
            rows = precision(grid, selected, moments, gen)
            out.writerows([",".join(f"{edge:g}" for edge in extra), *r] for r in rows)
            print(
                "Above 65",
                extra,
                "worst expected relative rate and A2 errors",
                (
                    tuple(np.max(np.asarray([r[5:9] for r in rows]), axis=0)[[0, 3]])
                    if rows
                    else "unidentified"
                ),
                flush=True,
            )


if __name__ == "__main__":
    main()
