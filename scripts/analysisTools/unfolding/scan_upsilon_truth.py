"""Compare all adjacent truth-pT mergers for the rate and spin response.

Run with OPENBLAS_NUM_THREADS=1 and --workers N. The HDF5 output evaluates
reconstructed cross sections in pb from absolute preFSR sigma*BR in pb and
dimensionless lambda parameters. Each state's fit parameters are independent.
"""

import argparse
import hashlib
import json
import multiprocessing as mp
from pathlib import Path

import h5py
import numpy as np
from scipy import linalg

COMPONENTS = ("sigmaBR_pb", "lambda_theta", "lambda_phi", "lambda_theta_phi")
MODES = (
    "merge_rate_and_spin",
    "fine_rate_tied_spin",
    "merge_rate_and_spin_forward_control_spin_tied",
    "fine_rate_tied_spin_forward_control_spin_tied",
)


def input_response(path):
    with h5py.File(path) as f:
        grid = f["truth/cells"][:]
        nreco = len(f["detector/cells"]) * int(f.attrs["nquantiles"]) ** 2
        design = np.zeros((2, nreco, 3, 4, len(grid)))
        totals = np.zeros((2, nreco))
        for name, shard in f["shards"].items():
            if name.startswith("data_"):
                continue
            fold = int(name.split("_")[1].split("of")[0]) % 2
            r = shard["reco_index"][:]
            t = shard["truth_index"][:]
            w = shard["sumw"][:]
            totals[fold] += np.bincount(r, weights=w[:, 0], minlength=nreco)
            good = t >= 4
            state, cell = np.divmod(t[good] - 4, len(grid))
            for k in range(4):
                np.add.at(design[fold, :, :, k, :], (r[good], state, cell), w[good, k])
    return grid, design.reshape(2, nreco, -1), totals


def grams(folds, totals):
    mu = totals.sum(axis=0)
    use = mu > 0
    d = folds[:, use, :] / np.sqrt(mu[use, None])
    full = d.sum(axis=0)
    exposure = totals.sum(axis=1)
    half_difference = (d[0] / exposure[0] - d[1] / exposure[1]) * exposure.sum() / 2
    return full.T @ full, half_difference.T @ half_difference


def block_starts(grid, optional, mask, mode):
    fixed = np.flatnonzero(grid[:, 2] <= 20)
    ties = sorted([*fixed, *(v for k, v in enumerate(optional) if mask & (1 << k))])
    spin_ties = ties
    if mode.endswith("forward_control_spin_tied"):
        spin_ties = [
            c for c in ties if not (grid[c, 0] == grid[:, 0].max() and grid[c, 2] == 20)
        ]
    rate_ties = np.arange(len(grid)) if mode.startswith("fine_rate") else ties
    starts = np.concatenate(
        [
            (s * 4 + k) * len(grid) + np.asarray(rate_ties if k == 0 else spin_ties)
            for s in range(3)
            for k in range(4)
        ]
    )
    return starts


def collapse(matrix, starts):
    return np.add.reduceat(np.add.reduceat(matrix, starts, axis=0), starts, axis=1)


def solve(g, e):
    inverse_length = 1 / np.sqrt(np.diag(g))
    scaling = inverse_length[:, None] * inverse_length
    g = g * scaling
    e = e * scaling
    n = len(g)
    largest = linalg.eigvalsh(e, g, subset_by_index=(n - 1, n - 1), check_finite=False)[
        0
    ]
    return float(np.sqrt(max(0.0, largest)))


def init_worker(grid, optional, g, e):
    global worker_inputs
    worker_inputs = (grid, optional, g, e)


def evaluate(mask):
    grid, optional, g, e = worker_inputs
    estimates = []
    for mode in MODES:
        starts = block_starts(grid, optional, mask, mode)
        cg, ce = collapse(g, starts), collapse(e, starts)
        high = np.ix_(
            grid[starts % len(grid), 2] >= 20, grid[starts % len(grid), 2] >= 20
        )
        estimates.append((len(starts), solve(cg, ce), solve(cg[high], ce[high])))
    return mask, estimates


def parameter_map(grid, prior, starts):
    # The fine matrix is ordered by (state, component, cell) for contiguous sums.
    # HDF5 fine_to_fit axes reproduce response_per_pb's state,cell,component axes.
    index = np.empty((3, len(grid), 4), dtype=int)
    coefficient = np.empty_like(index, dtype=float)
    params = []
    for p, (a, b) in enumerate(zip(starts, [*starts[1:], index.size])):
        s, rem = divmod(int(a), 4 * len(grid))
        k, cell = divmod(rem, len(grid))
        group = np.arange(cell, cell + int(b - a))
        yl, yh, lo, _ = grid[cell]
        hi = grid[group[-1], 3]
        name = f"Y{s+1}S_{COMPONENTS[k]}_absy{yl:g}to{yh:g}_pt{lo:g}to{hi:g}".replace(
            ".", "p"
        )
        sigma = prior[s, group].sum()
        params.append(
            dict(
                name=name,
                state=s + 1,
                component=COMPONENTS[k],
                abs_y=[yl, yh],
                pt_GeV=[lo, hi if np.isfinite(hi) else None],
                fine_truth_cells=group.tolist(),
                reference=float(sigma) if k == 0 else 0.0,
            )
        )
        index[s, group, k] = p
        coefficient[s, group, k] = (
            prior[s, group] / sigma if k == 0 else prior[s, group]
        )
    return params, index, coefficient


def write_fit(directory, grid, starts, folds, totals):
    with h5py.File(directory / "response_per_pb.hdf5") as source:
        np.testing.assert_equal(grid, source["truth_cells"][:])
        prior = source["reference_sigma_times_BR_pb"][:]
        per_pb = source["response"][:]
        nominal = source["nominal_reco_pb"][:]
        data = source["data"][:]
        background = source["background_pb"][:]
        map_hash = source.attrs["map_sha256"]
    params, index, coefficient = parameter_map(grid, prior, starts)
    jac = np.zeros((len(nominal), len(params)))
    for s, cell, k in np.ndindex(index.shape):
        jac[:, index[s, cell, k]] += coefficient[s, cell, k] * per_pb[s, cell, :, k]
    ref = np.array([p["reference"] for p in params])
    np.testing.assert_allclose(nominal, jac @ ref + background.sum(axis=0))
    np.testing.assert_allclose(totals.sum(axis=0), nominal)
    signed_design = np.add.reduceat(folds.sum(axis=0), starts, axis=1)
    np.testing.assert_allclose(
        jac * np.where(ref > 0, ref, 1), signed_design, atol=1e-13
    )
    path = directory / "truth_fit_jacobian.hdf5"
    tmp = path.with_suffix(".part.hdf5")
    with h5py.File(tmp, "w") as f:
        f.attrs["model"] = (
            "mu_reco_pb = nominal_reco_pb + jacobian @ (parameters - reference)"
        )
        f.attrs["map_sha256"] = map_hash
        f.attrs["fine_moments"] = json.dumps(COMPONENTS)
        f.attrs["mapping"] = (
            "jacobian[r,p] = sum response_per_pb.hdf5:response[s,c,r,k] * "
            "fine_to_fit_coefficient[s,c,k] for fine_to_fit[s,c,k] == p"
        )
        f["names"] = np.asarray([p["name"] for p in params], dtype=h5py.string_dtype())
        f["reference"] = ref
        f["nominal_reco_pb"] = nominal
        f["data"] = data
        f["background_pb"] = background
        f["fine_truth_cells"] = grid
        f["fine_to_fit"] = index
        f["fine_to_fit_coefficient"] = coefficient
        f.create_dataset("jacobian", data=jac, compression="gzip", compression_opts=1)
    tmp.replace(path)
    return params


def selected(rows, limit):
    good = [r for r in rows if r[3] <= limit]
    return (
        min(good, key=lambda r: (-r[2], -int(r[1].startswith("fine_rate")), r[3], r[0]))
        if good
        else None
    )


def run(directory, workers):
    path = directory / "templates_quantiles.hdf5"
    grid, folds, totals = input_response(path)
    g, e = grams(folds, totals)
    lengths = np.sqrt(np.diag(g))
    eigen = linalg.eigvalsh(g / lengths / lengths[:, None])
    if eigen[0] <= 1e-12 * eigen[-1]:
        raise ValueError("Fine response is rank deficient")
    for rapidity in np.unique(grid[:, :2], axis=0):
        idx = np.flatnonzero(np.all(grid[:, :2] == rapidity, axis=1))
        if (
            not np.all(np.diff(idx) == 1)
            or not np.array_equal(grid[idx[0], 2:], [13, 20])
            or not np.array_equal(grid[idx[:-1], 3], grid[idx[1:], 2])
        ):
            raise ValueError(
                "Expected a contiguous truth grid with a separate 13–20 bin"
            )
    optional = np.flatnonzero(grid[:, 2] > 20)
    count = 1 << len(optional)
    init_worker(grid, optional, g, e)
    print("Coarsest, finest:", evaluate(0), evaluate(count - 1), flush=True)
    rows = []
    with mp.Pool(
        workers, initializer=init_worker, initargs=(grid, optional, g, e)
    ) as pool:
        for mask, estimates in pool.imap(evaluate, range(count), chunksize=32):
            for mode, (n, split, high_split) in zip(MODES, estimates):
                rows.append((mask, mode, n, split, high_split))
    # Report the best discrepancy at each resolution in both design families.
    frontier = []
    for mode in MODES:
        for n in sorted({r[2] for r in rows if r[1] == mode}):
            subset = [r for r in rows if r[1] == mode and r[2] == n]
            frontier.append(min(subset, key=lambda r: r[3]))
    separate = [r for r in rows if r[1] in MODES[:2]]
    tied = [r for r in rows if r[1] in MODES[2:]]
    targets = [selected(rows, t) for t in (0.35, 0.5)]
    # Once control directions limit the overall metric, retain models within
    # 2% of the best global split. Inside that band, optimize the requested
    # >=20 GeV subspace with the same thresholds and resolution priorities.
    floor = min(r[3] for r in rows)
    near_floor = [r for r in rows if r[3] <= 1.02 * floor]
    high_targets = []
    for limit in (0.35, 0.50):
        ok = [r for r in near_floor if r[4] <= limit]
        high_targets.append(
            min(
                ok,
                key=lambda r: (-r[2], -int(r[1].startswith("fine_rate")), r[4], r[3]),
            )
            if ok
            else None
        )
    winner = next(
        (r for r in targets + high_targets if r is not None),
        min(near_floor, key=lambda r: r[4]),
    )
    mask, mode, n, split, high_split = winner
    starts = block_starts(grid, optional, mask, mode)
    ranked = collapse(g, starts)
    lengths = np.sqrt(np.diag(ranked))
    eig = linalg.eigvalsh(ranked / lengths / lengths[:, None])
    params = write_fit(directory, grid, starts, folds, totals)
    control = np.asarray([p["pt_GeV"][1] == 20 for p in params])
    control = np.ix_(control, control)
    control_split = solve(ranked[control], collapse(e, starts)[control])
    errnorm = collapse(e, starts) / lengths / lengths[:, None]
    _, worst = linalg.eigh(
        errnorm, ranked / lengths / lengths[:, None], subset_by_index=(n - 1, n - 1)
    )
    v = worst[:, 0] / np.max(np.abs(worst))
    dominant = [(params[k]["name"], float(v[k])) for k in np.argsort(-np.abs(v))[:5]]
    report = dict(
        source_sha256=hashlib.sha256(path.read_bytes()).hexdigest(),
        metric="sqrt(max eigenvalue of exposure-balanced half-difference Gram relative to summed-response Gram); nominal Poisson row weights; even/odd input shard IDs",
        fold_pb=totals.sum(axis=1).tolist(),
        positive_detector_cells=int(np.sum(totals.sum(axis=0) > 0)),
        rule="Prefer split <=0.35, then <=0.50. Maximize total free parameters within the first achievable target, prefer fine rates on ties, then minimize split. If neither target is reached, restrict to full designs within 2% relative of the smallest full split, apply the same 0.35/0.50 target and resolution priority to the >=20 GeV-only columns (ties by >=20-only split, then full split), otherwise minimize the >=20-only split inside this band.",
        tested_hypotheses=len(rows),
        optional_boundaries=[
            dict(bit=i, abs_y=grid[c, :2].tolist(), pt_GeV=grid[c, 2])
            for i, c in enumerate(optional)
        ],
        scan_columns=[
            "kept_above20_boundary_bitmask",
            "mode",
            "parameters",
            "worst_split",
            "worst_split_pt_ge20_control_held_fixed",
        ],
        best_at_targets={"0.35": targets[0], "0.50": targets[1]},
        best_by_resolution=frontier,
        best_high_pt_near_full_floor={"0.35": high_targets[0], "0.50": high_targets[1]},
        minimum_full_split=floor,
        control_only_worst_split=control_split,
        worst_mode=dominant,
        families={
            name: dict(
                min_full_split=min(r[3] for r in group),
                best_full_target_035=selected(group, 0.35),
                best_full_target_050=selected(group, 0.50),
            )
            for name, group in (
                ("independent_control_polarization", separate),
                ("tied_forward_control_polarization", tied),
            )
        },
        control_tie="Only the three forward spin coefficients can be shared across 20 GeV; all 13–20 GeV cross sections stay independent. >=20 diagnostic varies columns starting at 20 GeV or higher, holding shared control coefficients fixed.",
        selected=winner,
        selected_rank=int(np.sum(eig > eig[-1] * 1e-12)),
        selected_column_normalized_condition=float(np.sqrt(eig[-1] / eig[0])),
        parameters=params,
        jacobian="truth_fit_jacobian.hdf5",
        scan=rows,
    )
    output = directory / "truth_scan.json"
    temp = output.with_suffix(".part.json")
    temp.write_text(json.dumps(report, allow_nan=False, separators=(",", ":")) + "\n")
    temp.replace(output)
    print("Selected, best at targets:", winner, targets, flush=True)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("directory", type=Path)
    parser.add_argument("--workers", type=int, default=1)
    args = parser.parse_args()
    run(args.directory, args.workers)
