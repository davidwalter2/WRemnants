"""Build joint detector histograms and linearized pre-FSR spin-response templates.

Inputs are Events shards from upsilon_unfolding.py and the measured binning scan.
Outputs are per-sample sparse histograms in HDF5, with integer detector and truth
indices. The generator normalization in these inputs is conditional on the skim.
"""

import argparse
import json
from pathlib import Path

import h5py
import numpy as np
import uproot

from plot_upsilon_unfolding import source_files
from wremnants.upsilon_samples import PB_PER_GEN_WEIGHT, SAMPLES, discover

RECO = ("pt", "y", "mass", "costheta", "phi")
MOMENTS = ("nominal", "lambda_theta", "lambda_phi", "lambda_theta_phi")


def spin_basis(c, phi):
    # Derivatives of the normalized parity-even decay density at lambda=0.
    # Assumes isotropic decays before generator filters and reconstruction.
    s2 = np.maximum(0.0, 1.0 - c * c)
    return np.column_stack(
        (
            np.ones_like(c),
            c * c - 1 / 3,
            s2 * np.cos(2 * phi),
            2 * c * np.sqrt(s2) * np.cos(phi),
        )
    )


def reco_index(a, edges):
    indices = [a["cat"] - 1]
    dims = [2]
    for name in RECO:
        v = a[name]
        if not np.isfinite(v).all():
            raise ValueError(f"Nonfinite selected reco {name}")
        e = edges[name]
        if name == "phi":
            v = (v + np.pi) % (2 * np.pi) - np.pi
        if name == "costheta":
            v = np.minimum(v, np.nextafter(1.0, 0.0))
        # Explicit lower and upper flow coordinates on every axis.
        indices.append(np.searchsorted(e, v, side="right"))
        dims.append(len(e) + 1)
    return np.ravel_multi_index(indices, dims), dims


def truth_index(a, pt_edges, y_edges, active):
    p = np.searchsorted(pt_edges, a["genpt"], side="right") - 1
    y = np.searchsorted(y_edges, np.abs(a["geny"]), side="right") - 1
    npbins, nybins = active.shape
    inside = (p >= 0) & (p < npbins) & (y >= 0) & (y < nybins)
    inside[inside] &= active[p[inside], y[inside]]
    tagged = a["matched"] & (a["state"] >= 1) & (a["state"] <= 3)
    good = inside & tagged & np.isfinite(a["gencostheta"]) & np.isfinite(a["genphi"])
    # 0 unmatched, 1..3 matched signal outside active space (one per state).
    idx = np.where(tagged, a["state"], 0)
    idx[good] = 4 + ((a["state"][good] - 1) * npbins + p[good]) * nybins + y[good]
    return idx, good


def fill_shard(path, sample, edges, truth, out):
    active = np.array(truth["common_mask"], dtype=bool)
    ntruth = 4 + 3 * active.size
    # Each row stores the four template sums and their four MC sumw2 values.
    # Reduce each chunk separately, then merge its occupied cells within file.
    keys, sums = [], []
    expected_weight = expected_variance = 0.0
    with uproot.open(path, handler=uproot.source.file.MemmapSource) as src:
        out.attrs["sources"] = str(src["metadata"])
        tree = src["Events"]
        for a in tree.iterate(
            [
                "cat",
                *RECO,
                "state",
                "matched",
                "genpt",
                "geny",
                "gencostheta",
                "genphi",
                "weight",
            ],
            step_size=300_000,
            library="np",
        ):
            sel = a["cat"] > 0
            if not np.any(sel):
                continue
            a = {k: v[sel] for k, v in a.items()}
            r, _ = reco_index(a, edges)
            t, good = truth_index(a, truth["pt_edges"], truth["abs_y_edges"], active)
            w = a["weight"] * PB_PER_GEN_WEIGHT.get(sample, 1.0)
            expected_weight += w.sum()
            expected_variance += np.dot(w, w)
            bins, inv = np.unique(r * ntruth + t, return_inverse=True)
            contributions = np.zeros((len(w), 4))
            contributions[:, 0] = w
            contributions[good] = w[good, None] * spin_basis(
                a["gencostheta"][good], a["genphi"][good]
            )
            values = np.column_stack(
                [
                    np.bincount(inv, weights=col)
                    for arr in (contributions, contributions**2)
                    for col in arr.T
                ]
            )
            keys.append(bins)
            sums.append(values)
    keys = np.concatenate(keys) if keys else np.empty(0, dtype=int)
    bins, inv = np.unique(keys, return_inverse=True)
    sums = np.concatenate(sums) if sums else np.empty((0, 8))
    total = np.column_stack([np.bincount(inv, weights=col) for col in sums.T])
    if not np.allclose(
        total[:, [0, 4]].sum(axis=0), [expected_weight, expected_variance], rtol=1e-10
    ):
        raise ValueError(
            f"Joint histogram totals disagree with selected event weights in {path}"
        )
    for name, values in (
        ("reco_index", bins // ntruth),
        ("truth_index", bins % ntruth),
        ("sumw", total[:, :4]),
        ("sumw2", total[:, 4:]),
    ):
        out.create_dataset(name, data=values, compression="lzf")


def choose(trials, winner, override, name):
    index = winner if override is None else override
    if index is None or not 0 <= index < len(trials):
        raise ValueError(
            f"No eligible {name} trial. Select an explicit diagnostic trial with --{name}-trial."
        )
    return trials[index]


def main():
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("input", type=Path)
    p.add_argument("scan", type=Path)
    p.add_argument("output", type=Path)
    p.add_argument("--detector-trial", type=int)
    p.add_argument("--truth-trial", type=int)
    args = p.parse_args()
    scan = json.loads(args.scan.read_text())
    tr = scan["truth"]["stitched"]
    truth = choose(tr["trials"], tr["candidate"], args.truth_trial, "truth")
    detector = choose(
        scan["detector"], scan["detector_candidate"], args.detector_trial, "detector"
    )
    groups, origins = source_files(args.input, True)
    if set(origins.get("data", [])) != set(discover("data")):
        raise ValueError("Incomplete data inventory")
    edges = {k: np.array(detector["edges"][k]) for k in RECO}
    # The scan JSON rounds printed edges. Restore exact mathematical angle endpoints.
    edges["phi"] = np.linspace(-np.pi, np.pi, len(edges["phi"]))
    temp = args.output.with_suffix(".part.hdf5")
    with h5py.File(temp, "w") as out:
        out.attrs["moments"] = json.dumps(MOMENTS)
        out.attrs["normalization"] = (
            "data counts; stitched MC in pb, no detector corrections"
        )
        out.attrs["reco_axes"] = json.dumps(["category", *RECO])
        out.attrs["reco_shape"] = [2, *(len(edges[n]) + 1 for n in RECO)]
        out.attrs["truth_index"] = (
            "0 unmatched/data; 1..3 outside active grid; 4+((state-1)*npt+ipt)*ny+iy"
        )
        for name, values in edges.items():
            out.create_dataset("axes/" + name, data=values)
        for key in ("pt_edges", "abs_y_edges", "common_mask"):
            out.create_dataset("truth/" + key, data=truth[key])
        for sample in SAMPLES:
            for shard in groups[sample]:
                fill_shard(
                    shard,
                    sample,
                    edges,
                    truth,
                    out.create_group("shards/" + shard.stem),
                )
            print("Filled", sample, flush=True)
    temp.replace(args.output)


if __name__ == "__main__":
    main()
