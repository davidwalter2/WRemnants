"""Compute selected pT migrations and the truth extrapolation in the first Υ bin."""

import argparse
import json
from pathlib import Path

import numpy as np

from build_upsilon_barrel import sample_chunks
from build_upsilon_quantiles import BR_MUMU
from wremnants.upsilon_samples import PB_PER_GEN_WEIGHT


def generator_spectrum(directory, edges):
    """Average the four unfiltered Pythia replicas in each hard-scatter stratum."""
    strata = {}
    for meta_path in sorted((directory / "gen").glob("gen_*.csv.json")):
        meta = json.loads(meta_path.read_text())
        a = np.genfromtxt(meta_path.with_suffix(""), delimiter=",", names=True,
                          usecols=("state", "pt", "y", "weight"))
        if len(a) != meta["decays"]:
            raise ValueError(f"Incomplete inclusive sample in {meta_path}")
        selected = a[np.abs(a["y"]) < 1.4]
        state = selected["state"].astype(int)
        weight = selected["weight"] * BR_MUMU[state] * meta["sigma_pb"] / meta["sumw"]
        spectrum = np.stack([np.histogram(selected["pt"][state == s], edges, weights=weight[state == s])[0]
                             for s in (1, 2, 3)])
        strata.setdefault(tuple(meta["pthat"]), []).append((spectrum, meta["sigma_pb"]))
    if len(strata) != 7 or any(len(rep) != 4 for rep in strata.values()):
        raise ValueError("Incomplete unfiltered generator stratification")
    total = sum(np.mean([v for v, xs in rep], axis=0) for rep in strata.values())
    return total * (658100.0 / sum(np.mean([xs for v, xs in rep]) for rep in strata.values()))


def main():
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("shards", type=Path)
    p.add_argument("generator", type=Path)
    p.add_argument("outdir", type=Path)
    args = p.parse_args()
    reco = np.array([13, 20, 21, 22, 23, 24, 25, 26, 27, 28, 30, 32, 35, 38, 42, 47, np.inf])
    truth = np.array([0, 20, 22, 24, 26, 28, 32, 38, 47, np.inf])
    fine_truth = np.union1d(truth, [8, 13])
    accepted = np.zeros((3, len(fine_truth) - 1, len(reco) - 1))
    for sample in PB_PER_GEN_WEIGHT:
        for a, w in sample_chunks(args.shards, sample, ["genpt", "geny"]):
            fid = np.abs(a["geny"]) < 1.4
            r = np.searchsorted(reco, a["pt"][fid], side="right") - 1
            g = np.searchsorted(fine_truth, a["genpt"][fid], side="right") - 1
            idx = np.ravel_multi_index((a["state"][fid] - 1, g, r), accepted.shape)
            accepted.flat[:] += np.bincount(idx, weights=w[fid], minlength=accepted.size)
    spectrum = generator_spectrum(args.generator, fine_truth)
    start = np.searchsorted(fine_truth, truth[:-1])
    migration = np.add.reduceat(accepted, start, axis=1)
    production = np.add.reduceat(spectrum, start, axis=1)
    args.outdir.mkdir(parents=True, exist_ok=True)
    np.savez_compressed(args.outdir / "signal_migration.npz", reco_edges=reco, gen_edges=truth,
                        fine_gen_edges=fine_truth, generated_pb=production, selected_pb=migration,
                        fine_generated_pb=spectrum, fine_selected_pb=accepted)
    for s in range(3):
        generated = spectrum[s, :3]
        selected = accepted[s, :3].sum(axis=1)
        print(f"Υ({s+1}S), 0–8 / 8–13 / 13–20 GeV, generated fractions {generated/generated.sum()}, "
              f"selected fractions {selected/selected.sum()}, selected/generated {selected/generated}", flush=True)


if __name__ == "__main__":
    main()
