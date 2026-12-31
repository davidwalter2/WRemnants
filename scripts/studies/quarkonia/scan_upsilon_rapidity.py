"""Find the detector |Y| median of the nominal Υ + DY prediction for the 48 GeV pT grid."""

import argparse
from pathlib import Path

import numpy as np

from build_upsilon_barrel import sample_chunks
from build_upsilon_quantiles import MC
from wremnants.upsilon_samples import LUMINOSITY_FB


def median(y, weights):
    cdf = np.r_[0., np.cumsum(weights)]
    i = np.flatnonzero(cdf >= cdf[-1] / 2)[0]
    return y[i-1] + np.diff(y)[i-1] * (cdf[-1]/2 - cdf[i-1]) / (cdf[i] - cdf[i-1])


def main():
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("inputs", type=Path)
    p.add_argument("study", type=Path)
    args = p.parse_args()
    pt = np.array([13,20,21,22,23,24,25,26,27,28,30,32,35,38,42,48,np.inf])
    y = np.linspace(0, 1.4, 14001)
    counts = np.zeros((len(pt)-1, len(y)-1))
    for sample in MC:
        for a, w in sample_chunks(args.inputs, sample, []):
            ip = np.searchsorted(pt, a["pt"], side="right") - 1
            iy = np.searchsorted(y, np.abs(a["y"]), side="right") - 1
            index = np.ravel_multi_index((ip, iy), counts.shape)
            counts.flat[:] += np.bincount(index, weights=w, minlength=counts.size)
    counts *= LUMINOSITY_FB * 1000
    args.study.mkdir(parents=True, exist_ok=True)
    np.savez_compressed(args.study / "rapidity_scan.npz", pt=pt, absy=y, expected=counts)
    for label, group in (("all", counts), ("pt20", counts[1:])):
        w = group.sum(axis=0)
        split = median(y, w)
        print(label, "median", split, "expected", w.sum(), flush=True)
        for edge in np.arange(np.floor(100 * split)/100-.02, np.ceil(100 * split)/100+.025, .01):
            boundary = int(round(edge * 10000))
            print(f"  edge {y[boundary]:.2f}   inner {w[:boundary].sum()/w.sum():.4%}")


if __name__ == "__main__":
    main()
