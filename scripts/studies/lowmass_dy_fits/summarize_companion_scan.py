#!/usr/bin/env python3
"""Summarize the nominal mw KF companion scan, with correlated subset errors."""
import argparse
import csv
from pathlib import Path

import h5py
import numpy as np
from wums import ioutils

from run_companion_scan import DR_CUTS, MASS_CUTS, REGIONS


DY = ["Zmumu0p2to2", "Zmumu2to10", "Zmumu10to50"]
CHARM = ["JPsiToMuMu", "Psi2SToMuMu"]
BOTTOM = [f"Upsilon{i}SToMuMu" for i in (1, 2, 3)]
W = ["Wplusmunu", "Wminusmunu", "Wplustaunu", "Wminustaunu"]
Z = ["Zmumu", "Ztautau"]
GROUPS = {"Charmonium": CHARM, "Bottomonium": BOTTOM, "Quarkonia": CHARM + BOTTOM,
          "DY<10": DY[:2], "DY<10 + quarkonia": DY[:2] + CHARM + BOTTOM,
          "DY<50 + quarkonia": DY + CHARM + BOTTOM,
          "W": W, "Z": Z, "W+Z": W + Z}


def load(inputs, lumi):
    samples = {}
    for path in inputs:
        with h5py.File(path) as source:
            for key in source:
                if not key.endswith("_2016PostVFP"):
                    continue
                name = key.removesuffix("_2016PostVFP")
                if name in samples:
                    raise ValueError(f"Duplicate dataset {name}")
                result = ioutils.pickle_load_h5py(source[key])
                out = result["output"]
                scale = lumi * 1000 * result["dataset"]["xsec"] * result.get("gen_filter_eff", 1.) / result["weight_sum"]
                bins = []
                nominal = out["nominal"].get()
                # Sum only within nominal template ranges, retaining the iso/mt order.
                v = nominal.values()
                keep = list(nominal.axes.name)
                v = np.moveaxis(v, [keep.index("relIso"), keep.index("mt")], [0, 1]).reshape(6, -1).sum(axis=1)
                for i in range(len(DR_CUTS)):
                    h = out[f"companion_{i}"].get()
                    raw = out[f"companion_{i}_raw"].get().values()
                    np.testing.assert_allclose(h.values().sum(axis=1), v, atol=1e-6, rtol=1e-7)
                    bins.append(np.stack([raw, h.values()*scale, h.variances()*scale**2]))
                # Axes: (cone, statistic, region, first passing mass threshold)
                bins = np.asarray(bins)
                np.testing.assert_allclose(bins.sum(axis=-1), np.broadcast_to(bins.sum(axis=-1)[:1], bins.shape[:-1]), atol=1e-6)
                raw_cumulative = bins[:,0].cumsum(axis=-1)
                assert (np.diff(raw_cumulative, axis=0) >= 0).all()
                samples[name] = bins
    for name, members in GROUPS.items():
        samples[name] = sum(samples[p] for p in members)
    return samples


def statistics(bins):
    totals = bins.sum(axis=-1)[..., None]
    raw, rejected, variance = np.moveaxis(bins[..., :-1].cumsum(axis=-1), 1, 0)
    count, total, vt = np.moveaxis(totals, 1, 0)
    with np.errstate(invalid="ignore", divide="ignore"):
        f = rejected / total
        err = np.sqrt((1-f)**2 * variance + f**2 * np.maximum(vt-variance, 0)) / abs(total)
    return dict(raw_selected=count, raw_rejected=raw, selected_yield=total,
                rejected_yield=rejected, rejected_yield_error=np.sqrt(variance),
                rejected_fraction=f, fraction_error=err)


def choose(stats, region="D"):
    # Preserve the mass-only low-mass rejection separately for both continua
    # and both resonance families. DY 10-50 is a diagnostic, not a target.
    r = REGIONS.index(region)
    ref = (DR_CUTS.index(float("inf")), MASS_CUTS.index(12.))
    ok = np.ones((len(DR_CUTS), len(MASS_CUTS)), dtype=bool)
    for name in [*DY[:2], "Charmonium", "Bottomonium"]:
        f = stats[name]["rejected_fraction"][:, r]
        ok &= f >= .95 * f[ref]
    cost = stats["W+Z"]["rejected_fraction"][:, r]
    # For equal observed loss choose the smallest mass and then smallest cone.
    eligible = [(cost[i, j], MASS_CUTS[j], DR_CUTS[i], i, j) for i,j in zip(*np.where(ok))]
    return min(eligible)[-2:]


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--lumi", type=float, required=True, help="Integrated luminosity in inverse fb")
    parser.add_argument("--outdir", required=True, type=Path)
    parser.add_argument("inputs", nargs="+", type=Path)
    args = parser.parse_args()
    stats = {k: statistics(v) for k,v in load(args.inputs, args.lumi).items()}
    chosen = choose(stats)
    args.outdir.mkdir(parents=True, exist_ok=True)
    with (args.outdir / "regional_optima.csv").open("w") as handle:
        writer = csv.writer(handle)
        writer.writerow(["region", "dr", "mass", "W+Z loss (%)", "DY<10 + quarkonia rejection (%)"])
        for k, region in enumerate(REGIONS):
            i, j = choose(stats, region)
            writer.writerow([region, DR_CUTS[i], MASS_CUTS[j],
                             100 * stats["W+Z"]["rejected_fraction"][i,k,j],
                             100 * stats["DY<10 + quarkonia"]["rejected_fraction"][i,k,j]])
    fields = list(next(iter(stats.values())))
    with (args.outdir / "scan.csv").open("w") as handle, (args.outdir / "working_point.csv").open("w") as selected:
        writer, subset = [csv.writer(f) for f in (handle, selected)]
        for out in writer, subset:
            out.writerow(["region","process","dr","mass","chosen",*fields])
        for name, result in stats.items():
            for i, dr in enumerate(DR_CUTS):
                for j, mass in enumerate(MASS_CUTS):
                    for k, region in enumerate(REGIONS):
                        values = [v[i,k,0 if v.shape[-1]==1 else j] for v in result.values()]
                        row = [region,name,dr,mass,int((i,j)==chosen),*values]
                        writer.writerow(row)
                        if (i,j)==chosen:
                            subset.writerow(row)
    print(f"Selected cone {DR_CUTS[chosen[0]]}, mass {MASS_CUTS[chosen[1]]} GeV")


if __name__ == "__main__":
    main()
