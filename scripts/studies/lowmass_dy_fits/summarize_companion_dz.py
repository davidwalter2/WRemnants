#!/usr/bin/env python3
"""Check the frozen mw inputs and original veto, then tabulate the dz scan."""
import argparse
import csv
import json
import math
from pathlib import Path

import h5py
import numpy as np
from wums import ioutils

from run_companion_dz import DZ_CUTS, PRIOR
from run_companion_scan import DR_CUTS, MASS_CUTS, REGIONS
from summarize_companion_scan import GROUPS


def read_scan(directory):
    manifest = json.loads(PRIOR.read_text())
    samples = {}
    coverage = {}
    for path in sorted(directory.glob("*_companion_*.hdf5")):
        with h5py.File(path) as source:
            for dataset, info in manifest["samples"].items():
                if dataset not in source:
                    continue
                if dataset in coverage:
                    raise ValueError(f"Duplicate dataset {dataset}")
                result = ioutils.pickle_load_h5py(source[dataset])
                if result["dataset"]["filepaths"] != info["filepaths"]:
                    raise ValueError(f"File list changed for {dataset}")
                for key in ("event_count", "weight_sum"):
                    np.testing.assert_equal(result[key], info[key])
                out = result["output"]
                h = out["companion_dz"].get()
                raw = out["companion_dz_raw"].get().values()
                data = np.stack([raw, h.values(), h.variances()])
                np.testing.assert_equal(raw, np.round(raw))
                np.testing.assert_equal(data.shape, (3, 6, len(DZ_CUTS)+1))
                with h5py.File(info["input_histmaker"]) as old:
                    orig = ioutils.pickle_load_h5py(old[dataset])
                    oh = orig["output"][f"companion_{DR_CUTS.index(1.)}"].get()
                    oraw = orig["output"][f"companion_{DR_CUTS.index(1.)}_raw"].get().values()
                    ref = np.stack([oraw, oh.values(), oh.variances()])
                # Denominator and all no-dz veto numerators agree region by region.
                # These quantities are unscaled nominal sums.
                deltas = {}
                for label, reference, observed in (
                    ("selected", ref.sum(axis=-1), data.sum(axis=-1)),
                    ("baseline", ref[..., :MASS_CUTS.index(12.)+1].sum(axis=-1), data[..., :-1].sum(axis=-1)),
                ):
                    np.testing.assert_array_equal(reference[0], observed[0])
                    np.testing.assert_allclose(reference[1:], observed[1:], rtol=1e-6, atol=1e-5)
                    deltas[label+"_max_abs_unscaled_delta"] = np.max(abs(observed-reference),axis=1).tolist()
                scale = (manifest["luminosity_fb"] * 1000 * result["dataset"]["xsec"] *
                         result.get("gen_filter_eff",1.) / result["weight_sum"])
                samples[dataset.removesuffix("_2016PostVFP")] = data * np.array([1.,scale,scale**2])[:,None,None]
                coverage[dataset] = dict(inputs=len(info["filepaths"]), event_count=result["event_count"],
                                         weight_sum=result["weight_sum"], scale=scale, file=path.name, **deltas)
    if set(coverage) != set(manifest["samples"]):
        raise RuntimeError(f"Missing outputs for {set(manifest['samples'])-set(coverage)}")
    for name, members in GROUPS.items():
        samples[name] = sum(samples[m] for m in members)
    return samples, dict(input_manifest=str(PRIOR), luminosity_fb=manifest["luminosity_fb"], samples=coverage)


def subset_fraction(subset, denominator):
    if denominator[1] == 0:
        return math.nan, math.nan
    f = subset[1] / denominator[1]
    var = (1.-f)**2 * subset[2] + f**2 * max(0., denominator[2]-subset[2])
    return f, math.sqrt(var)/abs(denominator[1])


def rows(samples):
    for process, values in samples.items():
        by_region = list(zip(REGIONS, np.moveaxis(values, 1, 0)))
        by_region.append(("inclusive", values.sum(axis=1)))
        for region, bins in by_region:
            total = bins.sum(axis=-1)
            baseline = bins[:, :-1].sum(axis=-1)
            for j, cut in enumerate(DZ_CUTS):
                rejected = bins[:, :j+1].sum(axis=-1)
                restored = bins[:, j+1:-1].sum(axis=-1)
                frac, frac_err = subset_fraction(rejected, total)
                retention, retention_err = subset_fraction(rejected, baseline)
                restored_frac, restored_frac_err = subset_fraction(restored, total)
                yield dict(region=region, process=process, dz_max_cm=cut,
                           raw_selected=int(total[0]), raw_baseline=int(baseline[0]),
                           raw_rejected=int(rejected[0]), raw_restored=int(restored[0]),
                           selected_yield=total[1], selected_sumw2=total[2],
                           baseline_yield=baseline[1], baseline_sumw2=baseline[2],
                           rejected_yield=rejected[1], rejected_sumw2=rejected[2],
                           rejected_yield_error=math.sqrt(rejected[2]),
                           restored_yield=restored[1], restored_sumw2=restored[2],
                           restored_yield_error=math.sqrt(restored[2]),
                           rejected_fraction=frac, rejected_fraction_error=frac_err,
                           restored_fraction=restored_frac, restored_fraction_error=restored_frac_err,
                           veto_retention=retention, veto_retention_error=retention_err)


def tradeoffs(summary):
    indexed = {(r["region"], r["process"], r["dz_max_cm"]): r for r in summary}
    for region in (*REGIONS, "inclusive"):
        for cut in DZ_CUTS[:-1]:
            signal = indexed[region, "W+Z", cut]
            for component in ("Zmumu0p2to2","Zmumu2to10","Charmonium","Bottomonium","DY<10 + quarkonia"):
                background = indexed[region, component, cut]
                diff = background["veto_retention"] - signal["veto_retention"]
                err = math.hypot(background["veto_retention_error"], signal["veto_retention_error"])
                z = diff/err if err > 0. else math.nan
                yield dict(region=region, dz_max_cm=cut, background=component,
                           background_veto_retention=background["veto_retention"],
                           WZ_veto_retention=signal["veto_retention"], difference=diff,
                           difference_error=err, z_equal_retention=z,
                           p_one_sided_equal_retention=math.erfc(z/math.sqrt(2.))/2.,
                           WZ_restored_fraction=signal["restored_fraction"],
                           WZ_restored_fraction_error=signal["restored_fraction_error"])


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("directory", type=Path)
    parser.add_argument("--outdir", type=Path, required=True)
    args = parser.parse_args()
    samples, audit = read_scan(args.directory)
    summary = list(rows(samples))
    args.outdir.mkdir(exist_ok=True, parents=True)
    for name, entries in (("mw_dz_scan",summary), ("mw_dz_tradeoffs",list(tradeoffs(summary)))):
        with (args.outdir/f"{name}.csv").open("w") as dest:
            w = csv.DictWriter(dest, fieldnames=entries[0].keys())
            w.writeheader()
            w.writerows(entries)
    (args.outdir/"mw_dz_coverage.json").write_text(json.dumps(audit, indent=2)+"\n")


if __name__ == "__main__":
    main()
