"""Compare low-mass DY statistical power using only the nominal histograms.

The forecast assumes the unfinished events are statistically representative.
Region totals describe integrated yields; bin comparisons retain eta/pt/charge.
"""

import argparse
import csv
import json
from pathlib import Path

import h5py
import numpy as np

from wums import ioutils


SAMPLES = ("Zmumu2to10_2016PostVFP", "Zmumu10to50_2016PostVFP")


def quantile(values, weights, q):
    order = np.argsort(values)
    values, weights = values[order], weights[order]
    return float(np.interp(q, (np.cumsum(weights) - 0.5 * weights) / weights.sum(), values))


def metrics(yield_, variance, lumi):
    neff = yield_**2 / variance
    return {
        "yield": float(yield_),
        "variance": float(variance),
        "effective_events": float(neff),
        "relative_mc_error_percent": float(100 * np.sqrt(variance) / abs(yield_)),
        "effective_lumi_over_data": float(neff / yield_),
        "effective_lumi_fb": float(lumi * neff / yield_),
    }


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("infile", type=Path)
    parser.add_argument("--completed-fraction", type=float, default=0.8)
    parser.add_argument("--output-prefix", type=Path, required=True)
    args = parser.parse_args()
    if not 0 < args.completed_fraction <= 1:
        parser.error("--completed-fraction must be in (0, 1]")
    arrays, sample_info = {}, {}
    with h5py.File(args.infile, "r") as f:
        data = ioutils.pickle_load_h5py(f["SingleMuon_2016PostVFP"])
        lumi = float(data["lumi"])
        for name in SAMPLES:
            result = ioutils.pickle_load_h5py(f[name])
            hist = result["output"]["nominal"].get().project("eta", "pt", "charge", "mt", "relIso")
            dataset = result["dataset"]
            scale = dataset["xsec"] / result["weight_sum"] * lumi * 1000
            arrays[name] = (hist.values() * scale, hist.variances() * scale**2)
            sample_info[name] = {
                "events": int(result["event_count"]),
                "files": len(dataset["filepaths"]),
                "xsec_pb": dataset["xsec"],
                "saved_weight_sum": result["weight_sum"],
                "normalization_to_data": scale,
                "axes": {axis.name: axis.size for axis in hist.axes},
            }
    rows, bin_rows = [], []
    labels = [("all_regions", None, None)] + [
        (f"{mtlabel}_{isolabel}", mt, iso)
        for mt, mtlabel in enumerate(("mt0to20", "mt20to40", "mt40plus"))
        for iso, isolabel in enumerate(("iso", "noniso"))
    ]
    for region, mt, iso in labels:
        bins, regional = {}, {}
        for name in SAMPLES:
            y, v = arrays[name]
            if mt is not None:
                y, v = y[..., mt, iso], v[..., mt, iso]
            bins[name] = (y.ravel(), v.ravel())
            regional[name] = metrics(y.sum(), v.sum(), lumi)
            rows.append({"region": region, "sample": name, "scenario": "current", **regional[name]})
        low, high = (regional[name] for name in SAMPLES)
        forecast = metrics(low["yield"], low["variance"] * args.completed_fraction, lumi)
        rows.append({"region": region, "sample": SAMPLES[0], "scenario": "planned_full", **forecast})
        yl, vl = bins[SAMPLES[0]]
        yh, vh = bins[SAMPLES[1]]
        keep = (yl > 0) & (yh > 0) & (vl > 0) & (vh > 0)
        nl, nh = yl[keep] ** 2 / vl[keep], yh[keep] ** 2 / vh[keep]
        weights = yh[keep]
        ratio_neff = nl / nh
        ratio_leff = (yl[keep] / vl[keep]) / (yh[keep] / vh[keep])
        bin_rows.append({
            "region": region,
            "total_bins": int(yl.size),
            "common_positive_bins": int(keep.sum()),
            "lowmass_yield_fraction_in_common_bins": float(yl[keep].sum() / yl.sum()),
            "highermass_yield_fraction_in_common_bins": float(yh[keep].sum() / yh.sum()),
            "current_integrated_neff_ratio": low["effective_events"] / high["effective_events"],
            "planned_integrated_neff_ratio": forecast["effective_events"] / high["effective_events"],
            "current_integrated_leff_ratio": low["effective_lumi_fb"] / high["effective_lumi_fb"],
            "planned_integrated_leff_ratio": forecast["effective_lumi_fb"] / high["effective_lumi_fb"],
            "current_integrated_relative_error_ratio": low["relative_mc_error_percent"] / high["relative_mc_error_percent"],
            "planned_integrated_relative_error_ratio": forecast["relative_mc_error_percent"] / high["relative_mc_error_percent"],
            "lowmass_events_for_equal_integrated_neff": sample_info[SAMPLES[0]]["events"] * high["effective_events"] / low["effective_events"],
            "lowmass_events_for_equal_integrated_leff": sample_info[SAMPLES[0]]["events"] * high["effective_lumi_fb"] / low["effective_lumi_fb"],
            "bin_neff_ratio_yield_weighted_q10": quantile(ratio_neff, weights, 0.1),
            "bin_neff_ratio_yield_weighted_median": quantile(ratio_neff, weights, 0.5),
            "bin_neff_ratio_yield_weighted_q90": quantile(ratio_neff, weights, 0.9),
            "bin_planned_neff_ratio_yield_weighted_median": quantile(ratio_neff, weights, 0.5) / args.completed_fraction,
            "bin_leff_ratio_yield_weighted_median": quantile(ratio_leff, weights, 0.5),
            "bin_planned_leff_ratio_yield_weighted_median": quantile(ratio_leff, weights, 0.5) / args.completed_fraction,
            "highermass_yield_fraction_where_planned_lowmass_neff_ge_highmass": float(weights[ratio_neff >= args.completed_fraction].sum() / weights.sum()),
            "lowmass_bin_relative_error_percent_own_yield_weighted_median": quantile(100 / np.sqrt(nl), yl[keep], 0.5),
            "highermass_bin_relative_error_percent_own_yield_weighted_median": quantile(100 / np.sqrt(nh), yh[keep], 0.5),
        })
    out = {
        "input": str(args.infile),
        "data_lumi_fb": lumi,
        "completed_fraction": args.completed_fraction,
        "planned_lowmass_events": sample_info[SAMPLES[0]]["events"] / args.completed_fraction,
        "forecast_assumption": "Remaining events have the same selection efficiencies and weight distributions as current events.",
        "bin_quantile_weights": "DY10to50 expected bin yields on common bins with positive yields and variances, unless explicitly own-yield weighted.",
        "sample_info": sample_info,
        "region_metrics": rows,
        "region_comparisons": bin_rows,
    }
    args.output_prefix.parent.mkdir(parents=True, exist_ok=True)
    args.output_prefix.with_suffix(".json").write_text(json.dumps(out, indent=2) + "\n")
    for suffix, table in [(".csv", rows), ("_comparison.csv", bin_rows)]:
        path = Path(str(args.output_prefix) + suffix)
        with path.open("w") as f:
            writer = csv.DictWriter(f, fieldnames=list(table[0]))
            writer.writeheader()
            writer.writerows(table)
    print(json.dumps(out, indent=2))


if __name__ == "__main__":
    main()
