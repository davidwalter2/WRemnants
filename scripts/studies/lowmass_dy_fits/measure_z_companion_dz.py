"""Report nested fractions and check the no-dz partition against the original OS/SS veto."""
import argparse
import csv
import json
from pathlib import Path

import h5py
import numpy as np
from wums import ioutils


SAMPLES = {"SingleMuon_2016PostVFP": "data", "Zmumu_2016PostVFP": "dy"}
THRESHOLDS = [0.02, 0.05, 0.1, 0.2, 0.5, 1., float("inf")]


def subset_ratio(sub, total):
    w, v, _ = sub
    wt, vt, _ = total
    if wt <= 0.:
        return float("nan"), float("nan")
    f = w / wt
    variance = ((1.-f)**2*v + f**2*max(0.,vt-v))/wt**2
    return f, np.sqrt(variance)


def get_bins(output, key):
    h = output[key].get()
    raw = output[key + "_raw"].get()
    return np.stack([h.values(), h.variances(), raw.values()], axis=-1)


def summarize(source, frozen):
    rows = []
    with h5py.File(source, "r") as hdf:
        for sample, label in SAMPLES.items():
            record = ioutils.pickle_load_h5py(hdf[sample])
            if sorted(frozen[sample]) != sorted(record["dataset"]["filepaths"]):
                raise ValueError(f"File manifest mismatch for {sample}")
            print(sample, len(frozen[sample]), "files, input events", record.get("event_count"),
                  "lumi /fb", record.get("lumi"))
            for charge in ("plus","minus"):
                bins = get_bins(record["output"], f"zcomp_{charge}_dz")
                reference = get_bins(record["output"], f"zcomp_{charge}_ref")
                for fail_os in range(2):
                    for fail_ss in range(2):
                        # Bin 7 passes the old veto, bins 0..6 fail it.
                        sel = [slice(7,8),slice(0,7)]
                        counts = bins[:,sel[fail_os],sel[fail_ss]].sum(axis=(1,2))
                        np.testing.assert_allclose(counts, reference[:,fail_os,fail_ss], rtol=2e-10,
                                                   atol=1e-8, err_msg="Original-veto partition failed")
                if label == "data":
                    np.testing.assert_array_equal(bins[...,0], bins[...,2])
                for selected_iso, isolation in enumerate(("fail","pass")):
                    for dimension, pair_charge in enumerate(("OS","SS")):
                        excl = bins[selected_iso].sum(axis=1-dimension)
                        cumulative = excl.cumsum(axis=0)
                        selected, baseline = cumulative[7], cumulative[6]
                        for cut, rejected in zip(THRESHOLDS,cumulative):
                            rate, rate_err = subset_ratio(rejected, selected)
                            retain, retain_err = subset_ratio(rejected, baseline)
                            rows.append(dict(sample=label, charge=charge, isolation=isolation,
                                             pair_charge=pair_charge, max_abs_delta_dz_cm=cut,
                                             selected_raw=int(round(selected[2])),
                                             baseline_raw=int(round(baseline[2])),
                                             rejected_raw=int(round(rejected[2])), selected_sumw=selected[0],
                                             baseline_sumw=baseline[0], rejected_sumw=rejected[0],
                                             selected_sumw2=selected[1], baseline_sumw2=baseline[1],
                                             rejected_sumw2=rejected[1], rejected_fraction=rate,
                                             rejected_fraction_err=rate_err, retention=retain, retention_err=retain_err))
    return rows


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("histfile", type=Path)
    parser.add_argument("manifest", type=Path)
    parser.add_argument("output", type=Path)
    args = parser.parse_args()
    rows = summarize(args.histfile, json.loads(args.manifest.read_text()))
    with args.output.open("w", newline="") as f:
        w = csv.DictWriter(f, fieldnames=list(rows[0]))
        w.writeheader()
        w.writerows(rows)
    print("Independent reference yields, sumw2 and raw counts closed in all OS/SS and selection categories.")


if __name__ == "__main__":
    main()
