#!/usr/bin/env python3
"""Merge two disjoint mw_with_mu_eta_pt histmaker HDF5 splits into one file.

The primary split must contain Data (so its MC datasets are already scaled to
the Data luminosity). The secondary split (MC-only, scaled to 1/fb by
histmaker_tools.scale_to_data) has every dataset's histograms, weight_sum, and
cutflow multiplied by the primary split's Data luminosity so the merged HDF5 is
identical to a single all-process histmaker run.
"""

import argparse

import h5py

from wums import ioutils


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("primary", help="Primary HDF5 file containing Data + core MC")
    parser.add_argument(
        "secondary", help="Secondary MC-only HDF5 file (scaled to 1/fb)"
    )
    parser.add_argument("-o", "--output", required=True, help="Output merged HDF5 file")
    args = parser.parse_args()

    with h5py.File(args.primary, "r") as f1, h5py.File(
        args.secondary, "r"
    ) as f2, h5py.File(args.output, "w") as fout:
        primary_keys = set(f1.keys())
        lumis = []
        for k in f1.keys():
            f1.copy(k, fout)
            if k != "meta_info":
                val = ioutils.pickle_load_h5py(f1[k])
                if isinstance(val, dict) and val.get("dataset", {}).get(
                    "is_data", False
                ):
                    lumis.append(val["lumi"])
        if not lumis:
            raise RuntimeError(f"No data dataset found in primary file {args.primary}")
        lumi = sum(lumis)
        print(
            f"Primary file Data luminosity: {lumi:.9f} /fb ({len(primary_keys) - (1 if 'meta_info' in primary_keys else 0)} datasets)"
        )

        n_added = 0
        for k in f2.keys():
            if k == "meta_info":
                continue
            if k in primary_keys:
                raise RuntimeError(f"Duplicate dataset key '{k}' found in both files")
            res = ioutils.pickle_load_h5py(f2[k])
            if res.get("dataset", {}).get("is_data", False):
                raise RuntimeError(f"Unexpected data dataset '{k}' in secondary file")
            res["weight_sum"] = res["weight_sum"] * lumi
            for hk, hproxy in list(res["output"].items()):
                h = hproxy.get()
                h *= lumi
                res["output"][hk] = ioutils.H5PickleProxy(h)
            if "cutflow" in res:
                for sel in res["cutflow"]:
                    res["cutflow"][sel] = res["cutflow"][sel] * lumi
            ioutils.pickle_dump_h5py(k, res, fout)
            n_added += 1

    print(
        f"Merged {n_added} secondary MC datasets (scaled by {lumi:.9f} /fb) -> {args.output}"
    )


if __name__ == "__main__":
    main()
