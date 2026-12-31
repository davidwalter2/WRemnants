"""Compare two WRemnants histmaker outputs, including all stored flow bins.

Run with setup.sh sourced. Input files, process keys, event counts, histogram
axes and storage must agree. Allow rounding from parallel accumulation in the
weight sums and every stored histogram field, including the variances.
"""

import argparse

import h5py
import numpy as np

from wums.ioutils import pickle_load_h5py


def _compare_histogram(name, reference, candidate, rtol, atol):
    if (
        reference.axes != candidate.axes
        or reference.storage_type != candidate.storage_type
    ):
        raise ValueError(f"Axis or storage mismatch in {name}")
    a, b = (np.asarray(h.view(flow=True)) for h in (reference, candidate))
    if a.shape != b.shape or a.dtype != b.dtype:
        raise ValueError(f"Histogram shape or dtype mismatch in {name}")

    failures = 0
    worst = 0.0
    for field in a.dtype.names or (None,):
        values = [v[field] if field else v for v in (a, b)]
        count = 0
        # Iterate in matching logical order even when the strides differ.
        # Bound temporary memory for large recoil and efficiency tensors.
        for u, v in np.nditer(
            values,
            flags=["external_loop", "buffered", "zerosize_ok"],
            op_flags=[["readonly"], ["readonly"]],
            op_dtypes=[np.float64, np.float64],
            casting="same_kind",
            buffersize=262144,
        ):
            if not np.isfinite(u).all() or not np.isfinite(v).all():
                raise ValueError(f"Nonfinite {field or 'value'} in {name}")
            diff = np.abs(v - u)
            count += np.count_nonzero(diff > atol + rtol * np.abs(u))
            worst = max(worst, np.max(diff / np.maximum(np.abs(u), 1e-12)))
        if count:
            print(name, field or "value", count, "mismatches")
            failures += count
    return failures, worst


def compare(reference, candidate, rtol=1e-9, atol=1e-9):
    if not np.isfinite([rtol, atol]).all() or min(rtol, atol) < 0:
        raise ValueError("Tolerances must be finite and nonnegative")
    checked = 0
    failures = 0
    worst = 0.0
    with h5py.File(reference) as a, h5py.File(candidate) as b:
        processes = set(a) - {"meta_info"}
        if not processes or processes != set(b) - {"meta_info"}:
            raise ValueError("Missing or inconsistent process keys")
        # The in-situ histmaker splits nonprompt top templates out of the
        # source dataset. They share its inputs and sum of weights, with no
        # independent event count. Check sources before these derived outputs.
        sources = {}
        for process in sorted(
            processes, key=lambda p: (p.startswith("NonpromptTop"), p)
        ):
            x, y = [pickle_load_h5py(f[process]) for f in (a, b)]
            files = sorted(x["dataset"]["filepaths"])
            if files != sorted(y["dataset"]["filepaths"]):
                raise ValueError(f"Input files differ for {process}")
            weights = [p["weight_sum"] for p in (x, y)]
            if not np.isfinite(weights).all() or not np.isclose(
                weights[1], weights[0], rtol=rtol, atol=atol
            ):
                raise ValueError(
                    f"Invalid or unequal weight sums for {process}: {weights}"
                )
            if "event_count" not in x and "event_count" not in y:
                parent = (
                    "Top"
                    if process == "NonpromptTop"
                    else process.removeprefix("NonpromptTop_")
                )
                if parent == process or sources.get(parent) != (files, weights):
                    raise ValueError(
                        f"Missing event count or inconsistent source for {process}"
                    )
                print(process, "shares events with", parent)
            else:
                events = x.get("event_count")
                if (
                    events is None
                    or not np.isfinite(events)
                    or events <= 0
                    or events != y.get("event_count")
                ):
                    raise ValueError(f"Invalid or unequal event counts for {process}")
                sources[process] = files, weights
                print(process, events, "events, weight sums", *weights)
            if "lumi" in x or "lumi" in y:
                lumi = [p.get("lumi", np.nan) for p in (x, y)]
                if not np.isfinite(lumi).all() or not np.isclose(
                    lumi[1], lumi[0], rtol=rtol, atol=0.0
                ):
                    raise ValueError(f"Invalid or unequal luminosity for {process}")
                print(process, "luminosity", *lumi)
            x, y = x["output"], y["output"]
            if not x or x.keys() != y.keys():
                raise ValueError(
                    f"Missing or inconsistent histogram keys for {process}"
                )
            # Pop the proxies so only one pair of histograms is resident at once.
            for key in sorted(x):
                count, relative = _compare_histogram(
                    f"{process}/{key}", x.pop(key).get(), y.pop(key).get(), rtol, atol
                )
                failures += count
                worst = max(worst, relative)
                checked += 1
    print(
        checked, "histograms,", failures, "mismatches, max relative difference", worst
    )
    return failures


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("reference")
    parser.add_argument("candidate")
    parser.add_argument("--rtol", type=float, default=1e-9)
    parser.add_argument("--atol", type=float, default=1e-9)
    args = parser.parse_args()
    raise SystemExit(int(compare(**vars(args)) != 0))
