"""Compare event counts and dense histogram fields in two histmaker files.

Run inside the analysis environment with setup.sh sourced. Metadata such as
elapsed time and Git provenance may differ between the two runs.
"""

import argparse

import h5py
import numpy as np

from wums.ioutils import pickle_load_h5py


def compare(reference, candidate, rtol=1e-9, atol=1e-9):
    checked = 0
    failures = 0
    worst = 0.0
    with h5py.File(reference) as a, h5py.File(candidate) as b:
        processes = set(a) - {"meta_info"}
        if not processes or processes != set(b) - {"meta_info"}:
            raise ValueError("Missing or inconsistent process keys")
        for process in sorted(processes):
            x, y = [pickle_load_h5py(f[process]) for f in (a, b)]
            if x["event_count"] != y["event_count"]:
                raise ValueError(f"Event counts differ for {process}")
            print(process, x["event_count"], "events")
            x, y = x["output"], y["output"]
            if not x or set(x) != set(y):
                raise ValueError(
                    f"Missing or inconsistent histogram keys for {process}"
                )
            for key in list(x):
                left, right = x.pop(key).get(), y.pop(key).get()
                if left.axes != right.axes or left.storage_type != right.storage_type:
                    raise ValueError(f"Axis or storage mismatch in {process}/{key}")
                checked += 1
                arrays = [h.view(flow=True) for h in (left, right)]
                for field in arrays[0].dtype.names or (None,):
                    values = [np.asarray(t[field] if field else t) for t in arrays]
                    count = 0
                    # Iterate in matching logical order even if the strides differ.
                    for u, v in np.nditer(
                        values,
                        flags=["external_loop", "buffered", "zerosize_ok"],
                        op_flags=[["readonly"], ["readonly"]],
                        op_dtypes=[np.float64, np.float64],
                        casting="same_kind",
                        buffersize=262144,
                    ):
                        if not np.isfinite(u).all() or not np.isfinite(v).all():
                            raise ValueError(f"Nonfinite value in {process}/{key}")
                        diff = np.abs(v - u)
                        count += np.count_nonzero(diff > atol + rtol * np.abs(u))
                        worst = max(worst, np.max(diff / np.maximum(np.abs(u), 1e-12)))
                    if count:
                        print(process, key, field or "value", count, "mismatches")
                        failures += count
    print(
        checked, "histograms,", failures, "mismatches, max relative difference", worst
    )
    return failures


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("reference")
    parser.add_argument("candidate")
    args = parser.parse_args()
    raise SystemExit(int(compare(args.reference, args.candidate) != 0))
