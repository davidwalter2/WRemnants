"""Compare two histmaker outputs dataset by dataset and histogram by histogram.

usage: python compare_outputs.py <baseline.hdf5> <new.hdf5>
"""

import sys

import h5py
import numpy as np

from wums import ioutils


def load(path):
    res = {}
    with h5py.File(path, "r") as f:
        for ds in f.keys():
            if ds == "meta_info":
                continue
            r = ioutils.pickle_load_h5py(f[ds])
            if not isinstance(r, dict) or "output" not in r:
                continue
            res[ds] = {
                "weight_sum": r.get("weight_sum"),
                "event_count": r.get("event_count"),
                "output": {k: v.get() for k, v in r["output"].items()},
            }
    return res


base = load(sys.argv[1])
new = load(sys.argv[2])

print("datasets only in baseline:", sorted(set(base) - set(new)))
print("datasets only in new:", sorted(set(new) - set(base)))

n_identical = 0
n_roundoff = 0
n_diff = 0
only_base = set()
only_new = set()
for ds in sorted(set(base) & set(new)):
    b, n = base[ds], new[ds]
    if b["weight_sum"] != n["weight_sum"] or b["event_count"] != n["event_count"]:
        print(
            f"{ds}: weight_sum {b['weight_sum']} -> {n['weight_sum']}, "
            f"event_count {b['event_count']} -> {n['event_count']}"
        )
    hb, hn = b["output"], n["output"]
    only_base |= {f"{ds}:{k}" for k in set(hb) - set(hn)}
    only_new |= {f"{ds}:{k}" for k in set(hn) - set(hb)}
    for name in sorted(set(hb) & set(hn)):
        x, y = hb[name], hn[name]
        if [a.name for a in x.axes] != [a.name for a in y.axes] or x.shape != y.shape:
            print(
                f"  DIFF {ds}:{name} axes {[a.name for a in x.axes]}{x.shape} -> "
                f"{[a.name for a in y.axes]}{y.shape}"
            )
            n_diff += 1
            continue
        vx, vy = x.values(flow=True), y.values(flow=True)
        same = np.array_equal(vx, vy, equal_nan=True)
        if same and x.storage_type == y.storage_type:
            varx, vary = x.variances(flow=True), y.variances(flow=True)
            if varx is not None and vary is not None:
                same = np.array_equal(varx, vary, equal_nan=True)
        if same:
            n_identical += 1
        else:
            n_diff += 1
            with np.errstate(divide="ignore", invalid="ignore"):
                rel = np.nanmax(np.abs(vy - vx) / np.maximum(np.abs(vx), 1e-30))
                scale = np.nanmax(np.abs(vx))
                relscale = np.nanmax(np.abs(vy - vx)) / scale if scale > 0 else np.inf
            if relscale < 1e-10:
                n_roundoff += 1
                continue
            idx = np.unravel_index(np.nanargmax(np.abs(vy - vx)), vx.shape)
            print(
                f"  DIFF {ds}:{name} sum {float(np.sum(vx)):.6g} -> {float(np.sum(vy)):.6g}"
                f" max rel {rel:.3g} max|diff|/max|val| {relscale:.3g} at {idx}"
                f" ({vx[idx]:.6g} -> {vy[idx]:.6g})"
            )

print(f"identical histograms: {n_identical}, differing: {n_diff} (of which round-off < 1e-10 of max bin: {n_roundoff})")
print(f"histograms only in baseline ({len(only_base)}):")
for k in sorted({k.split(':', 1)[1] for k in only_base}):
    print("  ", k)
print(f"histograms only in new ({len(only_new)}):")
for k in sorted({k.split(':', 1)[1] for k in only_new}):
    print("  ", k)
