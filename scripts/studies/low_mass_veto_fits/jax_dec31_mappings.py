"""Compare the 11 Dec 29 W+Z Asimov mappings using the TensorFlow rabbit reader.

Run python jax_dec31_mappings.py TF_FITRESULTS.hdf5 JAX_FITRESULTS.hdf5.
Only the no-flow test cards have equivalent sliced and projected W spectra.
"""

import argparse
import json

import numpy as np
from rabbit import io_tools


W = "ptGen:slice(0,14),ptGen:sum,absEtaGen:sum"
Z = "ptVGen:sum,absYVGen:sum"
W_PT = "Select ptGen:slice(0,14),absEtaGen:sum"
PROJECTION = "Project chW_masked ptGen qGen"
NAMES = {
    f"Select {W},qGen:sum": "W",
    f"Select {W}": "W_charge",
    W_PT: "W_pt_charge",
    "Select ptGen:slice(0,14),ptGen:sum": "W_eta_charge",
    "Project chZ_masked": "Z",
    "Project chZ_masked ptVGen": "Z_pt",
    "Project chZ_masked absYVGen": "Z_y",
    f"Ratio chW_masked chZ_masked {W},qGen:sum {Z}": "W/Z",
    f"Ratio chW_masked chZ_masked {W},qGen:0 {Z}": "W-/Z",
    f"Ratio chW_masked chZ_masked {W},qGen:1 {Z}": "W+/Z",
    f"Ratio chW_masked chW_masked {W},qGen:1 {W},qGen:0": "W+/W-",
}


def read(filename, notes):
    maps = io_tools.get_fitresult(filename, "asimov").get("mappings", {}).copy()
    if PROJECTION in maps and W_PT not in maps:
        maps[W_PT] = maps.pop(PROJECTION)
        notes.append(f"{filename}: compared {PROJECTION} as {W_PT}")
    return maps


def align(ref, other, where, issues, notes):
    """Check physical axes and align named impact columns even if reordered."""
    if ref.axes.name != other.axes.name:
        raise ValueError(f"axis names {ref.axes.name} vs {other.axes.name}")
    a, b = ref.values(), other.values()
    labels = None
    for x, y in zip(ref.axes, other.axes):
        if x.traits != y.traits or type(x) is not type(y):
            notes.append(f"{where} {x.name}: axis type or flow traits differ")
        if x.name != "impacts":
            if x.size != y.size or list(x) != list(y):
                raise ValueError(f"different bins for {x.name}")
            continue
        labels, candidate = list(x), list(y)
        if labels != candidate:
            lookup = {s: i for i, s in enumerate(candidate)}
            missing = set(labels) - set(candidate)
            extra = set(candidate) - set(labels)
            if missing or extra:
                issues.append(f"{where}: {len(missing)} missing labels {sorted(missing)[:3]}, "
                              f"{len(extra)} extra {sorted(extra)[:3]}")
            else:
                notes.append(f"{where}: reordered impact labels")
            indices = [i for i, s in enumerate(labels) if s in lookup]
            if not indices:
                raise ValueError("no matching impact labels")
            labels = [labels[i] for i in indices]
            a = a[..., indices]
            b = b[..., [lookup[s] for s in labels]]
    return a, b, labels


def measure(totals, kind, name, a, b, scale, labels=None):
    """Normalize impacts by the TF uncertainty in that bin, including near-zero impacts."""
    s = totals.setdefault(kind, dict(entries=0, nonfinite=0, zero_scale=0))
    s["entries"] += a.size
    valid = np.isfinite(a) & np.isfinite(b)
    s["nonfinite"] += int((~valid).sum())
    delta = np.abs(b - a)
    scale = np.broadcast_to(np.abs(scale), a.shape)
    s["zero_scale"] += int((scale == 0).sum())
    scaled = np.full_like(delta, np.nan)
    np.divide(delta, scale, where=(scale > 0) & np.isfinite(scale), out=scaled)
    metric = "max_rel" if labels is None else "max_abs_over_tf_error"
    for key, data in (("max_abs", delta), (metric, scaled)):
        if not np.isfinite(data).any():
            continue
        i = np.unravel_index(np.argmax(np.where(np.isfinite(data), data, -1)), a.shape)
        if float(data[i]) > s.get(key, -1):
            s[key] = float(data[i])
            point = dict(mapping=name, bin=list(map(int, i)), tf=float(a[i]), jax=float(b[i]))
            if labels is not None:
                point.update(label=labels[i[-1]], bin=point["bin"][:-1])
            s[key + "_at"] = point


def compare(tf_file, jax_file):
    issues, notes, axes, examples = [], [], {}, {}
    totals = {"prefit": {}, "postfit": {}}
    ref, new = read(tf_file, notes), read(jax_file, notes)
    for title, maps in (("TF", ref), ("JAX", new)):
        if maps.keys() != NAMES.keys():
            issues.append(f"{title}: missing {sorted(NAMES.keys() - maps.keys())}, "
                          f"extra {sorted(maps.keys() - NAMES.keys())}")
    for key, name in NAMES.items():
        if key not in ref or key not in new:
            continue
        left, right = ref[key]["channels"], new[key]["channels"]
        if left.keys() != right.keys() or len(left) != 1:
            issues.append(f"{name}: channel keys {list(left)} vs {list(right)}")
            continue
        ch = next(iter(left))
        for stage, stats in totals.items():
            base = f"hist_{stage}_inclusive"
            location = f"{name} {stage}"
            try:
                x, y = left[ch][base].get(), right[ch][base].get()
                a, b, _ = align(x, y, location, issues, notes)
                axes[name] = dict(zip(x.axes.name, x.values().shape))
                measure(stats, "values", name, a, b, a)
                # Double storage can report Poisson variances even if no
                # propagated uncertainties were saved by the fitter.
                if any("variance" not in (h.view().dtype.names or ()) for h in (x, y)):
                    raise ValueError("missing propagated variances")
                with np.errstate(invalid="ignore"):
                    ex, ey = np.sqrt(x.variances()), np.sqrt(y.variances())
                measure(stats, "errors", name, ex, ey, ex)
                if a.size == 1 and stage == "postfit":
                    examples[name] = [float(v.item()) if np.isfinite(v.item()) else None
                                      for v in (a, ex, b, ey)]
            except (KeyError, ValueError) as err:
                issues.append(f"{location}: {err}")
                continue
            for kind, suffix in (("individual", ""), ("grouped", "_grouped")):
                hist = base + "_global_impacts" + suffix
                try:
                    x, y = left[ch][hist].get(), right[ch][hist].get()
                    a, b, labels = align(x, y, f"{location} {kind}", issues, notes)
                    if labels is None or a.shape[:-1] != ex.shape:
                        raise ValueError("expected an impact axis after the physical axes")
                    measure(stats, kind, name, a, b, ex[..., None], labels)
                except (KeyError, ValueError) as err:
                    issues.append(f"{location} {kind}: {err}")
    for stage, stats in totals.items():
        for kind, summary in stats.items():
            if summary["nonfinite"]:
                issues.append(f"{stage} {kind}: {summary['nonfinite']} nonfinite pairs")
    return dict(tf=tf_file, jax=jax_file, issues=issues, notes=notes, axes=axes,
                metrics=totals, postfit_columns=["tf", "tf_error", "jax", "jax_error"],
                postfit=examples)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("tf")
    parser.add_argument("jax")
    args = parser.parse_args()
    print(json.dumps(compare(args.tf, args.jax), allow_nan=False, separators=(",", ":")))
