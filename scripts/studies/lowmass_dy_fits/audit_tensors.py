"""Read only small tensor arrays and metadata to audit the four low-mass DY fits.

Run with the shared cms-plots environment and WRemnants/wums on PYTHONPATH.
No hlogk arrays are loaded. Output is JSON on stdout.
"""

import argparse
import json
from pathlib import Path

import h5py
import hdf5plugin  # noqa: F401
import numpy as np

from wums import ioutils


def read(f, key):
    d = f[key]
    if d.size > 2_000_000:
        raise ValueError(f"Refusing to read large array {key}: {d.size}")
    a = d[...]
    return a.reshape(d.attrs["original_shape"]) if "original_shape" in d.attrs else a


def strings(f, key):
    return [x.decode() if isinstance(x, bytes) else str(x) for x in read(f, key)]


def inspect(path):
    with h5py.File(path, "r") as f:
        procs, systs = strings(f, "hprocs"), strings(f, "hsysts")
        norm, var = read(f, "hnorm"), read(f, "hsumw2")
        meta = ioutils.pickle_load_h5py(f["meta"])
        info = meta.get("meta_info", {})
        args = info.get("args", {})
        if not isinstance(args, dict):
            args = vars(args)
        result = {
            "path": str(path),
            "processes": procs,
            "nuisance_count": len(systs),
            "bins": norm.shape[0],
            "finite_nominal": bool(np.isfinite(norm).all()),
            "finite_nonnegative_variance": bool(np.isfinite(var).all() and (var >= 0).all()),
            "process_yields": dict(zip(procs, norm.sum(axis=0).tolist())),
            "process_variances": dict(zip(procs, var.sum(axis=0).tolist())),
            "args": args,
            "command": info.get("command"),
            "fold_count": 0,
        }
        if "hnorm_folds" in f:
            nf, vf = read(f, "hnorm_folds"), read(f, "hsumw2_folds")
            variance_mismatch = np.abs(vf.sum(axis=0) - var) > 1e-9
            flat_folds = np.all(nf == norm[None, ...] / nf.shape[0], axis=0)
            unsplit_variance = np.all(vf == 0, axis=0)
            result.update(
                fold_count=nf.shape[0],
                fold_nominal_sum_max_abs_difference=float(np.abs(nf.sum(axis=0) - norm).max()),
                fold_variance_sum_max_abs_difference=float(np.abs(vf.sum(axis=0) - var).max()),
                finite_folds=bool(np.isfinite(nf).all() and np.isfinite(vf).all()),
                variance_mismatch_bins_by_process=dict(zip(procs, variance_mismatch.sum(axis=0).tolist())),
                variance_mismatches_only_flat_folds=bool(np.all(~variance_mismatch | (flat_folds & unsplit_variance))),
                fold_variance_note="The writer intentionally removes fold structure and split variance from bins with a negative fold, preserving the full-sample variance.",
            )
        return result, systs, {k: read(f, k) for k in ("hnorm", "hsumw2", "hdata_obs", "hconstraintweights")}


def differences(a, b):
    return {k: {"reference": a.get(k), "new": b.get(k)} for k in sorted(set(a) | set(b)) if a.get(k) != b.get(k)}


def main():
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--new-base", type=Path, required=True)
    p.add_argument("--reference-base", type=Path, required=True)
    p.add_argument("--keys", nargs="*", help="Only inspect these completed fit keys")
    a = p.parse_args()
    refs = {
        "sr_x1p26": "WMass_eta_pt_charge_recoilWide_x1p26",
        "sr_kfold": "WMass_eta_pt_charge_recoilWide",
        "abcd_x1p26": "WMass_eta_pt_charge_relIso_mt_recoilWide",
        "abcd_kfold": "WMass_eta_pt_charge_relIso_mt_recoilWide_mcStatFolds2",
    }
    results, loaded = {}, {}
    for key, refdir in refs.items():
        if a.keys and key not in a.keys:
            continue
        region, stat = key.split("_", 1)
        fitvar = "eta_pt_charge" + ("_relIso_mt" if region == "abcd" else "")
        path = a.new_base / f"WMass_{fitvar}_lowMassDY_{stat}" / "WMass.hdf5"
        if not path.exists():
            results[key] = {"missing": str(path)}
            continue
        new, ns, na = inspect(path)
        old, os, oa = inspect(a.reference_base / refdir / "WMass.hdf5")
        loaded[key] = (new, ns, na)
        new["reference_comparison"] = {
            "same_process_order": old["processes"] == new["processes"],
            "same_systematic_order": os == ns,
            "added_systematics": sorted(set(ns) - set(os)),
            "removed_systematics": sorted(set(os) - set(ns)),
            "same_data": bool(np.array_equal(na["hdata_obs"], oa["hdata_obs"])),
            "argument_differences": differences(old["args"], new["args"]),
            "process_yield_changes": {k: new["process_yields"][k] - old["process_yields"].get(k, 0) for k in new["processes"]},
        }
        results[key] = new
    for region in ("sr", "abcd"):
        ik, fk = f"{region}_x1p26", f"{region}_kfold"
        if ik not in loaded or fk not in loaded:
            continue
        ni, si, ai = loaded[ik]
        nf, sf, af = loaded[fk]
        mask = af["hsumw2"] > 0
        ratio = ai["hsumw2"][mask] / af["hsumw2"][mask]
        results[f"{region}_stat_comparison"] = {
            "same_processes": ni["processes"] == nf["processes"],
            "same_systematics": si == sf,
            "nominal_max_abs_difference": float(np.abs(ai["hnorm"] - af["hnorm"]).max()),
            "data_identical": bool(np.array_equal(ai["hdata_obs"], af["hdata_obs"])),
            "variance_ratio_min": float(ratio.min()),
            "variance_ratio_max": float(ratio.max()),
            "expected_variance_ratio": 1.26**2,
            "variance_ratio_matches": bool(np.allclose(ratio, 1.26**2, rtol=1e-12, atol=1e-12)),
        }
    print(json.dumps(results, indent=2, default=str))


if __name__ == "__main__":
    main()
