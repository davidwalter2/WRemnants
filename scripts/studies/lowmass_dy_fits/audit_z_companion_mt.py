"""Check frozen input coverage and preservation of isolated OS spectra."""
import argparse
import hashlib
import json
from collections import Counter, defaultdict
from pathlib import Path
import subprocess
import time

import h5py
import numpy as np
from wums import ioutils


def check_tightened_veto(current, original, raw):
    """Check the common denominator in each mT, isolation and Z-mass bin."""
    for a, b in ((current.values(), original.values()),
                 (current.variances(), original.variances())):
        totals, prior_totals = a.sum(axis=(2,3)), b.sum(axis=(2,3))
        if raw:
            np.testing.assert_array_equal(totals, prior_totals)
        else:
            np.testing.assert_allclose(totals, prior_totals, rtol=1e-9, atol=1e-6)
    # Raw counts and sums of squared weights are non-negative. Each sign,
    # both signs together, and either sign define nested failure sets.
    a, b = ((current.values(),original.values()) if raw else
            (current.variances(),original.variances()))
    def failure_sets(x):
        os_only, ss_only, both = x[:,:,1,0,:], x[:,:,0,1,:], x[:,:,1,1,:]
        return (os_only+both,ss_only+both,both,os_only+ss_only+both)
    for now, prev in zip(failure_sets(a),failure_sets(b)):
        excess = now - np.minimum(now, prev)
        if raw:
            np.testing.assert_array_equal(excess, np.zeros_like(excess))
        else:
            np.testing.assert_allclose(now, np.minimum(now,prev),rtol=1e-9,atol=1e-6)


def main():
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("outdir", type=Path)
    p.add_argument("prior", type=Path)
    p.add_argument("--save", type=Path)
    p.add_argument("--max-companion-dz", type=float,
                   help="Check a tightened veto against the uncapped joint histogram")
    args = p.parse_args()
    manifests = sorted((args.outdir / "manifests").glob("*.json"))
    seen = defaultdict(set)
    events, sums = Counter(), Counter()
    raw = defaultdict(lambda: np.zeros((2,2,2,2),dtype=np.int64))
    largest = 0.
    completed = []
    lumi = 0.
    for manifest in manifests:
        suffix = f"*_shard_{manifest.stem}.hdf5"
        outputs = list(args.outdir.glob(suffix))
        if not outputs or time.time() - outputs[0].stat().st_mtime < 2:
            continue
        assert len(outputs) == 1
        [prior] = args.prior.glob(suffix)
        requested = json.loads(manifest.read_text())
        with h5py.File(outputs[0]) as f, h5py.File(prior) as orig:
            assert set(f) == set(orig) == {*requested, "meta_info"}
            if args.max_companion_dz is not None:
                new_args = ioutils.pickle_load_h5py(f["meta_info"])["args"]
                prior_args = ioutils.pickle_load_h5py(orig["meta_info"])["args"]
                assert new_args["zCompanionMaxDz"] == args.max_companion_dz
                assert prior_args.get("zCompanionMaxDz") is None
            for proc, files in requested.items():
                data = ioutils.pickle_load_h5py(f[proc])
                old = ioutils.pickle_load_h5py(orig[proc])
                assert len(files) == len(set(files))
                assert set(files) == set(data["dataset"]["filepaths"]) == set(old["dataset"]["filepaths"])
                assert not seen[proc].intersection(files)
                seen[proc].update(files)
                assert old["event_count"] == data["event_count"] and old["weight_sum"] == data["weight_sum"]
                events[proc] += int(data["event_count"])
                sums[proc] += data["weight_sum"]
                lumi += data.get("lumi",0.)
                for ic, c in enumerate(("plus","minus")):
                    for state in ("", "_raw"):
                        j = data["output"][f"zcomp_{c}_joint{state}"].get()
                        z = data["output"][f"zcomp_{c}_zmass{state}"].get()
                        ref = old["output"][f"zcomp_{c}_zmass{state}"].get()
                        assert j.axes.name == ("mt", "passIso", "failOS", "failSS", "mass")
                        projected = j.values()[:,1,:,:,:].sum(axis=(0,2))
                        if args.max_companion_dz is not None:
                            old_joint = old["output"][f"zcomp_{c}_joint{state}"].get()
                            assert j.axes == old_joint.axes
                            check_tightened_veto(j, old_joint, bool(state))
                        # Sum over failure status for a tightened selection.
                        z_values, ref_values = z.values(), ref.values()
                        if args.max_companion_dz is not None:
                            z_values, ref_values = z_values.sum(axis=0), ref_values.sum(axis=0)
                        if state:
                            np.testing.assert_array_equal(projected,z.values())
                            np.testing.assert_array_equal(z_values,ref_values)
                            raw[proc][ic] += j.values().sum(axis=(0,4)).astype(np.int64)
                        else:
                            np.testing.assert_allclose(projected,z.values(),rtol=1e-9,atol=1e-6)
                            np.testing.assert_allclose(z_values,ref_values,rtol=1e-9,atol=1e-6)
                            largest = max(largest, np.max(abs(ref_values-z_values)))
        completed.append(manifest.stem)
    info = json.loads((args.outdir/"input_summary.json").read_text())
    report = dict(completed=completed, files={k:len(v) for k,v in seen.items()}, event_count=dict(events),
                  weight_sum=dict(sums), luminosity_fb=lumi, max_previous_weighted_bin_difference=largest,
                  max_companion_dz_cm=args.max_companion_dz,
                  raw_joint_order=["charge: plus, minus","passIso: false, true",
                                   "failOS: false, true","failSS: false, true"],
                  raw_joint={k:v.tolist() for k,v in raw.items()})
    root = Path(__file__).resolve().parents[3]
    sources = ["scripts/histmakers/mz_dilepton.py", "wremnants/production/z_companion_veto.py",
               "wremnants/production/recoil_tools.py", "scripts/studies/lowmass_dy_fits/run_z_companion.py",
               "scripts/studies/lowmass_dy_fits/z_companion.sbatch",
               "scripts/studies/lowmass_dy_fits/run_z_companion_submit82.py"]
    report["production"] = dict(host="submit82", container="wmassdevrolling:v72", comparison=str(args.prior),
                                repository_commit=subprocess.check_output(["git","rev-parse","HEAD"],cwd=root,text=True).strip(),
                                sha256={s:hashlib.sha256((root/s).read_bytes()).hexdigest() for s in sources},
                                recoil_model="/work/submit/david_w/RecoilCalibration/data/highPU_DeepMETPVRobust_v4_dilepton_wide/model_mc_data.tflite")
    print(f"{len(completed)}/{len(manifests)} shards, {sum(report['files'].values())} files, "
          f"{sum(events.values())} events, {lumi:.9f} fb-1")
    print("Largest weighted bin difference:", largest)
    if args.save:
        assert len(completed) == len(manifests) == info["shards"]
        assert {k:v["files"] for k,v in info["datasets"].items()} == report["files"]
        assert abs(info["luminosity_fb"] - lumi) < 1e-6
        args.save.write_text(json.dumps(report,indent=2)+"\n")


if __name__ == "__main__":
    main()
