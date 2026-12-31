"""Profile the archived Z likelihood with the hybrid support and object fallback.

Run in the historical v72 rabbit checkout environment documented in
muon_flow_hybrid_fit.py. This updates the 72 Z-only resolution responses on
copies of the prior anchored flow tensors. Four leave-eight-file-out fits
reuse the matching deletion baselines to estimate the MC error on the change.
"""
import argparse
import fcntl
import hashlib
import json
from pathlib import Path
import shutil
import subprocess
import sys

import h5py
import hdf5plugin  # noqa: F401
import numpy as np

from muon_flow_hybrid_fit import OLDWT, logk_data
from muon_flow_score_ensemble import write_json


def run(study, out):
    from rabbit import io_tools
    pilot = study / "extended/hybrid_fit"
    prior = json.loads((pilot / "summary.json").read_text())["fits"]
    files = []
    for i in range(4,36):
        with np.load(out / "parts" / f"file_{i:02d}.npz") as f:
            files.append((f["nominal"],f["hybrid"]-f["flow"]))
    results = {}
    for g in (None,0,1,2,3):
        key = "corrected" if g is None else f"corrected_drop{g}"
        directory = out / "mass_fit" / key
        directory.mkdir(exist_ok=True,parents=True)
        path = directory / "ZMassDilepton.hdf5"
        shutil.copyfile(pilot / key / path.name,path)
        keep = [p for i,p in enumerate(files) if i%4 != g]
        nominal = sum(p[0] for p in keep)
        change = sum(p[1] for p in keep)/nominal[:, None]
        with h5py.File(path,"r+") as f:
            ip = f["hprocs"].asstr()[...].tolist().index("Z")
            h = f["hsysts"].asstr()[...].tolist()
            ix = [h.index(f"Resolution_correction_smearing_variation{k}") for k in range(72)]
            full = logk_data(f)
            z = full[:,ip,:]
            ratio = np.exp(z[:,ix] / 10) + change
            if not np.all(np.isfinite(ratio) & (ratio>0)):
                raise ValueError("invalid hybrid varied bin ratio")
            z[:,ix] = 10 * np.log(ratio)
            f["hlogk"][...] = full.ravel()
        args = [sys.executable,str(OLDWT/"rabbit/bin/rabbit_fit.py"),str(path),"-o",str(directory),"-t","0","--unblind"]
        if g is not None:
            args.append("--noHessian")
        with (directory/"fit.log").open("w") as f:
            subprocess.run(args,stdout=f,stderr=subprocess.STDOUT,check=True)
        obj = io_tools.get_fitresult(str(directory/"fitresults.hdf5"))
        pars = obj["parms"].get()
        i = list(pars.axes["parms"]).index("massShiftZ100MeV")
        mass = float(100 * pars.values()[i])
        results[key] = dict(mass_MeV=mass,prior_mass_MeV=prior[key]["mass_MeV"],
                            difference_MeV=mass-prior[key]["mass_MeV"],
                            edm=float(obj["edmval"]))
        print(key,results[key],flush=True)
    err = float(np.sqrt(3)*np.std([results[f"corrected_drop{g}"]["difference_MeV"] for g in range(4)]))
    write_json(out/"mass_fit/summary.json",dict(fits=results,hybrid_minus_flow_jackknife_se_MeV=err))


def coordinated_run(study, out):
    # Two independent consumers may trigger the same fit after spectra are
    # ready. Reuse a verified run if the scripts, spectra and inputs match.
    folder = out / "mass_fit"
    folder.mkdir(exist_ok=True, parents=True)
    with (folder / ".fit.lock").open("a") as handle:
        fcntl.flock(handle, fcntl.LOCK_EX)
        source = study / "extended/hybrid_fit"
        inputs = [Path(__file__), OLDWT/"rabbit/bin/rabbit_fit.py", source/"summary.json"]
        inputs.extend(out/"parts"/f"file_{i:02d}.npz" for i in range(4,36))
        inputs.extend(source / name / "ZMassDilepton.hdf5" for name in
                      ["corrected", *[f"corrected_drop{i}" for i in range(4)]])
        digest = hashlib.sha256()
        for path in inputs:
            digest.update(hashlib.sha256(path.read_bytes()).digest())
        fingerprint = digest.hexdigest()
        marker = folder / "input_fingerprint.json"
        if (marker.exists() and (folder/"summary.json").exists()
                and json.loads(marker.read_text())["sha256"] == fingerprint):
            print("Verified prior fit with identical inputs", flush=True)
            return
        run(study, out)
        write_json(marker, {"sha256": fingerprint})


if __name__=="__main__":
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument("--study",type=Path,required=True)
    p.add_argument("--out",type=Path,required=True)
    args=p.parse_args()
    coordinated_run(args.study,args.out)
