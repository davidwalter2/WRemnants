"""Read Dec 31 results with the standard TensorFlow Rabbit reader in wmassdevrolling:v72.

Use WRemnants/{rabbit,wums} on PYTHONPATH. No JAX package is needed.
With no arguments, process all completed runs. Otherwise supply output folder names.
"""
from pathlib import Path
import json
import sys

import h5py
import numpy as np
from rabbit import io_tools

from compare_update import POI, diff
from jax_retest_report import BASE as PREVIOUS, CASES, outputs, differences, resources, reference
from jax_dec31_mappings import compare

BASE = PREVIOUS.parent / "261231_rabbitVerusJax"
UNFOLD = Path("/ceph/submit/data/user/d/david_w/Unfolding/rabbit_results/261229_insitu_unfolding") / "test5"
REV = "b8d23b9749a9b0bc65108e902507e44cf5c13103"
REPORT = BASE / "report"


def read_impacts(folder):
    data = {}
    with h5py.File(folder/"fitresults.hdf5") as f:
        g = f["results"]
        fallback = "parms" in g and "values" in g["parms"]
        if not fallback:
            result = io_tools.get_fitresult(f)
        for key in ("impacts", "impacts_grouped", "global_impacts", "global_impacts_grouped"):
            if fallback:
                hist = g[key]
                i = list(hist["axes_parms"].asstr()[:]).index(POI)
                val, labels = hist["values"][i], hist["axes_impacts"].asstr()[:]
            else:
                hist = result[key].get()
                i = list(hist.axes["parms"]).index(POI)
                val, labels = hist.values()[i], list(hist.axes["impacts"])
            assert np.isfinite(val).all() and len(val) == len(set(labels))
            data[key] = dict(zip(labels, val*100))
    return data


def wfit(folder, mode):
    version = "jax_" + mode + "_v100"
    prev = PREVIOUS / (version if mode.startswith("sr") else version + "_repeat")
    tf = reference(mode, "v100", "tf")
    result = outputs(folder)
    row = dict(model=CASES[mode], parameters=len(result[0]), edm=result[-1],
               sigma_MeV=result[2][result[0].index(POI)]*100)
    for key, ref in (("tf", tf), ("prev", prev)):
        row[key] = dict(path=str(ref), **resources(ref), **differences(result, outputs(ref)))
    if mode not in ("plain", "fold"):
        new, ref = read_impacts(folder), read_impacts(tf)
        row["impacts"] = {}
        for key in new:
            label, mx, n, _, _ = diff(new[key], ref[key])
            row["impacts"][key] = dict(count=n, max_diff_MeV=mx, at=label,
                missing=sorted(ref[key].keys()-new[key].keys()), extra=sorted(new[key].keys()-ref[key].keys()))
        row["split"] = {key:[ref["impacts_grouped"].get(key),new["impacts_grouped"].get(key)]
                        for key in ["stat","binByBinStat","mcStatDebias","mcStat"]}
    return row


def asimov(path):
    with h5py.File(path) as f:
        r, meta = io_tools.get_fitresult(f, "asimov", meta=True)
        hist = r["parms"].get()
        names = np.array(list(hist.axes["parms"]))
        order = np.argsort(names)
        assert len(set(names)) == len(names)
        x = hist.values()[order]
        s = np.sqrt(hist.variances()[order])
        assert np.isfinite(x).all() and np.isfinite(s).all()
        return (names[order], x, s, float(r["nllvalreduced"]), float(r["edmval"]),
                sorted(set(meta) & {"meta_info","meta_info_input"}))


def unfold(folder, mode, kind):
    ref = UNFOLD / ("out_tnp_cpu/fitresults_fit.hdf5" if kind == "params" else
                    ("out_tnp_vjp/fitresults.hdf5" if mode == "tnp" else "out_insitu_vjp_gpu/fitresults.hdf5"))
    file = folder / "fitresults.hdf5"
    names, x, s, nll, edm, meta = asimov(file)
    other, y, t, nllref, _, _ = asimov(ref)
    i = list(names).index("massShiftW10MeV")
    keys, a, b = np.intersect1d(names, other, return_indices=True)
    mask = t[b] > 0
    dx = np.abs(x[a][mask]-y[b][mask])/t[b][mask]
    ds = np.abs(s[a][mask]/t[b][mask]-1)
    row = dict(model=mode+" "+kind, parameters=len(x), matched=len(keys), reference=str(ref),
               tf_parameters=len(y), tf_zero_errors=int((~mask).sum()), nll=nll, tf_nll=nllref, edm=edm,
               injection=x[i], injection_sigma=s[i], metadata=meta,
               max_standardized_delta=dx.max(), max_relative_sigma_change=ds.max(),
               worst_parameter=keys[mask][dx.argmax()], worst_error=keys[mask][ds.argmax()])
    if kind == "hist":
        metrics = compare(str(ref), str(file))
        (REPORT / (folder.name+"_maps.json")).write_text(json.dumps(metrics, indent=2, allow_nan=False))
        print(folder.name, "mappings", len(metrics["axes"]), "issues", metrics["issues"][:2],
              metrics["postfit"].get("W/Z"))
    return row


def process(folder):
    log = (folder / "run.log").read_text(errors="replace").splitlines()
    assert REV in log[0]
    cmd = next(i for i,l in enumerate(log) if l.startswith("rabbit_fit.py "))
    memory = (folder / "memory.json").read_text()
    info = json.loads(memory)
    records = [l for l in log[cmd+1:] if any(s in l for s in (
        "[minimize]", "k-fold de-biasing:", "parameter values from", "[hybrid_logk]",
        "using GPU-native", "Minimizer stalled", "WARNING [rabbit_fit]", "INFO [rabbit_fit] Wrote"))]
    if info["exit"] != 0:
        records += log[-12:]
    (REPORT / (folder.name+".log")).write_text("\n".join(log[:cmd+1]+records)+"\n"+memory)
    row = dict(run=folder.name, exit=info["exit"])
    if not info["exit"]:
        row.update(resources(folder))
        _, mode, kind, *_ = folder.name.split("_")
        row.update(wfit(folder, mode) if mode in CASES else unfold(folder, mode, kind))
    else:
        row.update(wall_s=info["wall_seconds"], gpu_GiB=info["peak_GPU_MiB"]/1024,
                   host_GiB=info["peak_RSS_KiB"]/2**20, host=info["host"])
    (REPORT / (folder.name+".json")).write_text(json.dumps(row, indent=2, allow_nan=False)+"\n")
    print(folder.name, row.get("tf", row).get("max_standardized_delta"), row.get("injection"),
          row.get("nll"), row.get("impacts", {}).get("impacts_grouped",""))


if __name__ == "__main__":
    REPORT.mkdir(exist_ok=True)
    runs = [BASE/k for k in sys.argv[1:]] or sorted(p.parent for p in BASE.glob("jax_*/memory.json"))
    for run in runs:
        process(run)
