import json
from pathlib import Path
import h5py
import hdf5plugin
import numpy as np
from rabbit import io_tools

out = Path(__file__).resolve().parent
card = out.parent / "upsilon_masked.hdf5"
configs = [
    ("lite", "gamma", out.parent/"fitresults_observed.hdf5"),
    ("lite", "normal-multiplicative", out/"fitresults_lite_normal.hdf5"),
    ("full", "normal-multiplicative", out/"fitresults_full_normal.hdf5"),
]
with h5py.File(card) as f:
    names = f["upsilon/names"].asstr()[:]
    n = len(f["hdata_obs"])
    v = f["hsumw"]
    nominal = v[:].reshape(v.attrs["original_shape"])[:n]
    entry = {"input": str(card), "observation": "MuOnia 2016F/G/H", "detector_bins": n,
             "input_processes":f["hprocs"].asstr()[:].tolist(),
             "nominal_negative_yield_process_entries":int((nominal<0).sum()),
             "nominal_zero_yield_process_entries":int((nominal==0).sum()),
             "unconstrained_parameters":len(names), "fits":[]}
for m,t,path in configs:
    if not path.exists():
        continue
    if path.parent == out and "Results written in file" not in (out / (m+"_normal.log")).read_text():
        continue
    with h5py.File(path) as f:
        if "results" not in f:
            continue
        h = io_tools.get_fitresult(f)
        ph = h["parms"].get()
        idx = [list(ph.axes[0]).index(s) for s in names]
        v = ph.values()[idx]
        err = np.sqrt(ph.variances()[idx])
        if not entry["fits"]:
            ref = v.copy()
            referr = err.copy()
        d = (v-ref)/referr
        state_max = {s:float(np.max(abs(d[np.char.startswith(names.astype(str),s+"_")]))) for s in ("DY","Y1S","Y2S","Y3S")}
        entry["fits"].append({"mode":m,"constraint":t,"output":str(path),
            "saturated_deviance":float(2*h["nllvalreduced"]),"ndf":int(h["ndfsat"]),
            "edm":float(h["edmval"]),"minimizer_status":h.get("minimizer_status"),
            "median_abs_helicity_shift_in_nominal_errors":float(np.median(abs(d))),
            "max_abs_helicity_shift_in_nominal_errors":state_max,
            "max_shift_parameter":str(names[np.argmax(abs(d))]),
            "median_error_ratio_to_lite_gamma":float(np.median(err/referr))})
gamma = (out/"gamma_probe.log").read_text()
if "default NLL nan nonfinite gradients 553 / 553" in gamma and "lite best fit NLL nan nonfinite gradients 553 / 553" in gamma:
    entry["gamma_full_probe"] = {"status":"undefined likelihood on unchanged input",
        "mode":"full","constraint":"gamma","saturated_deviance":None,"ndf":None,"edm":None,
        "nonfinite_gradient_entries_at_nominal":553,"nonfinite_gradient_entries_at_lite_gamma_best_fit":553,
        "log":str(out/"gamma_probe.log")}
print(json.dumps(entry, default=lambda x:x.item(), indent=2))
(out/"comparison.json").write_text(json.dumps(entry,default=lambda x:x.item(),indent=2,allow_nan=False)+"\n")
