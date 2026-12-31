"""Build and summarize the 32-file Z-only resolution template swap.

Use the archived November rabbit environment for fitting. "corrected" adds the
paired flow-minus-ONNX difference in relative bin response to the November
full-statistics ONNX bin response, before applying 10*log(ratio). "raw"
uses the 32-file absolute response estimates. All fits use the same observed
data and nominal prediction. Deletion groups remove every fourth file.

Inside the CMS wmassdevrolling:v72 container on the compute node, run:

    cd /work/submit/david_w/WRemnants_wt/261110_pixelMultiplicityResponse
    source setup.sh
    export CUDA_VISIBLE_DEVICES= OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1
    export TF_NUM_INTRAOP_THREADS=8 TF_NUM_INTEROP_THREADS=1
    study=/ceph/submit/data/user/d/david_w/WMassAnalysis/histmaker_results/261204_flowPilot
    script=/work/submit/david_w/WRemnants/scripts/studies/muon_flow_hybrid_fit.py
    for stage in build fit summary; do python "$script" "$stage" --study "$study" --fit-workers 2 || break; done
"""
import argparse
from concurrent.futures import ThreadPoolExecutor
import json
from pathlib import Path
import shutil
import subprocess
import sys

import h5py
import hdf5plugin  # noqa: F401
import numpy as np

from muon_flow_score_ensemble import AREA, MASS_TENSOR, NOV_HIST, extract_part, write_json
from muon_flow_cache_closure import ETA, MASS


BASELINE = AREA / "rabbit_results/261112_mzBisect/ZMassDilepton_etaAbsEta_mll_my_onnx/ZMassDilepton.hdf5"
OLDWT = Path("/work/submit/david_w/WRemnants_wt/261110_pixelMultiplicityResponse")
GROUPS = ("corrected", "raw_flow", "raw_onnx")


def logk_data(f):
    ds = f["hlogk"]
    return ds[...].reshape(ds.attrs["original_shape"])


def reference():
    from wums import ioutils

    with h5py.File(NOV_HIST) as f:
        h = ioutils.pickle_load_h5py(f[next(k for k in f if k.startswith("Zmumu"))])["output"]
        nominal = h["nominal"].get()
        np.testing.assert_allclose(nominal.axes["etaAbsEta"].edges, ETA)
        np.testing.assert_allclose(nominal.axes["mll"].edges, MASS)
        ratio = (h["res_onnx"].get().values() / nominal.values()[..., None]).reshape(-1, 72)
    with h5py.File(BASELINE) as f, h5py.File(MASS_TENSOR) as orig:
        proc = f["hprocs"].asstr()[...].tolist().index("Z")
        names = f["hsysts"].asstr()[...].tolist()
        idx = [names.index(f"Resolution_correction_smearing_variation{k}") for k in range(72)]
        lk = logk_data(f)
        original = logk_data(orig)
        np.testing.assert_allclose(np.exp(lk[:, proc, :][:, idx] / 10), ratio, rtol=1e-10, atol=1e-12)
        view = original[:, proc, :]
        view[:, idx] = lk[:, proc, :][:,idx]
        np.testing.assert_array_equal(original, lk)
    return ratio, proc, idx


def build(study, output):
    ratio, proc, indices = reference()
    score = np.ones((len(ETA)-1, len(MASS)-1))
    uuids, checkpoints, parts = set(), set(), []
    for i in range(4, 36):
        source, = (study / "inputs").glob(f"NanoV9MCPostVFP_{i}_*.npz")
        cache = study / "extended/cache" / (source.stem + ".root")
        if not cache.exists() and i == 4:
            cache = study / "cache/z4.root"
        onnx = study / "onnx_validation.npz" if i == 4 else study / "extended/onnx" / source.name
        spectra = {}
        part = extract_part(source, cache, onnx, score, spectra=spectra)
        if part["source_uuid"] in uuids:
            raise ValueError("duplicate source UUID")
        uuids.add(part["source_uuid"])
        checkpoints.add(part["checkpoint_sha256"])
        parts.append(spectra)
        bin_path = output / "signed_spectra" / f"file_{i:02d}.npz"
        bin_path.parent.mkdir(parents=True, exist_ok=True)
        np.savez(bin_path, **spectra, eta_edges=ETA, mass_edges=MASS, source_uuid=part["source_uuid"])
    if len(checkpoints) != 1:
        raise ValueError("flow checkpoints differ")
    stats = {}
    for drop in (None, 0, 1, 2, 3):
        kept = [p for n, p in enumerate(parts) if drop is None or n % 4 != drop]
        nominal, delta_f, delta_o = (np.sum([p[k] for p in kept], axis=0)
                                      for k in ("nominal", "flow", "onnx"))
        if np.any(nominal <= 0):
            raise ValueError("nonpositive signed per-bin nominal")
        suffix = "" if drop is None else f"_drop{drop}"
        stats[suffix or "all"] = dict(files=len(kept), signed_pairs=int(nominal.sum()),
                                       min_bin=int(nominal.min()), max_bin=int(nominal.max()))
        new_ratios = dict(corrected=ratio + (delta_f-delta_o)/nominal[:, None],
                          raw_flow=1+delta_f/nominal[:, None], raw_onnx=1+delta_o/nominal[:, None])
        for method, r in new_ratios.items():
            if not np.all(np.isfinite(r) & (r > 0)):
                raise ValueError("nonpositive varied template")
            destination = output / (method + suffix) / "ZMassDilepton.hdf5"
            destination.parent.mkdir(parents=True, exist_ok=True)
            shutil.copyfile(BASELINE, destination)
            with h5py.File(destination, "r+") as f:
                lk = logk_data(f)
                view = lk[:, proc, :]
                view[:, indices] = 10 * np.log(r)
                f["hlogk"][...] = lk.ravel()
                np.testing.assert_allclose(np.exp(logk_data(f)[:, proc, :][:,indices] / 10), r, rtol=1e-10)
    write_json(output / "build.json", dict(november_input=str(BASELINE), november_hist=str(NOV_HIST),
               checkpoint=checkpoints.pop(), groups=stats,
               deletion_rule="delete files with (file_index - 4) % 4 equal to group"))


def tags():
    hybrids = [name + suffix for suffix in ("", "_drop0", "_drop1", "_drop2", "_drop3") for name in GROUPS]
    return ["baseline", *hybrids]


def fit(output, workers):
    def run(tag):
        dest = output / tag
        dest.mkdir(parents=True, exist_ok=True)
        tensor = dest / "ZMassDilepton.hdf5"
        options = ["--noHessian"] if "_drop" in tag else []
        if tag == "baseline":
            tensor = BASELINE
            options = ["--doImpacts", "--globalImpacts"]
        with (dest / "fit.log").open("w") as log:
            subprocess.run([sys.executable, str(OLDWT / "rabbit/bin/rabbit_fit.py"),
                            str(tensor), "-o", str(dest), "-t", "0",
                            "--unblind", *options], stdout=log, stderr=subprocess.STDOUT, check=True)
        print(f"{tag} complete", flush=True)
    with ThreadPoolExecutor(max_workers=workers) as pool:
        list(pool.map(run, tags()))


def summarize(output):
    from rabbit import io_tools

    fits = {}
    for tag in tags():
        fr = io_tools.get_fitresult(str(output / tag / "fitresults.hdf5"))
        pars = fr["parms"].get()
        idx = list(pars.axes["parms"]).index("massShiftZ100MeV")
        errors = pars.variances()
        fits[tag] = dict(mass_MeV=float(100 * pars.values()[idx]), edm=float(fr["edmval"]),
                         fit_error_MeV=float(100*np.sqrt(errors[idx])) if errors is not None and "_drop" not in tag else None)
    np.testing.assert_allclose(fits["baseline"]["mass_MeV"], -4.566, atol=0.002)
    mass = lambda k: fits[k]["mass_MeV"]
    diffs = {}
    for description, m, ref in (("paired_correction", "corrected", "baseline"), ("raw_flow_minus_onnx", "raw_flow", "raw_onnx")):
        def difference(suffix):
            return mass(m+suffix) - mass(ref if ref=="baseline" else ref+suffix)
        central = difference("")
        delete = np.array([difference(f"_drop{i}") for i in range(4)])
        diffs[description] = dict(shift_MeV=central, deletion_differences_MeV=delete.tolist(),
                                  paired_jackknife_se_MeV=float(np.sqrt(3)*delete.std()),
                                  jackknife_bias_estimate_MeV=float(3*(delete.mean()-central)))
    write_json(output / "summary.json", dict(fits=fits, differences=diffs))
    print(json.dumps(diffs, indent=2))


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("stage", choices=["build", "fit", "summary"])
    parser.add_argument("--study", type=Path, required=True)
    parser.add_argument("--fit-workers", type=int, default=1)
    args = parser.parse_args()
    out = args.study / "extended/hybrid_fit"
    if args.stage == "build":
        build(args.study, out)
    elif args.stage == "fit":
        fit(out, args.fit_workers)
    else:
        summarize(out)
