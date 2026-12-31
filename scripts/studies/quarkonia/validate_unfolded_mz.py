"""Reproduce the single-muon-trigger dimuon validation with frozen full-statistics inputs.

Prepare symlinks from the historical HDF5 manifest, run only the changed MC
through mz_dilepton, and replace their outputs in the literature-normalized
validation. Run the run and merge stages on a compute node in WRemnants.
"""
import argparse
import concurrent.futures
import hashlib
import json
import os
from pathlib import Path
import shlex
import shutil
import subprocess
import sys

import h5py
import hist
import numpy as np
from wums import ioutils


REPO = Path(__file__).resolve().parents[3]
ARCHIVE = Path("/ceph/submit/data/user/d/david_w/WMassAnalysis/histmaker_results/261126_dimuon_mll2to20")
BASE = ARCHIVE / ("mz_dilepton_scetlib_dyturbo_CT18Z_N3p0LL_N2LO_Corr_maxFiles_m1"
                  "_mll2to20_nonTrigPt3Loose_stdTracks_regions_cat_literatureXsec.hdf5")
NANO = Path("/scratch/submit/cms/wmass/NanoAOD")
SAMPLES = {**{f"Upsilon{i}SToMuMu_2016PostVFP": 1 for i in (1, 2, 3)},
           "Zmumu2to10_2016PostVFP": 2, "Zmumu10to50_2016PostVFP": 4}
WINDOWS = [[(2., 2.95), (3.25, 3.55), (3.8, 9.2), (10.5, 20.)], [(2.95, 3.25)],
           [(3.55, 3.8)], [(9.2, 9.7)], [(9.85, 10.15)], [(10.2, 10.5)], [(9.7, 9.85), (10.15, 10.2)]]
EDGES = [2, 2.95, 3.25, 3.55, 3.8, 9.2, 9.7, 9.85, 10.15, 10.2, 10.5, 20]


def prepare(args):
    with h5py.File(args.baseline) as f:
        inventory = {s: ioutils.pickle_load_h5py(f[s])["dataset"]["filepaths"] for s in SAMPLES}
    args.directory.mkdir(parents=True, exist_ok=True)
    for s, paths in inventory.items():
        if not paths or len(set(paths)) != len(paths):
            raise ValueError(f"Nonunique or empty input inventory for {s}")
        for i, item in enumerate(paths):
            src = Path(item)
            # Use a stable name to distinguish identically named Nano files in nested jobs.
            rel = src.relative_to(NANO)
            link = args.directory / "inputs" / f"{s}_{i % SAMPLES[s]}" / Path(*rel.parts[:2]) / f"{i:05d}.root"
            link.parent.mkdir(parents=True, exist_ok=True)
            if not link.is_symlink():
                link.symlink_to(src)
            if os.readlink(link) != item:
                raise ValueError(f"Conflicting input {link}")
    (args.directory / "files.json").write_text(json.dumps(inventory, indent=2) + "\n")


def run_shard(args, sample, i):
    key = f"{sample}_{i}"
    out = args.directory / "runs" / key
    out.mkdir(parents=True, exist_ok=True)
    flags = ["--dyVacuumPolarization"] if sample.startswith("Z") else ["--upsilonUnfolded", str(args.payload)]
    if sample.startswith("Upsilon") and not args.payload.is_file():
        raise FileNotFoundError(args.payload)
    cmd = [sys.executable, "scripts/histmakers/mz_dilepton.py", "--mll", "2", "20", "--nonTrigMuonPt", "3",
           "--nonTrigMuonId", "loose", "--muonCorrData", "none", "--muonCorrMC", "none", "--noSmearing",
           "--cvhBadModules", "none", "--onlyMainHistograms", "--auxiliaryProcs", "Quarkonia", "--maxFiles", "-1",
           "--filterProcs", sample, "--excludeProcs", "QCD", "DYlowMass", "Zmumu_2016PostVFP",
           "--dataPath", str(args.directory / "inputs" / key), "--mllRegions", *map(str, EDGES),
           "-j", str(args.threads), "-o", str(out), "--postfix", "mll2to20_unfoldingValidation",
           "--noScaleToData", "--mllRegionsCorrectionControl", *flags]
    payload_hash = None
    if sample.startswith("Upsilon"):
        payload_hash = hashlib.sha256(args.payload.read_bytes()).hexdigest()
    if (out / "done.json").is_file():
        completed = json.loads((out / "done.json").read_text())
        if completed.get("unfolded_payload_sha256") != payload_hash:
            raise ValueError(f"{key} contains a different unfolded payload. Use a fresh --directory.")
        return
    (out / "command.txt").write_text(shlex.join(cmd) + "\n")
    with (out / "run.log").open("w") as log:
        subprocess.run(cmd, cwd=REPO, stdout=log, stderr=subprocess.STDOUT, check=True)
    [prod] = out.glob("*.hdf5")
    with h5py.File(prod) as f:
        r = ioutils.pickle_load_h5py(f[sample])
        nfiles = len(list((args.directory / "inputs" / key).rglob("*.root")))
        if "nominal_mllRegions_original" not in r["output"] or len(r["dataset"]["filepaths"]) != nfiles:
            raise ValueError(f"Incomplete closure sample {key}")
        meta = dict(sample=sample, filename=prod.name, event_count=r["event_count"],
                    weight_sum=r["weight_sum"], unfolded_payload_sha256=payload_hash)
    (out / "done.json").write_text(json.dumps(meta) + "\n")


def run(args):
    samples = [s for s in SAMPLES if (s.startswith("Z") if args.family == "dy" else s.startswith("Upsilon"))]
    jobs = [(s, i) for s in samples for i in range(SAMPLES[s])]
    with concurrent.futures.ThreadPoolExecutor(max_workers=args.workers) as pool:
        submitted = [pool.submit(run_shard, args, sample, i) for sample, i in jobs]
        for future in concurrent.futures.as_completed(submitted):
            future.result()


def categorize(h):
    mass = h.axes["mll"]
    out = hist.Hist(hist.axis.Integer(0, len(WINDOWS), name="mllRegion", underflow=False, overflow=False),
                    *(ax for ax in h.axes if ax.name != "mll"), storage=hist.storage.Weight())
    view = np.moveaxis(h.view(flow=True), list(h.axes.name).index("mll"), 0)
    for j, spans in enumerate(WINDOWS):
        for a, b in spans:
            i = np.searchsorted(mass.edges, [a, b])
            np.testing.assert_array_equal(mass.edges[i], [a, b])
            lo, hi = i + int(mass.traits.underflow)
            for field in ("value", "variance"):
                out.view(flow=True)[field][j] += view[field][lo:hi].sum(axis=0)
    return out


def corrected_sample(sample, args, expected, inventory, lumi, payload_hash):
    outputs = {}
    records = []
    denom = 0.
    nevt = 0
    files = []
    xsec = None
    for i in range(SAMPLES[sample]):
        directory = args.directory / "runs" / f"{sample}_{i}"
        done = json.loads((directory / "done.json").read_text())
        if sample.startswith("Upsilon") and done["unfolded_payload_sha256"] != payload_hash:
            raise ValueError(f"{sample} was produced with a different unfolded payload")
        with h5py.File(directory / done["filename"]) as h:
            runinfo = ioutils.pickle_load_h5py(h["meta_info"])
            records.append({k: runinfo[k] for k in ("command", "git_hash", "args")})
            shard = ioutils.pickle_load_h5py(h[sample])
            current_xsec = shard["dataset"]["xsec"]
            if i and current_xsec != xsec:
                raise ValueError(f"{sample} cross sections differ across shards")
            xsec = current_xsec
            denom += shard["weight_sum"]
            nevt += shard["event_count"]
            files.extend(os.readlink(p) if Path(p).is_symlink() else p for p in shard["dataset"]["filepaths"])
            if i and set(outputs) != set(shard["output"]):
                raise ValueError(f"Histogram names differ for {sample}")
            for name, proxy in shard["output"].items():
                if i:
                    outputs[name] += proxy.get()
                else:
                    outputs[name] = proxy.get()

    if sorted(files) != sorted(inventory) or nevt != expected["event_count"] or denom <= 0:
        raise ValueError(f"{sample} shard inventory, input event count or signed denominator mismatch")

    # Keep the historical luminosity scaling. With the cross section restored
    # to its native filtered value, Datagroups will then apply a factor of one.
    scale = lumi * xsec / denom
    for h in outputs.values():
        h *= scale
    original = outputs["nominal_mllRegions_original"]
    archive = expected["output"]["nominal_mllRegions"].get()
    for getter in ("values", "variances"):
        control_values = getattr(original, getter)(flow=True)
        archive_values = getattr(archive, getter)(flow=True)
        np.testing.assert_allclose(control_values, archive_values, rtol=2e-7,
                                   atol=1e-6, err_msg=f"{sample} {getter}")
    original_cat = categorize(original)
    new_cat = categorize(outputs["nominal_mllRegions"])
    outputs["nominal_mllCat"] = new_cat
    outputs["nominal_mllCat_original"] = original_cat
    info = dict(input_files=len(files), event_count=nevt, signed_denominator=denom,
                xsec_pb=xsec, literature_xsec_pb=expected["dataset"]["xsec"], lumi_pb_inverse=lumi,
                sumw_before=float(original_cat.sum(flow=True).value),
                sumw_after=float(new_cat.sum(flow=True).value))
    result = dict(expected, dataset=dict(expected["dataset"], xsec=xsec), weight_sum=lumi*xsec,
                  output={k: ioutils.H5PickleProxy(v) for k, v in outputs.items()})
    return result, info, records


def merge(args):
    inventory = json.loads((args.directory / "files.json").read_text())
    payload_hash = hashlib.sha256(args.payload.read_bytes()).hexdigest()
    tmp = args.directory / "corrected.part.hdf5"
    shutil.copyfile(args.baseline, tmp)
    checks = {}
    producers = {}
    with h5py.File(tmp, "r+") as f:
        lumi = ioutils.pickle_load_h5py(f["SingleMuon_2016PostVFP"])["lumi"] * 1000
        for sample in SAMPLES:
            expected = ioutils.pickle_load_h5py(f[sample])
            result, checks[sample], producers[sample] = corrected_sample(
                sample, args, expected, inventory[sample], lumi, payload_hash
            )
            del f[sample]
            ioutils.pickle_dump_h5py(sample, result, f)
        meta = ioutils.pickle_load_h5py(f["meta_info"])
        meta["unfolded_mz_validation"] = dict(
            baseline=str(args.baseline), checks=checks, unfolded_payload_sha256=payload_hash,
            corrected_samples=list(SAMPLES), producers=producers,
        )
        del f["meta_info"]
        ioutils.pickle_dump_h5py("meta_info", meta, f)
    tmp.replace(args.directory / "corrected.hdf5")
    (args.directory / "closure.json").write_text(json.dumps(checks, indent=2) + "\n")


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("stage", choices=["prepare", "run", "merge"])
    parser.add_argument("--directory", type=Path, default=Path(".upsilon_mz_validation"))
    parser.add_argument("--baseline", type=Path, default=BASE)
    parser.add_argument("--payload", type=Path)
    parser.add_argument("--workers", type=int, default=3)
    parser.add_argument("--threads", type=int, default=24)
    parser.add_argument("--family", choices=["dy", "upsilon"])
    args = parser.parse_args()
    args.directory = args.directory.resolve()
    if args.payload:
        args.payload = args.payload.resolve()
    if args.stage == "run" and not args.family:
        parser.error("run needs --family")
    if (args.stage == "merge" or args.family == "upsilon") and not args.payload:
        parser.error("supply --payload")
    {"prepare": prepare, "run": run, "merge": merge}[args.stage](args)
