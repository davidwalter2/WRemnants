"""Freeze, process and validate native mz_dilepton single-muon unfolding shards."""
import argparse
from collections import defaultdict
from concurrent.futures import ThreadPoolExecutor
import fcntl
import json
import os
from pathlib import Path
import runpy
import shlex
import subprocess
import sys
from tempfile import NamedTemporaryFile

import h5py
import numpy as np
import uproot
from wums import ioutils
from validate_unfolded_mz import BASE as LITERATURE_ARCHIVE

REPO = Path(__file__).resolve().parents[3]
OUT = REPO / ".upsilon_singlemu"
CATALOG = runpy.run_path(str(REPO / "wremnants/production/datasets/datasetDict_2016PostVFP.py"))["dataDict_extended"]
PRIORITY = ["Upsilon1SToMuMu", "Upsilon2SToMuMu", "Upsilon3SToMuMu", "Zmumu2to10", "Zmumu10to50", "SingleMuon"]


def save(path, value):
    with NamedTemporaryFile("w", dir=path.parent, prefix=f".{path.name}.", delete=False) as stream:
        json.dump(value, stream, indent=1)
        stream.write("\n")
    Path(stream.name).replace(path)


def process(name):
    bare = name.removesuffix("_2016PostVFP")
    if bare in PRIORITY:
        return ["Y1S", "Y2S", "Y3S", "DY", "DY", "data"][PRIORITY.index(bare)]
    group = CATALOG[name]["group"]
    if group == "Quarkonia":
        return "Charmonium"
    if group == "PhotonInduced":
        return group + ("GG" if name.startswith("GG") else "QG")
    return group


def prepare(args):
    if args.lepton_pt_max is not None and not (np.isfinite(args.lepton_pt_max) and args.lepton_pt_max > 26):
        raise ValueError("The upper lepton pT cut must exceed the 26 GeV tag threshold")
    archived = defaultdict(list)
    groups = {}
    event_counts = {}
    with h5py.File(args.archive) as h:
        lumi = ioutils.pickle_load_h5py(h["SingleMuon_2016PostVFP"])["lumi"]
        for name in sorted(set(h) - {"meta_info"}):
            item = ioutils.pickle_load_h5py(h[name])
            event_counts[name] = int(item["event_count"])
            for path in item["dataset"]["filepaths"]:
                if name in CATALOG:
                    sample = name
                else:
                    folder = Path(path).relative_to("/scratch/submit/cms/wmass/NanoAOD").parts[0]
                    matches = [sample for sample, spec in CATALOG.items() if spec["group"] == name
                               and any(f"/{folder}/" in p for p in spec["filepaths"])]
                    if len(matches) != 1:
                        raise ValueError((name, path, matches))
                    sample = matches[0]
                archived[sample].append(path)
                groups[sample] = name
    jobs = []
    chunks = {}
    for name, paths in archived.items():
        paths = sorted(paths)
        if len(set(paths)) != len(paths):
            raise ValueError(f"Duplicate file: {name}")
        # Use one first-file job per sample to validate every input format quickly.
        # Interleave chunks from distributed directories so pilot estimates cover production.
        n = (len(paths) - 1 + args.files - 1) // args.files
        chunks[name] = [[paths[0]]] + [paths[1+i::n] for i in range(n)]
    samples = sorted(chunks, key=lambda s: (PRIORITY.index(s.split("_")[0]) if s.split("_")[0] in PRIORITY else 99, s))
    for ix in range(max(map(len, chunks.values()))):
        for sample in samples:
            if ix >= len(chunks[sample]):
                continue
            no = len(jobs)
            directory = args.directory / "shards" / f"{no:03d}"
            directory.mkdir(parents=True, exist_ok=True)
            job = dict(sample=sample, process=process(sample), directory=str(directory),
                       filepaths=chunks[sample][ix], archive_group=groups[sample])
            if args.lepton_pt_max is not None:
                job["lepton_pt_max_GeV"] = args.lepton_pt_max
            job_path = directory / "job.json"
            if job_path.exists() and json.loads(job_path.read_text()) != job:
                raise ValueError(f"Conflicting frozen manifest at {job_path}")
            save(job_path, job)
            jobs.append(str(job_path))
    save(args.directory / "plan.json", dict(jobs=jobs, archive=str(args.archive), archive_event_counts=event_counts,
                                            lepton_pt_max_GeV=args.lepton_pt_max or 60., lumi_fb=lumi, samples=samples))
    print(f"{sum(map(len, archived.values()))} files, {len(samples)} samples, {len(jobs)} shards; {lumi} /fb")


def run_one(args, job_path):
    job_path = Path(job_path)
    job = json.loads(job_path.read_text())
    out = job_path.parent
    with (out / "lock").open("a") as lock:
        try:
            fcntl.flock(lock, fcntl.LOCK_EX | fcntl.LOCK_NB)
        except BlockingIOError:
            if not os.environ.get("SLURM_JOB_ID"):
                return
            # A successful array dependency must mean the shard really finished.
            fcntl.flock(lock, fcntl.LOCK_EX)
        if (out / "done.json").is_file():
            return
        cmd = [sys.executable, "-u", "scripts/histmakers/mz_dilepton.py", "--mll", "2", "20",
               "--nonTrigMuonPt", "3", "--nonTrigMuonId", "loose", "--muonCorrData", "none",
               "--muonCorrMC", "none", "--noSmearing", "--cvhBadModules", "none", "--onlyMainHistograms",
               "--singleMuonUpsilonSkim", str(job_path), "--noScaleToData", "--forceDefaultName",
               "-j", str(args.threads), "-o", str(out)]
        if "lepton_pt_max_GeV" in job:
            cmd.extend(["--pt", "34", "26", str(job["lepton_pt_max_GeV"])])
        if job["process"] == "DY":
            cmd.extend(["--pdfs", "--theoryCorr", "--dyVacuumPolarization"])
            if job["sample"].startswith("Zmumu10to50"):
                cmd.append("--largePtScales")
        (out / "command.txt").write_text(shlex.join(cmd) + "\n")
        with (out / "run.log").open("w") as log:
            subprocess.run(cmd, cwd=REPO, stdout=log, stderr=subprocess.STDOUT, check=True)
        product = out / "mz_dilepton.hdf5"
        with h5py.File(product) as f:
            record = ioutils.pickle_load_h5py(f[job["sample"]])
            if sorted(record["dataset"]["filepaths"]) != sorted(job["filepaths"]):
                raise ValueError(f"{out}: incomplete file coverage")
            if job["process"] == "DY" and "singleMuDYGenMoments" not in record["output"]:
                raise ValueError(f"{out}: missing DY moments")
            info = dict(weight_sum=record["weight_sum"], event_count=record["event_count"],
                        xsec_pb=record["dataset"]["xsec"], lumi_fb=record.get("lumi", 0.))
            if "lepton_pt_max_GeV" in job:
                cfg = ioutils.pickle_load_h5py(f["meta_info"])["args"]
                np.testing.assert_equal(cfg["pt"], [34,26,job["lepton_pt_max_GeV"]])
        with uproot.open(out / "events.part.root") as f:
            tree = f["Events"]
            info["selected"] = tree.num_entries
            required = {"ptll", "mll", "absYll", "phiStarll", "cosThetaStarll", "nominal_weight"}
            if "lepton_pt_max_GeV" in job:
                required.update(("trigMuons_pt0", "nonTrigMuons_pt0"))
                if job["process"] != "data" and cfg["smooth3dsf"]:
                    required.update(("singleMuTagEfficiencyPt", "singleMuTagEfficiencySAPt", "singleMuTagEfficiencyUT"))
            missing = required.difference(tree.keys())
            if missing:
                raise ValueError(f"{out}: missing skim branches {sorted(missing)}")
        (out / "events.part.root").replace(out / "events.root")
        save(out / "done.json", info)


def run(args):
    jobs = json.loads((args.directory / "plan.json").read_text())["jobs"]
    job_ids = list(range(len(jobs))) if args.jobs is None else args.jobs
    # Allow independent workers to finish all remaining jobs even if one shard fails.
    with ThreadPoolExecutor(max_workers=args.workers) as pool:
        futures = [pool.submit(run_one, args, jobs[i]) for i in job_ids]
        failures = []
        for i, future in zip(job_ids, futures):
            try:
                future.result()
            except Exception as exc:
                failures.append((i, str(exc)))
        if failures:
            raise RuntimeError(f"Failed shards: {failures}")


def inventory(args):
    plan = json.loads((args.directory / "plan.json").read_text())
    counts, sums, group_counts = defaultdict(int), defaultdict(float), defaultdict(int)
    lumi = 0.
    shards = []
    for p in map(Path, plan["jobs"]):
        if not (p.parent / "done.json").is_file():
            continue
        job, done = (json.loads(q.read_text()) for q in [p, p.parent / "done.json"])
        name = job["sample"]
        sums[name] += done["weight_sum"]
        counts[name] += len(job["filepaths"])
        group_counts[job["archive_group"]] += int(done["event_count"])
        lumi += done["lumi_fb"]
        shards.append(dict(path=str(p.parent / "events.root"), stats=str(p.parent / "mz_dilepton.hdf5"),
                           process=job["process"], sample=name, is_data=job["process"]=="data", **done))
    complete = len(shards) == len(plan["jobs"])
    if not complete and not args.partial:
        raise ValueError(f"Production in progress: {len(shards)} / {len(plan['jobs'])} shards")
    if complete:
        if dict(group_counts) != plan["archive_event_counts"]:
            raise ValueError(f"Event count mismatch: {group_counts} expected {plan['archive_event_counts']}")
        np.testing.assert_allclose(lumi, plan["lumi_fb"], rtol=0., atol=1e-8)
    with h5py.File(args.literature_archive) as archive:
        resonance_xsecs = {sample: ioutils.pickle_load_h5py(archive[sample])["dataset"]["xsec"]
                           for sample in plan["samples"] if CATALOG[sample]["group"] == "Quarkonia"}
    for shard in shards:
        s = shard["sample"]
        shard["fit_xsec_pb"] = resonance_xsecs.get(s, shard["xsec_pb"])
        shard["pb_per_weight"] = 1. if shard["is_data"] else shard["fit_xsec_pb"] / sums[s]
        shard["dataset_signed_denominator"] = sums[s]
    save(args.directory / ("pilot-inventory.json" if args.partial else "inventory.json"),
         dict(lumi_fb=plan["lumi_fb"], processed_data_lumi_fb=lumi, complete=complete,
              lepton_pt_max_GeV=plan.get("lepton_pt_max_GeV",60.),
              literature_xsec_archive=str(args.literature_archive),
              input_file_counts=counts, shards=shards))
    print(f"{len(shards)}/{len(plan['jobs'])} shards, {len(counts)} samples, {sum(group_counts.values())} events")


def closure(args):
    """Integrate the shared archive bins in 9.2–10.5 GeV for data and non-DY templates."""
    inventory = json.loads((args.directory / ("pilot-inventory.json" if args.partial else "inventory.json")).read_text())
    plan = json.loads((args.directory / "plan.json").read_text())
    yields = defaultdict(lambda: np.zeros(2))
    luminosity = inventory["lumi_fb"] * 1000.
    groups = {shard["path"]: json.loads(Path(shard["path"]).with_name("job.json").read_text())["archive_group"]
              for shard in inventory["shards"]}
    group_counts = defaultdict(int)
    for shard in inventory["shards"]:
        group_counts[groups[shard["path"]]] += int(shard["event_count"])
    for shard in inventory["shards"]:
        if shard["process"] == "DY":
            continue
        group = groups[shard["path"]]
        if group_counts[group] != plan["archive_event_counts"][group]:
            if not args.partial:
                raise ValueError(f"Missing events from {group}")
            continue
        factor = 1. if shard["is_data"] else shard["pb_per_weight"] * luminosity
        with uproot.open(shard["path"]) as f:
            columns = ["mll", "nominal_weight"]
            if inventory.get("lepton_pt_max_GeV",60.) > 60:
                columns.extend(["trigMuons_pt0","nonTrigMuons_pt0"])
            rows = f["Events"].arrays(columns, library="np")
        mask = (rows["mll"] >= 9.2) & (rows["mll"] < 10.5)
        if "trigMuons_pt0" in columns:
            mask &= (rows["trigMuons_pt0"]<60) & (rows["nonTrigMuons_pt0"]<60)
        weights = rows["nominal_weight"][mask] * factor
        yields[group] += [weights.sum(), np.square(weights).sum()]
    closure = {}
    with h5py.File(args.literature_archive) as f:
        for group, reco in yields.items():
            r = ioutils.pickle_load_h5py(f[group])
            h = r["output"]["nominal_mllRegions"].get()
            if h.axes.name != ("mll", "ptll", "yll", "cosThetaStarll"):
                raise ValueError(f"{group}: unexpected control axes {h.axes.name}")
            lo, hi = np.searchsorted(h.axes["mll"].edges, [9.2, 10.5]) + int(h.axes["mll"].traits.underflow)
            np.testing.assert_allclose(h.axes["yll"].edges[[0, -1]], [-2.4, 2.4])
            vals = [getattr(h, getter)(flow=True)[lo:hi, :, 1:-1, :].sum() for getter in ("values", "variances")]
            # Histograms were stored after the original scaling. Datagroups
            # applies the ratio of the archived literature and production xsecs.
            scale = 1. if r["dataset"].get("is_data", False) else r["dataset"]["xsec"] * luminosity / r["weight_sum"]
            expected = np.array(vals) * [scale, scale**2]
            closure[group] = dict(selected=reco.tolist(), archive=expected.tolist())
    save(args.directory / ("pilot-archive-closure.json" if args.partial else "archive-closure.json"), closure)
    for group, item in closure.items():
        np.testing.assert_allclose(item["selected"], item["archive"], rtol=2e-7, atol=2e-6, err_msg=group)
    print(f"{len(closure)} data and MC archive groups close in yield and sum of squared weights")
    if args.compare_skim_dir is not None:
        compare_selected(inventory, args.compare_skim_dir, args.directory)


def compare_selected(inventory, original, directory):
    """Match selected rows under the original two lepton cuts, allowing shuffled I/O order."""
    with (original / "inventory.json").open() as stream:
        old = json.load(stream)
    pt_max = old.get("lepton_pt_max_GeV", 60.)
    if not old["complete"] or not inventory["complete"] or pt_max >= inventory["lepton_pt_max_GeV"]:
        raise ValueError("The comparison requires both complete inventories and a strictly looser new cut")
    if old["input_file_counts"] != inventory["input_file_counts"]:
        raise ValueError("Input samples or file counts differ")
    columns = ["run", "luminosityBlock", "event", "mll", "ptll", "absYll",
               "cosThetaStarll", "phiStarll", "nominal_weight"]
    old_shards = {Path(s["path"]).parent.name: s for s in old["shards"]}
    report = defaultdict(lambda: dict(original=0, overlap=0, added=0))
    for s in inventory["shards"]:
        newpath = Path(s["path"])
        backup = old_shards.pop(newpath.parent.name)
        oldpath = Path(backup["path"])
        if (s["sample"] != backup["sample"]
                or json.loads(newpath.with_name("job.json").read_text())["filepaths"]
                != json.loads(oldpath.with_name("job.json").read_text())["filepaths"]):
            raise ValueError(f"Shard input mismatch for {newpath}")
        with (uproot.open(oldpath, handler=uproot.source.file.MemmapSource) as a,
              uproot.open(newpath, handler=uproot.source.file.MemmapSource) as b):
            before = a["Events"].arrays(columns, library="np")
            after = b["Events"].arrays([*columns,"trigMuons_pt0","nonTrigMuons_pt0"], library="np")
        keep = (after["trigMuons_pt0"] < pt_max) & (after["nonTrigMuons_pt0"] < pt_max)
        overlap = {key: value[keep] for key,value in after.items() if key in columns}
        order = [np.lexsort(tuple(rows[k] for k in reversed(columns))) for rows in (before, overlap)]
        for key in columns:
            np.testing.assert_array_equal(before[key][order[0]], overlap[key][order[1]],
                                          err_msg=f"Original selected rows differ for {s['sample']} {newpath.parent.name} {key}")
        totals = report[s["process"]]
        totals["original"] += len(before["event"])
        totals["overlap"] += int(keep.sum())
        totals["added"] += int((~keep).sum())
    if old_shards:
        raise ValueError(f"Missing old shards {list(old_shards)}")
    save(directory/"selected-overlap-closure.json", dict(previous_cut_GeV=pt_max,
         current_cut_GeV=inventory["lepton_pt_max_GeV"], checked_columns=columns, rows=dict(report)))


if __name__ == "__main__":
    p = argparse.ArgumentParser(__doc__)
    p.add_argument("action", choices=["prepare", "run", "inventory", "closure"])
    p.add_argument("--directory", type=Path, default=OUT)
    p.add_argument("--archive", type=Path, default=LITERATURE_ARCHIVE)
    p.add_argument("--literature-archive", type=Path, default=LITERATURE_ARCHIVE)
    p.add_argument("--files", type=int, default=400)
    p.add_argument("--lepton-pt-max", type=float, help="Upper cut for both leptons, frozen into each shard during prepare")
    p.add_argument("--workers", type=int, default=1)
    p.add_argument("--threads", type=int, default=16)
    p.add_argument("--jobs", type=int, nargs="+")
    p.add_argument("--partial", action="store_true")
    p.add_argument("--compare-skim-dir", type=Path, help="Also check selected event and weight identity under the old cuts")
    a = p.parse_args()
    a.directory = a.directory.resolve()
    {"prepare": prepare, "run": run, "inventory": inventory, "closure": closure}[a.action](a)
