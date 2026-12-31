#!/usr/bin/env python3
"""Read the local production metadata for the Dec 18 UL16 audit. No event loops."""
from collections import Counter
from concurrent.futures import ThreadPoolExecutor
import sys
from datetime import datetime, timezone
from hashlib import sha256
import json
from pathlib import Path
import re
import runpy

WORK = Path("/work/submit")
STORE = Path("/ceph/submit/data/group/cms/store")
STUDY = Path("/ceph/submit/data/user/d/david_w/Unfolding/histmaker_results/261210_jpsi")
MONITOR = WORK / "pmlugato/JpsiAlcaFull2016/monitor/state"
CAMPAIGN = STORE / "group/zmass/JpsiAlca_2016PostVFP_full_20261201"
SOURCES = Path(__file__).resolve().parents[4]


def read(path):
    return json.loads(path.read_text())


def central():
    samples = runpy.run_path(str(SOURCES / "wremnants/jpsi_samples.py"))
    log = WORK / "david_w/ZMass/prod_NanoV15_v1.2_alcareco/completion_checks.log"
    totals = {}
    for line in log.read_text().splitlines():
        if "TkAlJpsiMuMu" not in line:
            continue
        match = re.search(r"(\S+/Nano\S+): (\d+) files, (\d+) events \(DAS (\d+), diff 0\); unreadable 0;", line)
        tag, files, events, expected = match.groups()
        assert events == expected
        totals[tag] = dict(files=int(files), events=int(events))
    defaults = {k: v for k, v in totals.items() if "Calib" not in k}
    assert len(defaults) == 5 and len(totals) == 10
    for k, v in defaults.items():
        assert totals[k.replace("TkAlJpsiMuMu", "TkAlJpsiMuMuCalib")]["events"] == v["events"]
    scans = {}
    for sample, prefix, n in (("data", "data", 16), ("pt8toInf", "pt8", 32), ("pt0to8", "pt0", 2)):
        paths = samples["discover"](sample)
        tags = {str(Path(p).relative_to(STORE / "group/zmass/NanoAOD").parents[2]) for p in paths}
        assert len(paths) == sum(defaults[t]["files"] for t in tags)
        counts = {}
        for i in range(n):
            log = (STUDY / "logs" / f"{prefix}_{i}.out").read_text()
            name = f"{sample}_{i:03d}of{n:03d}.root"
            match = re.findall(r"/" + re.escape(name) + r" (\d+) (\d+)\s*$", log, re.M)
            assert len(match) == 1 and (STUDY / name).is_file(), name
            counts[i] = tuple(map(int, match[0]))
        raw, selected = map(sum, zip(*counts.values()))
        assert raw == sum(defaults[t]["events"] for t in tags)
        scans[sample] = dict(files=len(paths), events=raw, selected=selected)
    assert scans["data"]["selected"] == read(STUDY / "fit_v2/jpsi_response.json")["data_total"]
    return dict(nano=totals, scans=scans, lumi=read(STUDY / "luminosity.json"))


def legacy_b():
    base = STORE / "mc/inclusive_btojpsix_2016postvfp_v3_merged"
    nano = base.with_name("inclusive_btojpsix_2016postvfp_v3_NanoAOD_v2")
    inputs = {p.name for p in base.glob("*.root")}
    outputs = {p.stem for p in nano.glob("*.root")}
    seen = set()
    events = 0
    paths = list(nano.glob("*.json"))
    # Read the small job summaries with bounded concurrency to hide Ceph latency.
    with ThreadPoolExecutor(max_workers=4) as pool:
        records = list(pool.map(read, paths))
    for p, record in zip(paths, records):
        name = Path(record["infile"]).name
        assert record["exit_code"] == 0 and p.stem in outputs and name not in seen
        seen.add(name)
        events += record["n_events"]
    assert seen == inputs and len(seen) == len(outputs)
    # The Aug 10 verify_merge_v3.py ROOT-entry check closed exactly for 2,520 files.
    # Nano n_events in the job sidecars can differ even for the paired ROOT files.
    assert len(inputs) == 2520
    return dict(files=len(inputs), merged_events_20260810=6770705, nano_summary_sum=events)


def lane_status(lane, cache):
    tasks, jobcounts, files, seen = {}, Counter(), Counter(), set()
    for path in sorted((MONITOR / "status").glob("*_" + lane + "_*.status.txt")):
        with path.open() as source:
            task = next(line for line in source if line.startswith("Task name:")).split()[2].split(":")[0]
            jobs = json.loads(next(line for line in source if line.startswith("{")))
        assert task not in tasks
        tasks[task] = jobs
        jobcounts.update(job["State"] for job in jobs.values())
    prefix = "*/v2/b*/*/*/*/*/" if lane == "MC" else "*/*/*/*/*/"
    for path in (CAMPAIGN / lane).glob(prefix + "TkAlJpsiMuMu_*.root"):
        task, jobid = path.parts[-3], path.stem.split("_")[-1]
        status = tasks.get(task, {}).get(jobid, {}).get("State", "unknown")
        assert (task, jobid) not in seen, path
        seen.add((task, jobid))
        item = cache.get(str(path))
        files[status + "_files"] += 1
        if not item or item["error"]:
            files[status + "_error_or_pending"] += 1
            continue
        files[status + "_events"] += item["events"]
        if lane != "MC":
            other = cache.get(str(path).replace("TkAlJpsiMuMu_", "TkAlJpsiX_"))
            if not other or other["error"] or other["events"] != item["events"]:
                files[status + "_X_missing_or_mismatch"] += 1
    assert files["finished_files"] == jobcounts["finished"]
    assert not files["finished_error_or_pending"] and not files["finished_X_missing_or_mismatch"]
    blocks = {}
    if lane != "MC":
        owner = "pmlugato" if lane == "Run2016G" else "havyn"
        for path in (WORK / owner / "JpsiAlcaFull2016/crab").glob(f"blocks_{lane}_*.json"):
            blocks[path.stem.split("_")[-1]] = len(read(path)["blocks"])
    return dict(tasks=len(tasks), jobs=jobcounts, files=files, blocks=blocks)


def main():
    result = dict(central=central())
    print("Validated central samples and scans", file=sys.stderr)
    result["legacy_b"] = legacy_b()
    print("Checked v3 job summaries", result["legacy_b"], file=sys.stderr)
    gen = WORK / "emanca/JpsiAlcaFull2016"
    digest = sha256((gen / "cfgs/gensim_cfg.py").read_bytes()).hexdigest()
    assert digest in (gen / "payload/manifest.json").read_text()
    result["gensim_sha256"] = digest
    scan = read(WORK / "pmlugato/REALmz/mz/real/WRemnants/btojpsix_mc_prep/genscan/scan_result.json")
    result["gen_scan"] = dict(generated=scan["generated"], loose=scan["eff"]["mu2.5_jpsi4.0"][0],
                              original=scan["eff"]["mu3.8_jpsi6.0"][0])
    source = MONITOR / "file_cache.json"
    stamp = source.stat().st_mtime
    cache = read(source)
    result["cache_utc"] = datetime.fromtimestamp(stamp, timezone.utc).isoformat(timespec="seconds")
    result["production"] = {lane: lane_status(lane, cache)
                            for lane in ("Run2016FpostVFP", "Run2016G", "Run2016H", "MC")}
    assert stamp == source.stat().st_mtime, "The production monitor refreshed. Repeat the snapshot."
    print(json.dumps(result, indent=2, sort_keys=True))


if __name__ == "__main__":
    main()
