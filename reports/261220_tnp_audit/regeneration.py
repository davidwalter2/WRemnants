#!/usr/bin/env python3
"""Estimate replacement AODSIM cost for the private UL16 MuFilterPt20 samples.

Run on a shared-filesystem compute node with Python 3.9+.
    python3 regeneration.py > regeneration.csv

The private production discards reco.root (AODSIM) at the end of the Mini
step. The 1-slot job wall clock time consumed inside GEN, SIM, DIGI, HLT
and RECO sums to a slot-hour estimate. It includes CMS startup within steps,
I/O and any wait inside them. It excludes queueing, transfers outside steps,
failed attempts, Mini, Nano and the new tag-and-probe step. The old Mini and
ordinary WMass Nano steps are shown separately for scale only.

Validate uniqueness, merged file totals and the exact set of scheduled jobs
using the Mini merge manifests. 'events' is the number of accepted output
events surviving all steps, so GEN cost includes rejected events. For each
state, use only successful, single-pass, chronologically consistent job
logs for timing. Sum slot seconds across those jobs, divide by the matched
accepted event count, then extrapolate to the state's full event count.
"""
import csv
import datetime as dt
import json
import re
import sys
from collections import Counter
from pathlib import Path

PROD = Path("/work/submit/lavezzo/261117_onia_production/prod")
CEPH = Path("/ceph/submit/data/user/d/david_w/MC_Production")
STEPS = ["lhegen", "sim", "digi", "hlt", "reco", "mini", "wmassnano"]
TIMESTAMP = re.compile(
    r"^\S+\s+(\w+ +\d+ \d+:\d+:\d+) (\S+) (\d{4}) (start|end) (\w+)(.*)$", re.M
)


def seconds(log):
    if not log.is_file():
        return None, "no log"
    text = log.read_text(errors="replace")
    if "finished: ok" not in text:
        return None, "no success marker"
    rec = TIMESTAMP.findall(text)
    if [(op, step) for _, _, _, op, step, _ in rec] != [
        (op, step) for step in STEPS for op in ("start", "end")
    ]:
        return None, "missing, repeated or unexpected step"
    if len({x[1] for x in rec}) != 1 or any("exit code 0," not in x[-1] for x in rec[1::2]):
        return None, "clock zone changed or a step failed"
    when = [dt.datetime.strptime(x[0] + " " + x[2], "%b %d %H:%M:%S %Y") for x in rec]
    if when != sorted(when):
        return None, "non-monotonic timestamps"
    sec = [int((b - a).total_seconds()) for a, b in zip(when[::2], when[1::2])]
    return (sum(sec[:5]), sec[5], sec[6]), None


def audit(state):
    tag = "261117_UpsilonToMuMu_" + state
    run = PROD / "runs" / tag
    (jdl,) = run.glob("submit_*.jdl")
    assert re.search(r"^request_cpus\s*=\s*1\s*$", jdl.read_text(), re.M)
    (items,) = run.glob("items_*.txt")
    jobs = {int(job): folder for job, folder in map(str.split, items.read_text().splitlines())}
    events = {}
    uploaded = 0
    for path in sorted((CEPH / tag / "results/mini_merged").glob("*/mini*.json")):
        manifest = json.loads(path.read_text())
        assert sum(x["events"] for x in manifest["inputs"]) == manifest["events"], path
        assert manifest["uploaded"]["t2"].endswith("/" + path.stem + ".root"), path
        uploaded += 1
        for x in manifest["inputs"]:
            assert x["events"] > 0 and x["job"] not in events, path
            events[x["job"]] = x["events"]
    assert jobs.keys() == events.keys() and jobs, tag
    total = sum(events.values())
    counts = Counter()
    matched = 0
    sums = [0, 0, 0]
    for job, folder in jobs.items():
        sec, reason = seconds(run / "logs" / folder / f"job_{job}.out")
        if reason:
            counts[reason] += 1
            continue
        matched += events[job]
        sums = [a + b for a, b in zip(sums, sec)]
    print(tag, "excluded", dict(counts), file=sys.stderr)
    assert matched > 0
    row = dict(tag=tag, merged_files=uploaded, jobs=len(jobs), events=total,
               timed_jobs=len(jobs) - sum(counts.values()), timed_events=matched)
    for label, value in zip(("through_aodsim", "old_mini", "old_wmassnano"), sums):
        row[label + "_timed_slot_s"] = value
        row[label + "_slot_s_per_event"] = round(value / matched, 6)
        row[label + "_estimated_slot_h"] = round(value / matched * total / 3600, 2)
    return row


if __name__ == "__main__":
    for i in (1, 2, 3):
        row = audit(f"Y{i}S")
        if i == 1:
            writer = csv.DictWriter(sys.stdout, fieldnames=row, lineterminator="\n")
            writer.writeheader()
        writer.writerow(row)
        sys.stdout.flush()
