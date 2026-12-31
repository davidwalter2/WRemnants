#!/usr/bin/env python3
"""Read-only cost accounting of the 261117 private, MuFilterPt20 Upsilon production.

Usage on SubMIT: python3 condor_cost.py > condor_cost.json
Charges the final success once per job, separately reporting Condor totals.
These are full GEN to ordinary WMass Nano costs, not TnP costs.
"""
import argparse
import collections
import datetime
import json
import os
from pathlib import Path
import re
import subprocess


def event_counts(path):
    jobs = {}
    for filename in sorted(path.glob("*/*.json")):
        for entry in json.loads(filename.read_text())["inputs"]:
            job = int(entry["job"])
            assert job not in jobs, f"Duplicate job {job} in MiniAOD manifests"
            jobs[job] = int(entry["events"])
    assert jobs
    return jobs


def remote_cpu(line):
    user, system = re.findall(r"(\d+) (\d+):(\d+):(\d+)", line)
    return sum(factor * int(value)
               for clock in (user, system)
               for factor, value in zip((86400, 3600, 60, 1), clock))


def records(file):
    # Ignore the separate 028 ClassAd snapshots, which duplicate information.
    pattern = (r"^00[0145] [(]|^012 [(]|^[[:space:]]+[(]1[)] Normal termination|"
               r"^[[:space:]]+Usr .* Remote Usage|^[[:space:]]+Time(SlotBusy|Execute) [(]s[)]|"
               r"^[[:space:]]+Cpus +:|^[[:space:]]+.*Disk quota exceeded|^[[:space:]]*\.\.\.$")
    with subprocess.Popen(["grep", "-E", pattern, str(file)], stdout=subprocess.PIPE,
                          text=True, env=dict(os.environ, LC_ALL="C")) as proc:
        block = []
        for raw in proc.stdout:
            line = raw.strip()
            if line == "...":
                if block:
                    yield block
                block = []
            elif line:
                block.append(line)
        assert proc.wait() == 0, file


def process(log, counts):
    procs = collections.defaultdict(collections.Counter)
    for block in records(log):
        header = re.match(r"^(\d+) [(](\d+)\.(\d+)\.(\d+)[)] (.{19}) ", block[0])
        if not header:
            continue
        kind, cluster, job, subproc, timestamp = header.groups()
        key = (int(cluster), int(job), int(subproc))
        node = procs[key]
        node[kind] += 1
        if kind == "001":
            node["last_start"] = datetime.datetime.fromisoformat(timestamp)
        elif kind == "012":
            node["quota"] += int(any("Disk quota exceeded" in line for line in block))
        elif kind in ("004", "005"):
            ok = kind == "005" and any("return value 0)" in line for line in block)
            if ok:
                node["success"] += 1
                node["elapsed_s"] = (datetime.datetime.fromisoformat(timestamp)
                                     - node["last_start"]).total_seconds()
            for line in block[1:]:
                if line.endswith("Run Remote Usage"):
                    node["cpu_s" if ok else "other_cpu_s"] += remote_cpu(line)
                elif ok and line.endswith("Total Remote Usage"):
                    node["condor_total_s"] += remote_cpu(line)
                elif ok and line.startswith("Cpus "):
                    assert int(line.split()[-1]) == 1, line
                    node["one_cpu"] += 1
                elif ok and line.startswith("TimeSlotBusy "):
                    node["slot_s"] += int(line.split(":")[1])
                elif ok and line.startswith("TimeExecute "):
                    node["execute_s"] += int(line.split(":")[1])

    assert len(procs) == len(counts), (log, len(procs), len(counts))
    assert {key[1]+100 for key in procs} == set(counts), "Condor proc + 100 != production job"
    assert all(j["success"] == 1 and j["one_cpu"] == 1 for j in procs.values())
    rows = list(procs.values())
    def total(field):
        return sum(j[field] for j in rows)

    return dict(
        merged_events=sum(counts.values()), successes=total("success"), terminations=total("005"),
        executes=total("001"), evictions=total("004"), holds=total("012"),
        jobs_with_quota_hold=sum(j["quota"]>0 for j in rows),
        successful_cpu_h=total("cpu_s")/3600,
        successful_slot_h=total("slot_s")/3600,
        successful_execute_h=total("execute_s")/3600,
        latest_start_to_finish_h=total("elapsed_s")/3600,
        successful_cpu_s_per_event=round(total("cpu_s")/sum(counts.values()), 4),
        successful_slot_s_per_event=round(total("slot_s")/sum(counts.values()), 4),
        without_slot_time=sum(j["slot_s"]==0 for j in rows),
        condor_total_remote_cpu_h=total("condor_total_s")/3600,
        other_recorded_cpu_h=total("other_cpu_s")/3600,
        jobs_with_multiple_starts=sum(j["001"]>1 for j in rows),
        extra_cpu_single_start_h=sum(j["condor_total_s"] - j["cpu_s"]
                                          for j in rows if j["001"]==1)/3600,
        extra_cpu_quota_hold_h=sum(j["condor_total_s"] - j["cpu_s"]
                                        for j in rows if j["quota"]>0)/3600,
        jobs_total_exceeds_run=sum(j["condor_total_s"] > j["cpu_s"]+5 for j in rows),
        jobs_cpu_exceeds_slot=sum(j["cpu_s"] > j["slot_s"]*1.05 for j in rows),
    )


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--runs", type=Path,
                        default=Path("/work/submit/lavezzo/261117_onia_production/prod/runs"))
    parser.add_argument("--manifests", type=Path,
                        default=Path("/ceph/submit/data/user/d/david_w/MC_Production"))
    args = parser.parse_args()
    data = {}
    for state in ("Y1S", "Y2S", "Y3S"):
        tag = f"261117_UpsilonToMuMu_{state}"
        (log,) = (args.runs / tag).glob("condor_100_*.log")
        counts = event_counts(args.manifests / tag / "results/mini_merged")
        data[state] = process(log, counts)
    data["total"] = {key: sum(d[key] for d in data.values()) for key in data["Y1S"]
                     if not key.endswith("_per_event")}
    for row in data.values():
        for key in row:
            if key.endswith("_h"):
                row[key] = round(row[key], 2)
    print(json.dumps(data, indent=2))


if __name__ == "__main__":
    main()
