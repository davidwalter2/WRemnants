#!/usr/bin/env python3
"""Run selected MiniAOD requests on a compute host, with at most two readers."""
import argparse
from concurrent.futures import ThreadPoolExecutor
import json
import os
from pathlib import Path
import subprocess
import time


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("candidates", type=Path)
    parser.add_argument("--workers", type=int, default=2, choices=(1, 2))
    parser.add_argument("--output-tag", help="Keep prior results and write a tagged manifest/result set")
    args = parser.parse_args()
    manifest = json.loads(args.candidates.read_text())
    if args.output_tag:
        for group in manifest["groups"]:
            result = Path(group["results"])
            group["results"] = str(result.with_name(result.stem + "_" + args.output_tag + result.suffix))
        args.candidates = args.candidates.with_name(args.candidates.stem + "_" + args.output_tag + ".json")
        args.candidates.write_text(json.dumps(manifest, indent=2) + "\n")
    wrapper = Path(__file__).with_name("run_mini_event_probe.sh")
    env = dict(os.environ, XRD_REQUESTTIMEOUT="20", XRD_CONNECTIONWINDOW="10",
               XRD_STREAMTIMEOUT="20", OMP_NUM_THREADS="1", OPENBLAS_NUM_THREADS="1")

    def run(group):
        started = time.time()
        log = Path(group["results"]).with_suffix(".log")
        command = ["bash", str(wrapper), "--input", group["url"],
                   "--requests", group["requests"], "--output", group["results"],
                   "--radius", "0.3"]
        with log.open("w") as output:
            try:
                completed = subprocess.run(command, stdout=output, stderr=subprocess.STDOUT,
                                           env=env, timeout=180)
                status = completed.returncode
            except subprocess.TimeoutExpired:
                status = 124
        result = dict(group, returncode=status, seconds=time.time() - started, log=str(log))
        print(json.dumps(result), flush=True)
        return result

    with ThreadPoolExecutor(max_workers=args.workers) as workers:
        statuses = list(workers.map(run, manifest["groups"]))
    status_name = "batch_status" + ("_" + args.output_tag if args.output_tag else "") + ".json"
    args.candidates.with_name(status_name).write_text(json.dumps(statuses, indent=2) + "\n")
    raise SystemExit(0 if all(row["returncode"] == 0 for row in statuses) else 2)


if __name__ == "__main__":
    main()
