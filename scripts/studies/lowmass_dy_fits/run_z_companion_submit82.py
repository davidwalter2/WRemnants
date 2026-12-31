#!/usr/bin/env python3
"""Run a frozen Z-veto shard range on submit82 with measured idle resources."""
import argparse
import os
from pathlib import Path
from queue import Empty, Queue
import re
import socket
import subprocess
import time
from concurrent.futures import ThreadPoolExecutor

STUDY = Path(__file__).resolve().parent
REPO = STUDY.parents[2]
RECOIL = Path("/work/submit/david_w/RecoilCalibration/data/highPU_DeepMETPVRobust_v4_dilepton_wide/model_mc_data.tflite")


def sample_idle():
    def cpu_times():
        times = {}
        allowed = os.sched_getaffinity(0)
        for line in Path("/proc/stat").read_text().splitlines():
            key, *numbers = line.split()
            if key.startswith("cpu") and key[3:].isdigit() and int(key[3:]) in allowed:
                ticks = list(map(int, numbers[:8]))
                times[int(key[3:])] = (sum(ticks), ticks[3])
        return times

    before = cpu_times()
    time.sleep(4)
    after = cpu_times()
    return {cpu: (after[cpu][1] - before[cpu][1]) / max(1, after[cpu][0] - before[cpu][0])
            for cpu in before}


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("directory", type=Path)
    parser.add_argument("--first", type=int, required=True)
    parser.add_argument("--last", type=int, required=True)
    parser.add_argument("--max-workers", type=int, default=8)
    parser.add_argument("--threads", type=int, default=10)
    parser.add_argument("--log-label", default="submit82")
    parser.add_argument("--max-companion-dz", type=float, help="Pass a fixed track |Δdz| cut [cm] to mz_dilepton")
    parser.add_argument("--exclude-dispatch", type=Path, action="append", default=[],
                        help="Reserve CPUs already assigned by this dispatcher")
    args = parser.parse_args()
    if socket.gethostname().split(".")[0] != "submit82":
        raise SystemExit("This launcher requires submit82")
    out = args.directory.resolve()
    jobs = list(range(args.first, args.last+1))
    if not all((out/"manifests"/f"{n:03}.json").is_file() for n in jobs):
        raise ValueError("Missing shard manifests")
    if any(list(out.glob(f"*shard_{n:03}.hdf5")) for n in jobs):
        raise ValueError("One or more requested shard outputs already exist")

    idle = sample_idle()
    for dispatch in args.exclude_dispatch:
        masks = re.findall(r"cpu affinity \[([0-9, ]+)\]",dispatch.read_text())
        if not masks:
            raise ValueError("Could not read preceding dispatcher CPU affinities")
        for mask in masks:
            for cpu in map(int,mask.split(",")):
                idle.pop(cpu,None)
    ranked = sorted(idle, key=idle.get, reverse=True)
    memory = int(Path("/proc/meminfo").read_text().split("MemAvailable:")[1].split()[0])/1024**2
    # Allow other jobs to burst, and allow up to 48 GiB for a multithreaded
    # correction graph while retaining 64 GiB of uncommitted memory.
    lanes = min(args.max_workers, len(jobs), int(.7*sum(idle.values()) // args.threads),
                int((memory-64) // 48))
    print("Available idle logical cores, RAM GiB, lanes, threads:", round(sum(idle.values()),1),
          round(memory,1), lanes, args.threads, flush=True)
    if lanes < 1:
        raise RuntimeError("Insufficient measured resources")
    remaining = Queue()
    for n in jobs:
        remaining.put(n)

    def run_lane(i):
        cpus = ranked[i*args.threads:(i+1)*args.threads]
        print(f"lane {i}, cpu affinity {cpus}", flush=True)
        while True:
            try:
                n = remaining.get_nowait()
            except Empty:
                return
            env = os.environ | {"SLURM_ARRAY_TASK_ID": str(n), "SLURM_CPUS_PER_TASK": str(args.threads),
                                "Z_COMPANION_OUTDIR": str(out)}
            cmd = ["taskset", "-c", ",".join(map(str,cpus)), "nice", "-n", "14", "bash",
                   str(STUDY/"z_companion.sbatch"), "--recoilModel", str(RECOIL)]
            if args.max_companion_dz is not None:
                cmd += ["--zCompanionMaxDz", str(args.max_companion_dz)]
            logfile = out / "logs" / f"{args.log_label}_{n:03}.log"
            print(f"start {n}, {time.ctime()}", flush=True)
            with logfile.open("w") as stream:
                task = subprocess.run(cmd, cwd=REPO, env=env, stdout=stream, stderr=subprocess.STDOUT)
            print(f"exit {n}, status {task.returncode}, {time.ctime()}", flush=True)
            if task.returncode:
                raise RuntimeError(f"Failed shard {n}; see {logfile}")

    with ThreadPoolExecutor(lanes) as workers:
        list(workers.map(run_lane, range(lanes)))


if __name__ == "__main__":
    main()
