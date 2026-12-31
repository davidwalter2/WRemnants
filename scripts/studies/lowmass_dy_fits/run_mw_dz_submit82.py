#!/usr/bin/env python3
"""Launch the five few-file mw dz groups on measured available submit82 CPUs."""
import argparse
from concurrent.futures import ThreadPoolExecutor
import os
from pathlib import Path
from queue import Empty, Queue
import socket
import subprocess

from run_z_companion_submit82 import STUDY, sample_idle


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("out", type=Path)
    parser.add_argument("--exclude-cpus", default="")
    parser.add_argument("--groups", nargs="+", type=int, choices=range(5), default=range(5))
    args = parser.parse_args()
    if socket.gethostname().split(".")[0] != "submit82":
        raise RuntimeError("This launcher requires submit82.")
    idle = sample_idle()
    for cpuid in args.exclude_cpus.split(","):
        if cpuid:
            idle.pop(int(cpuid), None)
    cpus = sorted(idle, key=idle.get, reverse=True)
    threads = 4
    mem = int(Path("/proc/meminfo").read_text().split("MemAvailable:")[1].split()[0])/1024**2
    lanes = min(len(args.groups), int(sum(idle.values())*.7//threads), int((mem-64)//72))
    print(f"{sum(idle.values()):.1f} idle CPUs, {mem:.1f} GiB available, {lanes} concurrent groups", flush=True)
    if lanes < 1:
        raise RuntimeError("Insufficient available resources")
    jobs = Queue()
    for group in args.groups:
        if list(args.out.glob(f"*companion_{group}.hdf5")):
            raise FileExistsError(f"Output exists for group {group}")
        jobs.put(group)

    def run_lane(lane):
        cores = cpus[lane*threads:(lane+1)*threads]
        print(f"lane {lane}, cpu affinity {cores}", flush=True)
        while True:
            try:
                group = jobs.get_nowait()
            except Empty:
                return
            env = os.environ | {"MW_COMPANION_OUTDIR": str(args.out),
                                "MW_COMPANION_RUNNER": "run_companion_dz.py",
                                "SLURM_CPUS_PER_TASK": str(threads), "SLURM_ARRAY_TASK_ID": str(group)}
            with (args.out/"logs"/f"group_{group}.log").open("w") as stream:
                subprocess.run(["taskset", "-c", ",".join(map(str, cores)), "nice", "-n", "14",
                                "bash", str(STUDY/"companion_scan.sbatch")],
                               env=env, stdout=stream, stderr=subprocess.STDOUT, check=True)
            print(f"group {group} complete", flush=True)

    with ThreadPoolExecutor(lanes) as pool:
        list(pool.map(run_lane, range(lanes)))


if __name__ == "__main__":
    main()
