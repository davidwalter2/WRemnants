"""Run two observed Rabbit fits, changing only the treatment of MC statistics."""
import concurrent.futures
import os
from pathlib import Path
import shlex
import socket
import subprocess
import time

root = Path(__file__).resolve().parents[3]
out = Path(__file__).resolve().parent
image = "/cvmfs/unpacked.cern.ch/gitlab-registry.cern.ch/bendavid/cmswmassdocker/wmassdevrolling:latest"
card = out.parent / "upsilon_masked.hdf5"
if socket.gethostname().split(".")[0] != "submit82":
    raise RuntimeError("Run on submit82 after checking load")

def cpu_times():
    return {
        int(x[0][3:]): (sum(map(int, x[1:9])), int(x[4]) + int(x[5]))
        for line in Path("/proc/stat").read_text().splitlines()
        if (x := line.split()) and x[0].startswith("cpu") and x[0][3:].isdigit()
        and int(x[0][3:]) in os.sched_getaffinity(0)
    }

first = cpu_times()
time.sleep(2)
last = cpu_times()
chosen = []
cores = set()
for cpu in sorted(last, key=lambda i: -(last[i][1]-first[i][1])/max(1,last[i][0]-first[i][0])):
    topo = Path(f"/sys/devices/system/cpu/cpu{cpu}/topology")
    siblings = tuple(map(int, (topo / "thread_siblings_list").read_text().strip().split(",")))
    if siblings in cores or any(last[i][1]-first[i][1] < 0.90*(last[i][0]-first[i][0]) for i in siblings if i in last):
        continue
    chosen.append(cpu)
    cores.add(siblings)
    if len(chosen) == 48:
        break
if len(chosen)<48:
    raise RuntimeError("Fewer than 48 genuinely idle physical cores")

def fit(mode, cpu_ids):
    label = mode + "_normal"
    log = out / f"{label}.log"
    settings = {
        "CUDA_VISIBLE_DEVICES": "", "PYTHONDONTWRITEBYTECODE": "1",
        "OMP_NUM_THREADS": "24", "OPENBLAS_NUM_THREADS": "24", "MKL_NUM_THREADS": "24",
        "TF_NUM_INTRAOP_THREADS": "24", "TF_NUM_INTEROP_THREADS": "1",
        "PYTHONPATH": ":".join(str(root / d) for d in ("rabbit","wums","narf",".")),
    }
    command = ["taskset", "-c", ",".join(map(str,cpu_ids)), "nice", "-n", "10",
               "singularity", "exec", "--bind", "/tmp,/run,/work/submit,/home/submit,/scratch/submit,/ceph/submit,/cvmfs",
               image, "python", "-u", str(root / "rabbit/bin/rabbit_fit.py"),
               str(card), "-o", str(out), "-t", "0", "--postfix", label, "--unblind",
               "--precondition", "--preconditionBlocks", "none", "--minimizerMethod", "trust-exact",
               "--covMode", "fisher", "--hvpBatch", "8", "--minimizerGtol", "1e-5",
               "--noChi2", "--binByBinStatMode", mode, "--binByBinStatType",
               "normal-multiplicative", "-v", "3"]
    env = {**os.environ, **{"APPTAINERENV_"+k: v for k,v in settings.items()}}
    with log.open("x", buffering=1) as stream:
        print(shlex.join(command), file=stream)
        subprocess.run(command, env=env, cwd=root, stdout=stream, stderr=subprocess.STDOUT, check=True)

with concurrent.futures.ThreadPoolExecutor(max_workers=2) as pool:
    jobs = [pool.submit(fit, name, chosen[i*24:(i+1)*24]) for i,name in enumerate(("full","lite"))]
    for f in concurrent.futures.as_completed(jobs):
        f.result()
