"""Run a bounded subset of the documented scan-map array on a compute node."""
import argparse
import os
import subprocess
import sys
from concurrent.futures import ThreadPoolExecutor
from pathlib import Path

work = Path(__file__).resolve().parent
repo = work.parents[1]
os.chdir(repo)
rows = [row.split() for row in (work / "shards.tsv").read_text().splitlines()]
runner = repo / "scripts/studies/quarkonia/run_upsilon_background_scan.sh"
fit = work.parent / "prefire_lumi"

def run(i):
    sample, shard, count = rows[i]
    if args.stage == "scan":
        complete = work / "dyraw_alca" / f"{sample}_{int(shard):03}of{int(count):03}.root"
        if complete.exists(): return
        step = "scan-map"
    else:
        if int(shard): return
        complete = fit / f"fill_{sample}.hdf5"
        if complete.exists(): return
        step = "normalize-vp" if sample.startswith("dy") else "normalize"
    env = {**os.environ, "SLURM_ARRAY_TASK_ID": str(i), "SLURM_CPUS_PER_TASK": "2",
           "OPENBLAS_NUM_THREADS": "1", "OMP_NUM_THREADS": "1", "PYTHONPATH": f"{repo}:{repo}/wums:{repo}/narf"}
    log = work / "logs" / f"{args.stage}_{sample}_{shard}.log"
    with log.open("w") as out:
        subprocess.run(["bash", str(runner), step, str(work)], env=env, stdout=out, stderr=subprocess.STDOUT, check=True)
        if args.stage == "fill":
            subprocess.run([sys.executable, "scripts/studies/quarkonia/build_upsilon_barrel.py",
                            "fill", str(work), str(fit), "--refined", "--photon-complements", "--sample", sample],
                            env=env, stdout=out, stderr=subprocess.STDOUT, check=True)
    print(args.stage, i, sample, flush=True)

p = argparse.ArgumentParser()
p.add_argument("stage",choices=["scan","fill"])
p.add_argument("--workers",type=int,required=True)
args = p.parse_args()
with ThreadPoolExecutor(args.workers) as pool:
    list(pool.map(run, range(len(rows))))
