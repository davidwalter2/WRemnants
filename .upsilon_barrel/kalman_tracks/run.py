from concurrent.futures import ThreadPoolExecutor
from pathlib import Path
import os
import socket
import subprocess

if socket.gethostname().split('.')[0] != "submit82":
    raise RuntimeError("Run this scan on the compute node.")
out = Path(".upsilon_barrel/kalman_tracks")
env = {**os.environ, "APPTAINER_BIND": "/tmp,/run,/home/submit,/work/submit,/scratch/submit,/ceph/submit,/cvmfs"}
for k,v in {"PYTHONPATH": f"{Path.cwd()}:{Path.cwd()}/wums:{Path.cwd()}/narf",
            "PYTHONDONTWRITEBYTECODE": "1", "OPENBLAS_NUM_THREADS":"1","OMP_NUM_THREADS":"1",
            "MKL_NUM_THREADS":"1","CUDA_VISIBLE_DEVICES":""}.items():
    env["APPTAINERENV_"+k] = v
def run(task):
    sample,i,n=task
    stem=f"{sample}_{i:03d}of{n:03d}"
    if (out/(stem+".root")).exists():
        return
    args=["nice","-n","14","singularity","exec","/cvmfs/unpacked.cern.ch/gitlab-registry.cern.ch/bendavid/cmswmassdocker/wmassdevrolling:latest",
          "python3","-u","scripts/histmakers/upsilon_unfolding.py",sample,str(out),"--store-track-response",
          "--shard",str(i),"--shards",str(n),"--threads","2"]
    if sample != "data": args.append("--muon-prefiring-map")
    with (out/"logs"/(stem+".log")).open("w") as f:
        subprocess.run(args, env=env, stdout=f,stderr=subprocess.STDOUT,check=True)
tasks=[(s,i,n) for s,n in (("data",3),("pt13toInf",20),("pt8to13",6),("pt0to8",2)) for i in range(n)]
with ThreadPoolExecutor(max_workers=3) as pool:
    list(pool.map(run,tasks))
