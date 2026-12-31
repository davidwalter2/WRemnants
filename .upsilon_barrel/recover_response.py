"""One-shot compact-file orchestration on submit82; sources are the repository histmaker."""
import os
import json
import shutil
from pathlib import Path
import subprocess
import sys
from concurrent.futures import ThreadPoolExecutor

os.environ.update(OPENBLAS_NUM_THREADS="1",OMP_NUM_THREADS="1",MKL_NUM_THREADS="1",PYTHONDONTWRITEBYTECODE="1")
sys.path.insert(0,str(Path.cwd()))
from wremnants.upsilon_samples import PB_PER_GEN_WEIGHT

root=Path(".upsilon_barrel")
wd=root/"recover"
shift=wd/"phi_shift"
shift.mkdir(parents=True,exist_ok=True)
logdir=wd/"logs"; logdir.mkdir(exist_ok=True)
source=root/"inputs"
lumi=".upsilon_kalman"
py="/home/submit/david_w/.claude/skills/cms-plots/.venv/bin/python"
script="scripts/studies/quarkonia/build_upsilon_barrel.py"

def run(stage,target,*args):
    cmd=[py,"-u",script,stage,str(source),str(target),"--gen-source",lumi,*args]
    file=logdir/(target.name+"_"+stage+"_"+("_".join(args[-1:]) if args else "all")+".log")
    with file.open("w") as output: subprocess.run(cmd,check=True,stdout=output,stderr=subprocess.STDOUT)

def keep(file):
    dest=wd/file.name
    if not dest.exists(): dest.symlink_to(file.resolve())

for name in ["detector_cells.npz",*[f"training_{s}.hdf5" for s in PB_PER_GEN_WEIGHT]]:
    file=root/name
    if not file.exists(): raise FileNotFoundError(file)
    keep(file)
for tag in ("dy2to10","dy10to50"):
    if not (source/(tag+"_normalization.json")).is_file(): raise ValueError("Need complete normalized DY")
with ThreadPoolExecutor(max_workers=4) as pool:
    list(pool.map(lambda s:run("accumulate",wd,"--sample",s),("dy2to10","dy10to50")))
    list(pool.map(lambda d:run("train",d,"--training-directory",str(wd),"--phi-origin",
                               "0" if d==wd else "0.7853981633974483"),(wd,shift)))
    todo=[(d,s) for s in ("pt13toInf","pt8to13","dy10to50","dy2to10","data","pt0to8") for d in (wd,shift)]
    list(pool.map(lambda pair:run("fill",pair[0],"--sample",pair[1]),todo))
    list(pool.map(lambda d:run("combine",d),(wd,shift)))
for d in (wd,shift):
    r=json.loads((d/"barrel_response.json").read_text())
    if r["data"]!=2297120 or r["old_barrel_data"]!=2296913: raise ValueError("Data closure failed")
    if r["generator_grid_trials"][0]["rank"]!=48: raise ValueError("Barrel response rank failed")
    print(d,r["generator_grid_trials"][0]["condition"],r["generator_grid_trials"][0]["split_fraction"],flush=True)
