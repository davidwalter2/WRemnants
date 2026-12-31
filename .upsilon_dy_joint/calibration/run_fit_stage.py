"""Run one validated observed/Asimov fit or card preparation on idle submit82 cores."""
import fcntl
import os
from pathlib import Path
import socket
import subprocess
import sys
import time

if socket.gethostname().split(".")[0] != "submit82":
    raise SystemExit("This launcher targets submit82")
fitdir, stage = sys.argv[1:3]
fitdir = Path(fitdir)
source = sys.argv[3] if stage in ("prepare", "diagnose") else None
repo = Path(__file__).resolve().parents[2]
os.chdir(repo)
affinity = os.sched_getaffinity(0)
def snap():
    return {int(r[0][3:]): (sum(map(int,r[1:9])),int(r[4])+int(r[5]))
            for l in Path("/proc/stat").read_text().splitlines() if (r:=l.split())
            and r[0].startswith("cpu") and r[0][3:].isdigit() and int(r[0][3:]) in affinity}
a=snap()
time.sleep(2)
b=snap()
idle={i:(b[i][1]-a[i][1])/max(1,b[i][0]-a[i][0]) for i in b}
mem=int([l for l in Path("/proc/meminfo").read_text().splitlines() if l.startswith("MemAvailable")][0].split()[1])
print("load",os.getloadavg(),"free GiB",round(mem/1024**2),"logical",len(affinity),flush=True)
if mem < 80 * 1024**2:
    raise RuntimeError("Too little free memory")
n=8 if stage in ("build", "prepare", "diagnose") else 24
lockdir=Path("/tmp")/f"upsilon-calibration-cores-{os.getuid()}"
lockdir.mkdir(exist_ok=True,mode=0o700)
claimed=[]
handles=[]
for i in sorted(idle,key=idle.get,reverse=True):
    topo=Path(f"/sys/devices/system/cpu/cpu{i}/topology")
    sib=tuple(map(int,(topo/"thread_siblings_list").read_text().strip().split(",")))
    if any(idle.get(h,0)<.90 for h in sib):
        continue
    f=(lockdir/str(min(sib))).open("a")
    try:
        fcntl.flock(f,fcntl.LOCK_EX|fcntl.LOCK_NB)
    except BlockingIOError:
        f.close()
        continue
    handles.append(f)
    claimed.append(i)
    if len(claimed)==n: break
if len(claimed)<n:
    raise RuntimeError(f"Only {len(claimed)} idle physical cores")
os.sched_setaffinity(0,set(claimed))
print("pinned cores",claimed,"stage",stage,fitdir,flush=True)
image="/cvmfs/unpacked.cern.ch/gitlab-registry.cern.ch/bendavid/cmswmassdocker/wmassdevrolling:latest"
env=os.environ.copy()
env.update(RABBIT_CPU_THREADS=str(n),APPTAINER_BIND="/tmp,/run,/home/submit,/work/submit,/scratch/submit,/ceph/submit,/cvmfs")
for name in ("OPENBLAS_NUM_THREADS","MKL_NUM_THREADS","OMP_NUM_THREADS","TF_NUM_INTRAOP_THREADS"):
    env[name]=env["APPTAINERENV_"+name]=str(n if name!="TF_NUM_INTRAOP_THREADS" or stage!="prepare" else 2)
env.update(APPTAINERENV_TF_NUM_INTEROP_THREADS="1",APPTAINERENV_PYTHONDONTWRITEBYTECODE="1",
           APPTAINERENV_PYTHONPATH=":".join(str(repo/p) for p in ["rabbit","wums","narf",""]))
fitdir.mkdir(parents=True,exist_ok=True)
def call(cmd):
    print("running",cmd,flush=True)
    subprocess.run(cmd,env=env,check=True)
if stage=="diagnose":
    report=Path(sys.argv[4]) if len(sys.argv)>4 else fitdir/"calibration_fit_comparison.json"
    call(["nice","-n","10","singularity","exec",image,"python","-u",
            "scripts/studies/quarkonia/summarize_upsilon_calibration_fit.py",source,str(fitdir),
            str(report),"--evaluate-central"])
elif stage in ("build", "prepare"):
    if stage=="prepare":
        env["PYTHONPATH"]=str(repo)
        call(["nice","-n","10",str(Path.home()/".claude/skills/cms-plots/.venv/bin/python"),
            "scripts/studies/quarkonia/prepare_upsilon_validation_fold.py",source,str(fitdir),
            "--fold-counts",".upsilon_dy_joint/calibration/observed_hash_folds.npy"])
    call(["nice","-n","10","singularity","exec",image,"python","-u",
            "scripts/studies/quarkonia/setup_upsilon_masked_rabbit.py","build",str(fitdir)])
else:
    call(["bash","scripts/studies/quarkonia/fit_upsilon_observed.sh",str(fitdir),"cpu","8","1e-5",stage])
