from concurrent.futures import ThreadPoolExecutor
from itertools import zip_longest
from pathlib import Path
import os,subprocess
wd=Path(".upsilon_barrel/dy_unfolded")
base=Path(".upsilon_barrel/prefire_bkg")
tasks=[k for pair in zip_longest(sorted(base.glob("dy2to10_*of*.root")),sorted(base.glob("dy10to50_*of*.root"))) for k in pair if k]
def run(p):
    if (wd/"truth"/f"{p.stem}.json").exists():return
    with (wd/"logs"/f"{p.stem}.log").open("w") as log:
        subprocess.run(["bash","scripts/studies/quarkonia/run_upsilon_dy_truth.sh",p.name],stdout=log,stderr=subprocess.STDOUT,check=True,env={**os.environ,"SLURM_CPUS_PER_TASK":"6"})
with ThreadPoolExecutor(max_workers=24) as ex:
    list(ex.map(run,tasks))
