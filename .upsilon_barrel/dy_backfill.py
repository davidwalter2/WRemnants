"""Finish pending DY shards on a bounded set of currently idle submit82 CPUs."""
from concurrent.futures import ThreadPoolExecutor
from pathlib import Path
import itertools
import os
import subprocess
import time
import json
import sys

repo=Path('/work/submit/david_w/WRemnants')
out=repo/'.upsilon_barrel/inputs'
staging=repo/'.upsilon_barrel/fallback'
(staging/'dyraw_alca').mkdir(parents=True,exist_ok=True)
def snapshot():
    data={}
    for row in Path('/proc/stat').read_text().splitlines():
        parts=row.split()
        if parts[0].startswith('cpu') and parts[0][3:].isdigit():
            vals=list(map(int,parts[1:9]))
            data[int(parts[0][3:])]=(sum(vals),vals[3])
    return data
start=snapshot()
time.sleep(2)
stop=snapshot()
affinity=os.sched_getaffinity(0)
idle=[c for c in sorted(affinity) if (stop[c][1]-start[c][1]) >= .91*(stop[c][0]-start[c][0])]
if len(idle)<4: raise RuntimeError("No spare CPU group on submit82")
nworkers=min(len(idle)//2,12)
groups=[idle[2*j:2*j+2] for j in range(nworkers)]
print('CPU allocations',groups,flush=True)
manifest=repo/'.upsilon_kalman/dyraw/manifest.json'
files=json.loads(manifest.read_text())['dy10to50']
def work(args):
    group,tasks=args
    for i in tasks:
        shard=i-96
        name=f'dy10to50_{shard:03d}of160.root'
        target=out/'dyraw_alca'/name
        if target.is_file(): continue
        staged=staging/'dyraw_alca'/name
        cmd=['taskset','-c',','.join(map(str,group)),'nice','-n','12','singularity','exec','--bind',
             '/work/submit,/scratch/submit,/home/submit,/cvmfs',
             '/cvmfs/unpacked.cern.ch/gitlab-registry.cern.ch/bendavid/cmswmassdocker/wmassdevrolling:v53',
             'env','PYTHONPATH='+str(repo)+':'+str(repo/'wums'),'OMP_NUM_THREADS=1','OPENBLAS_NUM_THREADS=1',
             'python3','scripts/histmakers/upsilon_dy.py','scan','dy10to50',str(staging),'--manifest',str(manifest),
             '--shard',str(shard),'--shards','160','--threads','2','--barrel-only-absy','1.4']
        if not staged.exists():
            with (staging/f'{i}.log').open('w') as log:
                subprocess.run(cmd,stdout=log,stderr=subprocess.STDOUT,cwd=repo,check=True)
        import uproot
        with uproot.open(staged) as f:
            meta=json.loads(str(f['metadata']))
            if (meta['files']!=files[shard::160] or meta['barrel_only_absy']!=1.4
                    or meta['rows']!=f['Events'].num_entries): raise ValueError(name)
        try: os.link(staged,target)
        except FileExistsError: pass
        print('finished',i,flush=True)
with ThreadPoolExecutor(nworkers) as pool:
    list(pool.map(work,[(g,list(range(195,256))[j::nworkers]) for j,g in enumerate(groups)]))
