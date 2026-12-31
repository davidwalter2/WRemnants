from pathlib import Path
import os, subprocess, time, sys
import concurrent.futures
def usage():
    out={}
    for line in Path('/proc/stat').read_text().splitlines():
        k,*v=line.split()
        if not k.startswith('cpu') or not k[3:].isdigit(): continue
        cpu=int(k[3:])
        if cpu not in os.sched_getaffinity(0): continue
        ticks=list(map(int,v))
        out[cpu] = (sum(ticks[:8]), ticks[3]+ticks[4])
    return out
before=usage()
time.sleep(1.5)
after=usage()
ids=sorted(after, key=lambda c: -(after[c][1]-before[c][1])/max(1,after[c][0]-before[c][0]))
chosen=[]; physical=set()
for i in ids:
    topo=Path(f'/sys/devices/system/cpu/cpu{i}/topology')
    core=tuple((topo/k).read_text().strip() for k in ('physical_package_id','core_id'))
    if core in physical: continue
    physical.add(core); chosen.append(i)
    if len(chosen)==48: break
if len(chosen)<48: raise ValueError('Fewer than 48 physical cores available')
fitdir=Path('.upsilon_barrel/dy_unfolded')
def run(mode,ids):
    cpus=','.join(map(str,sorted(ids)))
    print(mode,cpus,flush=True)
    with (fitdir/'logs'/f'{mode}.cpu.log').open('w') as log:
        subprocess.run(['taskset','-c',cpus,'bash','scripts/studies/quarkonia/fit_upsilon_observed.sh',str(fitdir),'cpu','8','1e-5',mode],env={**os.environ,'RABBIT_CPU_THREADS':'24'},stdout=log,stderr=subprocess.STDOUT,check=True)
with concurrent.futures.ThreadPoolExecutor(max_workers=2) as pool:
    jobs=[pool.submit(run,m,chosen[i*24:(i+1)*24]) for i,m in enumerate(('observed','asimov'))]
    for f in concurrent.futures.as_completed(jobs): f.result()
