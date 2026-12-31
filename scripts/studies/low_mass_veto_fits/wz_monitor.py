"""Run Rabbit in the foreground. Sample the same PID on all visible GPUs."""
import csv
import datetime as dt
import json
import os
from pathlib import Path
import resource
import shlex
import subprocess
import sys
import time

out = Path(sys.argv[1])
cmd = sys.argv[2:]
print(dt.datetime.now(), os.uname().nodename, os.getcwd())
print({k:v for k,v in os.environ.items() if k.startswith(('XLA_', 'JAX_', 'CUDA_VISIBLE_DEVICES'))})
print(shlex.join(cmd), flush=True)
stats = dict(host=os.uname().nodename, devices=os.environ['CUDA_VISIBLE_DEVICES'],
             peak_per_gpu_MiB={}, peak_GPU_MiB=0, samples=0, errors=0)
start = time.monotonic()
fit = subprocess.Popen(cmd)
stats['pid'] = fit.pid
with (out/'vram.csv').open('w') as stream:
    writer = csv.writer(stream)
    writer.writerow(['seconds','gpu_uuid','MiB'])
    while fit.poll() is None:
        try:
            result = subprocess.check_output(['nvidia-smi',
                '--query-compute-apps=pid,gpu_uuid,used_gpu_memory',
                '--format=csv,noheader,nounits'], text=True, timeout=5)
        except (subprocess.SubprocessError, OSError):
            stats['errors'] += 1
        else:
            elapsed = time.monotonic()-start
            total = 0
            for row in csv.reader(result.splitlines(),skipinitialspace=True):
                if len(row)!=3 or row[0]!=str(fit.pid) or not row[2].isdigit():
                    continue
                uuid, mib = row[1], int(row[2])
                writer.writerow([round(elapsed,3),uuid,mib])
                peak = stats['peak_per_gpu_MiB']
                peak[uuid] = max(peak.get(uuid,0),mib)
                total += mib
            stats['peak_GPU_MiB'] = max(stats['peak_GPU_MiB'],total)
            stats['samples'] += int(total>0)
            if stats['samples']%64==0:
                stream.flush()
        try:
            fit.wait(timeout=0.2)
        except subprocess.TimeoutExpired:
            pass
stats.update(exit=fit.returncode,wall_seconds=time.monotonic()-start,
             peak_RSS_KiB=resource.getrusage(resource.RUSAGE_CHILDREN).ru_maxrss)
(out/'memory.json').write_text(json.dumps(stats,indent=2)+'\n')
print(stats)
sys.exit(fit.returncode)
