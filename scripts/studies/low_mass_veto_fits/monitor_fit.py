"""Record per-process GPU usage and Linux peak RSS for one Rabbit command."""
import json
import os
from pathlib import Path
import resource
import subprocess
import threading
import time


def run(cmd, folder):
    path = Path(folder)
    samples = []
    # Separate the sampling process from the fit and keep its stdout out of run.log.
    smi = subprocess.Popen(['nvidia-smi','--query-compute-apps=pid,used_gpu_memory',
                            '--format=csv,noheader,nounits','--loop-ms=100'],
                           stdout=subprocess.PIPE, text=True)
    start = time.monotonic()
    fit = subprocess.Popen(cmd, stdout=subprocess.PIPE, stderr=subprocess.STDOUT,
                           start_new_session=True)
    def sample():
        for line in smi.stdout:
            fields = line.strip().split(',')
            if fields[0] == str(fit.pid) and fields[1].strip().isdigit():
                samples.append((time.monotonic()-start, int(fields[1])))
    reader = threading.Thread(target=sample, daemon=True)
    reader.start()
    try:
        try:
            output, _ = fit.communicate(timeout=2400)
        except subprocess.TimeoutExpired:
            os.killpg(fit.pid, 9)
            output, _ = fit.communicate()
        rss = resource.getrusage(resource.RUSAGE_CHILDREN).ru_maxrss
        elapsed = time.monotonic()-start
    finally:
        smi.terminate()
        smi.wait()
        reader.join()
    with (path/'vram.csv').open('w') as f:
        f.write('seconds,gpu_MiB\n')
        for t,g in samples:
            f.write(f'{t:.4f},{g}\n')
    stats = dict(pid=fit.pid, exit=fit.returncode, wall_seconds=elapsed,
                 peak_RSS_KiB=rss, peak_GPU_MiB=max((g for _,g in samples),default=0),
                 samples=len(samples))
    (path/'memory.json').write_text(json.dumps(stats,indent=2)+'\n')
    return subprocess.CompletedProcess(cmd,fit.returncode,output)
