"""Read the December 21 paired fit memory logs in the pinned Rabbit environment."""
import csv
import json
import sys
from pathlib import Path

import numpy as np

from compare_update import LABELS, ROOT, read, table

MODES = ("memory/tf", "memoryGrowth/tf", "memory/jax")


def measurements(key):
    results = []
    ref = None
    for mode in MODES:
        folder = ROOT/mode/key
        stats = json.loads((folder/'memory.json').read_text())
        assert stats['samples'] > 10
        times, gpu = np.loadtxt(folder/'vram.csv', delimiter=',', skiprows=1, unpack=True)
        assert gpu.max() == stats['peak_GPU_MiB'] and len(gpu)==stats['samples']
        if mode == "memoryGrowth/tf":
            assert 'TF_FORCE_GPU_ALLOW_GROWTH environment variable is set' in (folder/'run.log').read_text()
        failed = stats['exit'] != 0
        if failed:
            assert key == 'bbfull_7' and mode == 'memoryGrowth/tf'
            assert 'ran out of memory trying to allocate 10.77GiB' in (folder/'run.log').read_text()
        else:
            fit = read(folder, mode == 'memory/jax')
            assert fit['status'] in (None,(0,3)) and abs(fit['edm']) < 1e-6
            if ref is None:
                ref = fit
            assert abs(fit['mass']-ref['mass']) < 1e-4 and abs(fit['sigma']-ref['sigma']) < 1e-4
        results.append(dict(selection=LABELS[key],mode=mode,GPU_MiB=int(gpu.max()),
                        RSS_KiB=stats['peak_RSS_KiB'],samples=len(times),
                        median_interval_ms=round(1000*np.median(np.diff(times)),2),
                        max_interval_ms=round(1000*np.max(np.diff(times)),2),
                        exit_code=stats['exit'],fit_EDM='' if failed else fit['edm'],wall_seconds=round(stats['wall_seconds'],2)))
    return results


def build(dest, keys):
    dest.mkdir(parents=True, exist_ok=True)
    records, rows, host = [], [], []
    for key in keys:
        data = measurements(key)
        records.extend(data)
        v = [x['GPU_MiB']/1024 for x in data]
        reduction = "—" if data[1]["exit_code"] else f"{100*(1-v[2]/v[1]):.0f}%"
        rows.append([LABELS[key],*[f"{x:.2f}" + (" (OOM)" if d["exit_code"] else "") for x,d in zip(v,data)],reduction])
        host.append([LABELS[key],*(f"{x['RSS_KiB']/1024**2:.2f}" + (" (OOM)" if x["exit_code"] else "") for x in data)])
    with (dest/'memory.csv').open('w') as stream:
        writer = csv.DictWriter(stream,fieldnames=records[0].keys())
        writer.writeheader()
        writer.writerows(records)
    headings = ['Fit','TF default','TF growth','JAX']
    doc = f"""<!doctype html><html lang="en"><meta charset="utf-8"><title>Rabbit memory comparison</title>
<style>body{{font:16px/1.55 system-ui;margin:3em auto;max-width:1020px;padding:0 1em;color:#18334b}}
p{{max-width:94ch}}div{{overflow:auto}}table{{border-collapse:collapse;font-size:15px;font-variant-numeric:tabular-nums}}
th{{background:#153c54;color:white}}td,th{{text-align:right;border-bottom:1px solid #ccd8de;padding:.6em .9em}}
tr:nth-child(even){{background:#eff6f8}}th:first-child,td:first-child{{text-align:left}}a{{color:#00658a}}code{{overflow-wrap:anywhere}}</style>
<h1>W mass · Rabbit memory comparison</h1>
<p>21 December 2026 · Tesla V100 32 GB · TensorFlow Rabbit c4a2b2e8 · JAX cabefbe · <a href="memory.csv">Download measurements</a></p>
<h2>Peak GPU memory per process in GiB</h2>
{table(headings+['JAX reduction vs TF growth'],rows)}
<p>Default TensorFlow reserves most of the GPU on startup. The second TensorFlow run set
<code>TF_FORCE_GPU_ALLOW_GROWTH=true</code> so its allocator could request memory as needed.
The updated JAX setup disables preallocation by default. These process footprints include
allocator pools, the CUDA context and temporary allocations. They do not measure the minimum GPU capacity required.</p>
<p>OOM marks the failed ABCD control. TensorFlow requested 10.77 GiB in a single allocation. Its allocator reported
a 24.00 GiB pool, 17.24 GiB in use and 6.40 GiB of additional growth available. The peaks shown for this run only cover the period up to failure.</p>
<h2>Peak host RAM per fit process in GiB</h2>
{table(headings,host)}
<p>Peak resident set size comes from Linux resource accounting for the fitter. The GPU and host peaks may occur at different times.</p>
<h2>Method</h2><p>Each fit ran once per setting. We used the same input and arguments within each row,
including global impacts and the original covariance choices. JAX used the populated compilation cache
and standalone writer. All successful fits had absolute EDM below 10⁻⁶ and agreed with the default
TensorFlow fitted mass and uncertainty within 0.0001 MeV.</p>
<p>We sampled nvidia-smi for the fitter PID every 100 ms. Short spikes can fall between samples.
The CSV includes the measured sampling intervals. SR runs and the default TensorFlow ABCD fit
used Slurm on submit77. The TensorFlow growth and JAX ABCD checks used separate V100s on submit76.</p>
<p>WRemnants scripts in <code>scripts/studies/low_mass_veto_fits/</code> include replay_update.sh, monitor_fit.py
and compare_memory.py. Fit commands, vram.csv traces and memory.json files are under
<code>{ROOT}/memory/</code> and <code>{ROOT}/memoryGrowth/</code>.</p></html>"""
    (dest/'report.html').write_text(doc)


if __name__=='__main__':
    build(Path(sys.argv[1]),sys.argv[2:] or LABELS)
