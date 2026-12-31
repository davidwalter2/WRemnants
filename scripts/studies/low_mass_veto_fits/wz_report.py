"""Report the matched fits without printing the fitted W mass or private nuisance values."""
import csv
import json
from html import escape
from pathlib import Path
import sys
import h5py
import numpy as np
from rabbit import io_tools
from compare_update import ROOT, POI, table

joint = ROOT/'wz8'
dest = Path(sys.argv[1]) if len(sys.argv)>1 else joint/'report'
dest.mkdir(exist_ok=True,parents=True)


def result(path):
    with h5py.File(path) as f:
        if 'parms' in f['results'] and 'values' in f['results/parms']:
            g = f['results']
            h = g['parms']
            x, v = h['values'][:], h['variances'][:]
            names = list(h['axes_parms'].asstr()[:])
            r = g.attrs
        else:
            r = io_tools.get_fitresult(f)
            h = r['parms'].get()
            names = list(h.axes['parms'])
            x, v = h.values(), h.variances()
        i = names.index(POI)
        assert np.isfinite(x).all() and np.isfinite(v).all() and (v>0).all()
        info = dict(mass=100*x[i], sigma=100*np.sqrt(v[i]), edm=float(r['edmval']),
                    nll=float(r['nllvalreduced']), npar=len(x),
                    status=r.get('status'), covstatus=r.get('covstatus'))
        assert np.isfinite([info[k] for k in ['nll','edm','sigma']]).all()
        return info


def trace(folder, stats):
    peaks, totals = {}, {}
    with (folder/'vram.csv').open() as f:
        for row in csv.DictReader(f):
            dev = row.get('gpu_uuid','single')
            t = float(row['seconds'])
            n = int(row.get('MiB') or row['gpu_MiB'])
            peaks[dev] = max(peaks.get(dev,0),n)
            totals[t] = totals.get(t,0)+n
    assert len(totals)>10 and max(totals.values()) == stats['peak_GPU_MiB']
    if 'peak_per_gpu_MiB' in stats:
        assert stats['peak_per_gpu_MiB'] == peaks
    return list(peaks.values()),float(np.median(np.diff(list(totals))))


def duration(seconds):
    m,s = divmod(round(seconds),60)
    h,m = divmod(m,60)
    return f'{h}:{m:02d}:{s:02d}'


def paired_parameters(folder):
    with h5py.File(folder/'fitresults.hdf5') as f:
        h = io_tools.get_fitresult(f)['parms'].get()
        names = list(h.axes['parms'])
        assert len(set(names)) == len(names) == 6885
        order = np.argsort(names)
        return sorted(names), h.values()[order], np.sqrt(h.variances()[order])


rows, checks, records = [], [], []
parameter_checks = []


def measure(key,label,gpu,tf,jax,reference=None):
    fits = {}
    for engine,folder in [('TensorFlow',tf),('JAX' if key.startswith('abcd') else 'JAX + plugin',jax)]:
        if folder is None or not (folder/'memory.json').exists():
            continue
        stats = json.loads((folder/'memory.json').read_text())
        if stats['exit'] != 0:
            print('failed',folder,stats['exit'])
            continue
        fit = result(folder/'fitresults.hdf5')
        peaks, interval = trace(folder,stats)
        tag = key + ('_tf' if engine == 'TensorFlow' else '_jax')
        fields = dict(case=label, engine=engine, device=gpu, devices=len(peaks),
                      host=stats.get('host', (folder/'run.log').read_text(errors='replace').splitlines()[0].split()[2]),
                      wall_seconds=stats['wall_seconds'], GPU_total_MiB=stats['peak_GPU_MiB'],
                      GPU_each_MiB=' + '.join(map(str,peaks)), host_RSS_KiB=stats['peak_RSS_KiB'],
                      parameters=fit['npar'], edm=fit['edm'], sigma_MeV=fit['sigma'],
                      sample_interval_ms=round(1000*interval,2), samples=stats['samples'],
                      log=tag+'.log')
        records.append(fields)
        # Only the invocation and the measured resources go to the public directory.
        invocation = (folder/'run.log').read_text(errors='replace').splitlines()
        command = next(s for s in invocation if s.startswith(('rabbit_fit.py ','bash /','python3 bin/rabbit_fit.py ')))
        masks = [line[line.index('W/Z mask '):].split('\x1b')[0] for line in invocation if 'W/Z mask ' in line]
        if folder.name.startswith('tf_fold_h200'):
            ref = json.loads((joint/'masks.json').read_text())
            assert masks == [f"W/Z mask {key} SHA256 {ref[key]['sha256']}" for key in ('low_kstat','share_logk')]
        (dest/fields['log']).write_text('\n'.join(invocation[:invocation.index(command)+1])+
            '\n'+''.join(line+'\n' for line in masks)+json.dumps(stats,indent=2)+'\n')
        rows.append([label,engine,f'{len(peaks)} × {gpu}', duration(stats['wall_seconds']),
                     f"{stats['peak_GPU_MiB']/1024:.2f}",f"{stats['peak_RSS_KiB']/2**20:.2f}",
                     f"{fit['edm']:.2g}",f"{fit['sigma']:.6f}"])
        fits[engine] = fit,stats
        print(tag, {k:v for k,v in fit.items() if k!='mass'}, fields['wall_seconds'], peaks)
    if len(fits)==2:
        (a,sa),(b,sb) = fits.values()
        assert a['npar']==b['npar']
        if key.startswith(('plain_', 'fold_')):
            n,x,s = paired_parameters(tf)
            m,y,t = paired_parameters(jax)
            assert n == m
            parameter_checks.append([label,gpu,len(n),f'{np.max(np.abs(x-y)/s):.3g}',
                                     f'{np.max(np.abs(t/s-1)):.3g}'])
        checks.append([label,gpu,f"{sa['wall_seconds']/sb['wall_seconds']:.2f}×",
                       f"{abs(a['mass']-b['mass']):.3g}",f"{abs(a['sigma']-b['sigma']):.3g}",
                       f"{abs(a['nll']-b['nll']):.3g}"])
    if reference:
        prev = result(reference)
        for engine,(fit,_) in fits.items():
            print('vs prior',key,engine,{k:fit[k]-prev[k] for k in ['mass','sigma','nll']})


tf_repeat = joint/'tf_fold_h200_same'
repeated = ((tf_repeat/'memory.json').exists() and
            json.loads((tf_repeat/'memory.json').read_text())['exit']==0)
measure('abcd','W ABCD · debiased','V100',ROOT/'memoryABCD/tf/7',ROOT/'memoryABCD/jax/7')
measure('abcd_h200','W ABCD · debiased','H200',joint/'tf_abcd_h200',joint/'jax_abcd_h200')
for gpu in ['V100','H200']:
    for mode,title in [('plain','ordinary'),('fold','debiased')]:
        tag = f'{mode}_{gpu.lower()}'
        tf_dir = tf_repeat if tag=='fold_h200' and repeated else joint/f'tf_{tag}'
        measure(tag,'W/Z · paired '+title,gpu,tf_dir,joint/f'jax_{tag}')
main_count = len(rows)
measure('abcd_warm','W ABCD · debiased, cached','V100',None,ROOT/'memoryABCDWarm/jax/7')
warm = result(ROOT/'memoryABCDWarm/jax/7/fitresults.hdf5')
cold = result(ROOT/'memoryABCD/jax/7/fitresults.hdf5')
assert max(abs(warm[k]-cold[k]) for k in ('mass','sigma')) < 1e-4
old = Path('/ceph/submit/data/user/d/david_w/WMassAnalysis/rabbit_results/261214_inSitu_topTheorySysts_WZ/Combination_ZMassDileptonWMass')/'fitresults_topSysts_withTopNorm_exact.hdf5'
measure('wz_original','W/Z · Dec 14 ordinary','V100',joint/'tf_single75',joint/'jax_original',old)
measure('wz_reference_h200','W/Z · Dec 14 ordinary','H200',joint/'tf_reference_h200',joint/'jax_reference_h200',old)

overhead = []
for a in records:
    if a['case'] != 'W/Z · paired ordinary':
        continue
    for b in records:
        if b['case'] != 'W/Z · paired debiased' or (a['engine'],a['device']) != (b['engine'],b['device']):
            continue
        assert a['parameters'] == b['parameters'] == 6885
        overhead.append([a['engine'],a['device'],duration(a['wall_seconds']),duration(b['wall_seconds']),
                         f"{b['wall_seconds']/a['wall_seconds']:.2f}×",
                         f"{(b['GPU_total_MiB']-a['GPU_total_MiB'])/1024:+.2f}",
                         f"{(b['host_RSS_KiB']-a['host_RSS_KiB'])/2**20:+.2f}"])
comparison = ''
if overhead:
    comparison = '<h2>Cost of MC statistical debiasing for W/Z</h2>' + table(
        ['Implementation','GPU','Ordinary','Debiased','Time ratio','Δ GPU (GiB)','Δ host (GiB)'],overhead)
columns = ['Model','Implementation','GPU','h:mm:ss','GPU (GiB)','Host (GiB)','EDM','σ W (MeV)']

with (dest/'measurements.csv').open('w') as f:
    writer = csv.DictWriter(f,list(records[0]))
    writer.writeheader()
    writer.writerows(records)
links = ' · '.join(f'<a href="{r["log"]}">{r["log"]}</a>' for r in records)
details = (joint/'notes.txt').read_text() if (joint/'notes.txt').exists() else ''
html = f"""<!doctype html><html lang="en"><meta charset="utf-8">
<meta name="viewport" content="width=device-width,initial-scale=1"><title>Rabbit fit benchmarks · W and Z</title>
<style>body{{font:16px/1.56 system-ui;max-width:1180px;margin:3em auto;padding:0 1em;color:#15364b}}
h1,h2{{line-height:1.2}}h2{{margin-top:1.7em}}p{{max-width:98ch}}div{{overflow:auto}}
table{{border-collapse:collapse;white-space:nowrap;font-size:15px;font-variant-numeric:tabular-nums}}
th{{background:#153d54;color:white}}td,th{{text-align:right;border-bottom:1px solid #cbdde4;padding:.65em .75em}}
tr:nth-child(even){{background:#edf5f7}}th:first-child,td:first-child{{text-align:left}}a{{color:#046583}}
code{{overflow-wrap:anywhere}}.note{{white-space:pre-line}}</style>
<h1>Rabbit fit time and peak memory</h1>
<p>21 December 2026 · CMS W mass analysis · <a href="measurements.csv">Measurements in CSV</a></p>
<p class="note">{escape(details)}</p>
{table(columns,rows[:main_count])}
<p>TensorFlow reserves nearly all GPU memory by default. JAX preallocation is disabled.
GPU peaks include those reservations. They do not measure the minimum memory required.</p>
<p>For the joint fit with two MC folds, TensorFlow needs about 52.8 GiB for its three dense
arrays of systematic variations alone. This exceeds the 32 GiB capacity of a V100. TensorFlow
Rabbit disallows splitting MC debiasing across GPUs, so I used a single H200 for that test.
JAX packs these arrays into dense and sparse blocks on the host before transferring them to
the GPU. Both paths use double precision.</p>
<p>Wall time runs from process launch through output writing. It includes loading, compilation and fitting.
Queue time, transfers, input production and the earlier fit that provided the W/Z start are excluded.
Each entry is one completed run. Queue interruptions and incomplete attempts are excluded.
The CSV records the host for each measurement.</p>
{comparison}
<h2>Control runs</h2>
{table(columns,rows[main_count:])}
<h2>Agreement between fits</h2>
{table(['Model','GPU','TF time / JAX time','|Δ W mass| (MeV)','|Δ uncertainty| (MeV)','|Δ reduced NLL|'],checks)}
<p>A ratio above one means that JAX finished sooner. TensorFlow can report optimizer status 2
when it can no longer improve the minimum. Rabbit uses the estimated distance to minimum (EDM)
to judge convergence. The table includes this diagnostic and the fitted uncertainty.</p>
<p>For the rebuilt inputs I matched every parameter by name. The last two columns give the
largest central-value difference in units of the TensorFlow uncertainty and the largest
fractional difference between fitted uncertainties.</p>
{table(['Model','GPU','Parameters','Max |Δ value| / σ TF','Max |σ JAX / σ TF − 1|'],parameter_checks)}
<h2>Which fits ran</h2>
<p>The post-veto W-only ABCD fit uses BB-lite, the observed covariance, two MC folds,
the curvature prescription and global impacts. The first W-only JAX run started with an empty compilation cache.
The cached repeat used the same compilation directory in a fresh process and repeated the fit from the original inputs.
The <a href="../memory/report.html">earlier BB-full study</a> used a different statistical model.</p>
<p>The joint fit includes the W ABCD distribution, the passing Z sample, three failing Z samples
and three same-sign controls. The analytic backgrounds share coefficients across opposite-sign
and same-sign data. Both engines use the earlier no-top-normalization fit as the starting point,
the trust-exact option and no impacts. TensorFlow runs its native solver and JAX runs SciPy
trust-exact. Timing ratios compare the complete programs. The original December 14 card
has 97,784 bins and 6,884 fit parameters. For the joint fit I kept the December 14 W selection
without the low-mass dimuon veto. The W-only fit applies the veto.</p>
<p>The December 14 input did not store MC folds. For the paired runs I rebuilt it from NanoAOD
with two disjoint MC folds. All 97,784 data bins matched the original, and each channel has
different MC yields in the two folds. Their sums reproduce the nominal templates.
The analytic Fake model has no MC fluctuations. The current setup added one nuisance,
<code>recoilQtExtrap</code>, for 6,885 fit parameters. Both paired runs use unit W MC variance
scale and identical nominal templates. The ordinary input omits the fold arrays because the readers
otherwise load them into RAM. Both engines read the same external starting point. For debiased W/Z,
TensorFlow then minimizes the ordinary likelihood before fitting the debiased objective. With this
external seed JAX skips the ordinary minimization. Both use curvature covariance, a minimum
effective count of 30, bound 0.5 and deviation limit 0.1.
Above this limit the two folds use shared nuisance responses. This affects 6,263 bin and process
combinations, or 0.0481% of the joint yield. The quoted uncertainties are fit diagnostics
under this prescription. No coverage study was done.</p>
<p>Five Z samples needed a new pass because some events have ten weak-mixing-angle weights
and the histogram code requested eleven. I booked the first three entries. This preserves the
two variations that the fit actually selects. The new event counts of all five samples match
the archived counts. The current W production also uses muon-specific photon-induced samples.
Compare the two paired results to isolate the cost of debiasing. The original-card replay has
different templates and a different MC variance setting.</p>
<p>Unmodified JAX <code>cabefbe</code> failed when converting <code>1,2:2</code> to an integer.
The local plugin implements the three shared polynomial backgrounds. It has no Verus proof.
On the original binning the parameter names and defaults matched TensorFlow. The largest absolute
differences in scales and weighted first derivatives for the test vector were 1.8 × 10⁻¹⁵ and 3.7 × 10⁻¹³.
The joint runs include wums to read the saved TensorFlow starting point.
TensorFlow Rabbit is based on <code>c4a2b2e8</code> with the analysis checkout’s local updates for W/Z.</p>
<p>The first TensorFlow H200 attempt flagged 215,188 bin and process combinations for shared
systematic responses, including 25,200 analytic fake entries. Independently streaming the templates
on CPU gave 6,263 and zero respectively, in agreement with the JAX total. I excluded the first attempt
and used a separate TensorFlow copy for this case. Its <code>wz_tf_chunks.patch</code> processes the
4,724,922,880 fold entries in blocks. It verifies both selection masks against the CPU calculation
by checksum and checks the reassembled arrays. These checks count toward the wall time.</p>
<p>The main H200 measurements used H200 NVL GPUs on node5105 except for the debiased
TensorFlow W/Z run, which finished on an H200 on node3101. The hardware difference affects the
interpretation of that ratio. An earlier TensorFlow attempt on node2433 reached its 30-minute limit.
On node5105 TensorFlow finished both minimizations in 375.2 seconds, then Slurm preempted it before
the output file was complete. On node3101 the same minimizations took 355.6 seconds. These
internal times exclude initialization, the final covariance calculation and output writing.
The reported process times include those stages.</p>
<h2>Memory and reproducibility</h2>
<p>Peak host memory is the Linux high-water resident set size. GPU memory is the highest sampled
allocation for the fitter PID from nvidia-smi. Total GPU memory uses the largest simultaneous sum.
The CSV gives median sampling intervals. Short spikes may fall between samples.</p>
<p>Commands and measurements</p><p>{links}</p>
<p>The V100s on SubMIT use the WMass v72 container. The H200s on Engaging use the staged
WMass image. The JAX versions are different across clusters. For the W-only comparison on a V100
JAX used its standalone HDF5 writer. The H200 jobs and all successful joint runs use wums.
The W-only and original-card V100 results come from submit75. The rebuilt pair ran on submit76.
Another process allocated memory on both V100s during the paired JAX runs. Spot checks showed
98–99% GPU compute utilization by the fits. The host and GPU peaks are specific to the fitting process.</p>
<p>Scripts live under <code>scripts/studies/low_mass_veto_fits/</code> in WRemnants.
The full logs, GPU traces and fitted outputs are in <code>{ROOT}</code> under
<code>memoryABCD/</code>, <code>memoryABCDWarm/</code> and <code>wz8/</code>.</p></html>"""
(dest/'report.html').write_text(html)
