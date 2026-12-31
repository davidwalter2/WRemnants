"""Compare the unmodified December 29 JAX fits with the archived, matched jobs."""
import csv
import json
import re
from html import escape
from pathlib import Path

import h5py
import numpy as np
from rabbit import io_tools

from compare_update import LABELS, POI, ROOT as OLD, diff, read, table

BASE = OLD.parent/'261229_rabbitVerusJax'
REPORT = BASE/'report'
REV = '5a608a4844d11e121f1aca563cd55f6664141676'
CASES = {'abcd':'W ABCD, debiased', 'plain':'W/Z, ordinary', 'fold':'W/Z, debiased'}
CASES.update({'sr'+k:'W SR, '+LABELS[k].lower() for k in ('0','1','4','5')})


def outputs(folder):
    with h5py.File(folder/'fitresults.hdf5') as f:
        g = f['results']
        if 'parms' in g and 'values' in g['parms']:
            h = g['parms']
            keys = list(h['axes_parms'].asstr()[:])
            values, variances, r = h['values'][:], h['variances'][:], g.attrs
        else:
            r = io_tools.get_fitresult(f)
            h = r['parms'].get()
            keys = list(h.axes['parms'])
            values, variances = h.values(), h.variances()
        nll, edm = float(r['nllvalreduced']), float(r['edmval'])
        assert len(keys) == len(set(keys)) and POI in keys
        assert np.isfinite(values).all() and np.isfinite(variances).all()
        assert (variances>0).all() and np.isfinite([nll,edm]).all()
        ix = np.argsort(keys)
        return sorted(keys), values[ix], np.sqrt(variances[ix]), nll, edm


def differences(fit, reference):
    keys, val, err, nll, _ = fit
    other, v, s, nll_ref, _ = reference
    assert keys == other
    i = keys.index(POI)
    return dict(abs_mass_MeV=100*abs(val[i]-v[i]), abs_sigma_MeV=100*abs(err[i]-s[i]),
                abs_reduced_nll=abs(nll-nll_ref), max_standardized_delta=np.max(abs(val-v)/s),
                max_relative_sigma_change=np.max(abs(err/s-1)))


def resources(folder):
    if folder.parent.parent.name == 'cold':
        log = (folder/'run.log').read_text()
        seconds = re.search(r'^exit 0 wall_seconds ([\d.]+)',log,re.M)
        return dict(wall_s=float(seconds[1]),host_GiB='',gpu_GiB='',first_gpu_s='',
                    samples='', host=log.splitlines()[0].split()[2])
    stats = json.loads((folder/'memory.json').read_text())
    assert stats['exit'] == 0
    with (folder/'vram.csv').open() as f:
        trace = list(csv.DictReader(f))
    assert len(trace)>10 and len({row.get('gpu_uuid') for row in trace})==1
    assert max(int(row.get('MiB') or row['gpu_MiB']) for row in trace)==stats['peak_GPU_MiB']
    return dict(wall_s=stats['wall_seconds'], host_GiB=stats['peak_RSS_KiB']/2**20,
                gpu_GiB=stats['peak_GPU_MiB']/1024, first_gpu_s=float(trace[0]['seconds']),
                samples=len(trace), host=stats.get('host') or (folder/'run.log').read_text().splitlines()[0].split()[2])


def reference(mode, device, engine):
    if mode.startswith('sr'):
        return OLD/('cold' if engine=='jax' else 'memory')/engine/mode[2:]
    if mode=='abcd' and device=='v100':
        return OLD/'memoryABCD'/engine/'7'
    if engine=='tf' and mode=='fold':
        return OLD/'wz8/tf_fold_h200_same'
    return OLD/f'wz8/{engine}_{mode}_{device}'


def clock(sec):
    m, s = divmod(round(sec),60)
    h, m = divmod(m,60)
    return f'{h}:{m:02d}:{s:02d}'


def collect(folder, mode, device):
    old = reference(mode,device,'jax')
    tf = reference(mode,device,'tf')
    fit = outputs(folder)
    stats = resources(folder)
    log = (folder/'run.log').read_text(errors='replace').splitlines()
    assert REV in log[0]
    cmd = next(i for i,l in enumerate(log) if l.startswith('rabbit_fit.py '))
    assert 'wz_poly' not in log[cmd] and 'rabbit_fit_wz' not in log[cmd]
    assert log[cmd].count('AxisExpPolyModel') == (3 if mode in ('plain','fold') else 0)
    assert ('--mcStatDebias kfold' in log[cmd]) == (mode in ('abcd','fold','sr1','sr5'))
    if mode in ('plain','fold'):
        assert any('using GPU-native JAX trust-exact' in line for line in log)
    if mode == 'fold':
        assert any('6263 (bin, process)' in line for line in log)
    diagnostics = [l for l in log if any(key in l for key in
        ['[minimize]', 'k-fold de-biasing:', 'minimizing ordinary likelihood', 'parameter values from',
         '[bin_dgemm]', '[hybrid_logk]', 'Minimizer stalled', 'trust-krylov exited', 'Polishing trust-'])]
    (REPORT/(folder.name+'.log')).write_text('\n'.join(log[:cmd+1]+diagnostics)+'\n'+
                                         (folder/'memory.json').read_text())
    row = dict(run=folder.name, model=CASES[mode], gpu=device.upper(), **stats,
               parameters=len(fit[0]), sigma_MeV=100*fit[2][fit[0].index(POI)], edm=fit[-1])
    for engine,ref in [('old',old),('tf',tf)]:
        changes = differences(fit,outputs(ref))
        resource = resources(ref)
        row.update({engine+'_'+k:v for k,v in changes.items()})
        same_gpu = not (engine=='tf' and mode=='fold' and device=='v100')
        row.update({engine+'_'+k:(v if same_gpu else '') for k,v in resource.items()})
    row['tf_reference_gpu'] = 'H200' if mode=='fold' else device.upper()
    for kind in ('individual','groups'):
        row['impact_count_'+kind] = row['impact_max_delta_MeV_'+kind] = ''
    if mode=='abcd' or mode.startswith('sr'):
        result, truth = read(folder, is_jax=device=='v100'), read(tf)
        for kind in ('individual','groups'):
            _, distance, count, extra, missing = diff(result[kind],truth[kind])
            assert extra == missing == 0, (folder, kind, extra, missing)
            row['impact_count_'+kind] = count
            row['impact_max_delta_MeV_'+kind] = distance
    print(folder.name, {k:row[k] for k in ['wall_s','gpu_GiB','host_GiB','edm','sigma_MeV',
          'tf_abs_mass_MeV','tf_max_standardized_delta','tf_max_relative_sigma_change']})
    return row


def render(rows):
    overview, parity, links, impacts = [],[],[],[]
    def memory(x):
        return f'{x:.2f}' if x != '' else '—'
    for r in rows:
        key = r['run']
        name = r['model']
        if key.endswith('_repeat'):
            name += ' (repeat)'
        gpu = r['gpu']
        overview.append([name,gpu,clock(r['wall_s']),clock(r['old_wall_s']),
                         clock(r['tf_wall_s']) if r['tf_wall_s'] else '—',
                         memory(r['gpu_GiB']),memory(r['old_gpu_GiB']),
                         memory(r['host_GiB']),memory(r['old_host_GiB']),f"{r['first_gpu_s']:.1f}"])
        parity.append([name,gpu,r['parameters'],f"{r['edm']:.2g}",f"{r['sigma_MeV']:.6f}",
                       f"{r['tf_abs_mass_MeV']:.3g}", f"{r['tf_abs_sigma_MeV']:.3g}",
                       f"{r['tf_abs_reduced_nll']:.3g}",f"{r['tf_max_standardized_delta']:.3g}",
                       f"{r['tf_max_relative_sigma_change']:.3g}"])
        links.append(f'<a href="{key}.log">{key}.log</a>')
        if r['impact_count_individual']:
            impacts.append([name,gpu,r['impact_count_individual'],
                            f"{r['impact_max_delta_MeV_individual']:.3g}",r['impact_count_groups'],
                            f"{r['impact_max_delta_MeV_groups']:.3g}"])
    with (REPORT/'measurements.csv').open('w') as f:
        w = csv.DictWriter(f,list(rows[0]))
        w.writeheader()
        w.writerows(rows)
    notes = (BASE/'notes.txt').read_text() if (BASE/'notes.txt').exists() else ''
    test_lines = [s for s in (BASE/'check.log').read_text().splitlines()
                  if s.startswith('ss_fail') or 'passed,' in s]
    assert len(test_lines)==4 and test_lines[-1].startswith('27 passed,')
    (REPORT/'model_checks.log').write_text(
        'CPU validation with the WMass v72 container.\n'
        'python3 -B scripts/studies/low_mass_veto_fits/wz_adapter/check_wz_poly.py --native '
        f'--card {OLD}/wz8/cards/ordinary.hdf5\n' + '\n'.join(test_lines[:3]) +
        '\nFrom the upstream JAX repository at '+REV+
        '\npython3 -B -m pytest -p no:cacheprovider -q tests/test_gpu_trust_exact.py tests/test_wz_direct_pm_hessian.py\n'
        +test_lines[-1]+'\nThe warning concerned Dash pytest plugin syntax.\n')
    html = f"""<!doctype html><html lang="en"><meta charset="utf-8">
<meta name="viewport" content="width=device-width,initial-scale=1">
<title>Rabbit JAX 2.3.0 · W and Z fit retest</title>
<style>body{{font:16px/1.55 system-ui;max-width:1180px;margin:2.5em auto;padding:0 1em;color:#123349}}
h1,h2{{line-height:1.2}}h2{{margin-top:1.7em}}p{{max-width:98ch}}div{{overflow:auto}}
table{{border-collapse:collapse;white-space:nowrap;font-size:14px;font-variant-numeric:tabular-nums}}
th{{background:#153d54;color:white}}td,th{{text-align:right;border-bottom:1px solid #cbdde4;padding:.65em .75em}}
tr:nth-child(even){{background:#edf5f7}}th:first-child,td:first-child{{text-align:left}}a{{color:#046583}}
code{{overflow-wrap:anywhere}}.note{{white-space:pre-line}}</style>
<h1>Rabbit JAX 2.3.0 on the W and Z fits</h1>
<p>29 December 2026 · <a href="measurements.csv">Measurements and comparisons (CSV)</a> ·
<a href="../../261221_rabbitVerusJax/abcd_wz/report.html">December 21 reference runs</a></p>
<p class="note">{escape(notes)}</p>
<p><a href="model_checks.log">27 upstream tests passed</a>. On the eight-channel binning,
the native JAX and TensorFlow background models have the same parameter ordering and defaults.
Across the three analytic models the largest absolute differences on the test vector were
4.45 × 10⁻¹⁵ for the scales and 4.13 × 10⁻¹³ for weighted gradients.</p>
<h2>Time and peak memory</h2>
<p>Times are h:mm:ss. New and old refer to JAX commits
<a href="https://github.com/JasonMoho/rabbit-verus-jax/commit/{REV}">5a608a4</a> and
<code>cabefbe</code>. Memory is in GiB. The last column gives seconds until the new process first
appeared in the GPU trace. That interval is included in the wall time.</p>
{table(['Model','GPU','New JAX','Old JAX','TF','New GPU','Old GPU','New RAM','Old RAM','First GPU (s)'],overview)}
<p>The new fits use the public CLI and the upstream background implementation. No local
polynomial plugin is loaded. The old W/Z runs used a local plugin. Times cover process launch
through exit, including loading, JAX compilation and writing the result. Each measurement
uses a separate compilation directory, including each repeat. The first two joint V100 runs
spent 66–71 seconds before the first GPU allocation while the software filesystem was slow.
The repeats reuse the host's file cache. Queue and staging delays are excluded. Linux reports
peak resident RAM. GPU memory is sampled for the fitter PID about every 0.2–0.3 seconds.
JAX preallocation is off. These shared-cluster observations are individual application runs.
The earlier cold-cache signal-region (SR) runs recorded time only.</p>
<h2>Agreement with the saved TensorFlow fits</h2>
{table(['Model','GPU','Parameters','EDM','σ W (MeV)','|Δ mass| (MeV)','|Δ σ| (MeV)','|Δ NLL|','Max |Δ x| / σ','Max |Δ σ / σ|'],parity)}
<p>All parameter names are matched before comparing fitted values and standard deviations.
The last two columns take maxima over every fitted parameter, using TensorFlow as reference.
The likelihood comparison uses the reduced NLL. The debiased W/Z reference uses the corrected
TensorFlow H200 result from December 21. Its dense templates exceeded the capacity of one
V100, so the V100 row has no TensorFlow time. The CSV includes differences from the old JAX fits.</p>
<h2>W mass global impacts</h2>
<p>For W-only fits I compared individual and grouped global impacts with TensorFlow by name.
The table gives the number compared and maximum absolute difference in MeV.</p>
{table(['Model','GPU','Individual','Max |Δ| (MeV)','Groups','Max |Δ| (MeV)'],impacts)}
<h2>Fit definitions and provenance</h2>
<p>W alone uses the post-veto ABCD fit with BB-lite and global impacts. W/Z uses the December 21
pair of eight-channel inputs, with identical data and nominal templates for both fits.
This includes the W ABCD channel, four opposite-sign Z categories and three same-sign controls,
with shared analytic fake backgrounds and in-situ efficiencies. W/Z retains the December 14 W
selection without the low-mass dimuon veto. The debiased ABCD and W/Z fits use two MC folds and curvature
covariance. The minimum effective count is 30, fold bound 0.5 and deviation limit 0.1.
The separate signal-region checks use the original Fisher settings and a minimum count of 3
for debiasing.</p>
<p>All W/Z fits start from the same saved external fit. With this seed both JAX versions skip the
ordinary-likelihood minimization before the debiased fit. TensorFlow performs that additional step.
The seed provides 6,884 of 6,885 parameters. The extra recoilQtExtrap nuisance starts from its default.
The joint fits use WUMS to read the saved TensorFlow starting point. The first debiased V100 run
restarted the optimizer once before convergence. Its full wall time includes the restart.
The trust-exact option now uses the JAX GPU solver in place of the old SciPy implementation.
The standard Python checkout uses NumPy fallback routines for host preprocessing in the absence
of the optional compiled Rust library. This exercise tests numerical behavior on the analysis inputs.</p>
<p>{' · '.join(links)}</p>
<p>Full logs, HDF5 results and GPU traces are in <code>{BASE}</code>. Scripts live under
<code>scripts/studies/low_mass_veto_fits</code> in WRemnants.</p></html>"""
    (REPORT/'report.html').write_text(html)


if __name__=='__main__':
    REPORT.mkdir(exist_ok=True)
    rows=[]
    for device in ('v100','h200'):
        for mode in CASES:
            for suffix in ('','_repeat'):
                folder=BASE/f'jax_{mode}_{device}{suffix}'
                if (folder/'memory.json').exists():
                    rows.append(collect(folder,mode,device))
    if rows:
        render(rows)
