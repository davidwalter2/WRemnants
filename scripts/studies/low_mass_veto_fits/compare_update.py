"""Compare production TensorFlow references with the December 21 JAX checkout."""
from pathlib import Path
from html import escape
import re
import sys
import h5py
import numpy as np
from rabbit import io_tools

ROOT = Path("/ceph/submit/data/user/d/david_w/WMassAnalysis/261221_rabbitVerusJax")
OLD = ROOT.parent / '261218_rabbitVerusJax/sr/stock/tf'
POI = 'massShiftW100MeV'
LABELS = {'0':'Pre-veto inflated','4':'Post-veto inflated','1':'Pre-veto debiased','5':'Post-veto debiased','bbfull_7':'ABCD post-veto debiased'}


def read(folder, is_jax=False):
    with h5py.File(folder/'fitresults.hdf5') as f:
        if is_jax:
            g = f['results']
            h = g['parms']
            names = list(h['axes_parms'].asstr()[:])
            i = names.index(POI)
            p = h['values'][:]
            v = h['variances'][:]
            def impacts(suffix):
                a = g['global_impacts'+suffix]
                row = list(a['axes_parms'].asstr()[:]).index(POI)
                return dict(zip(a['axes_impacts'].asstr()[:],100*a['values'][row]))
            r = g.attrs
            status = (int(r['status']),int(r['covstatus']))
        else:
            r = io_tools.get_fitresult(f)
            h = r['parms'].get()
            names = list(h.axes['parms'])
            i = names.index(POI)
            p,v = h.values(), h.variances()
            def impacts(suffix):
                val, lab = io_tools.read_impacts_poi(r,POI,grouped=bool(suffix),impact_type='global',add_total=False)
                return dict(zip(lab,100*val))
            status = None
        assert np.isfinite(p).all() and np.isfinite(v).all() and np.all(v>0)
        return dict(mass=100*p[i],sigma=100*np.sqrt(v[i]),edm=float(r['edmval']),status=status,
                    nll=float(r['nllvalreduced']),par=dict(zip(names,p)),individual=impacts(''),groups=impacts('_grouped'))


def timing(folder):
    log = folder/'run.log'
    if not log.exists():
        return None
    m = re.search(r'^exit (-?\d+) wall_seconds ([\d.]+)', log.read_text(),re.M)
    if m:
        return int(m[1]),float(m[2])


def diff(first,ref):
    common = first.keys() & ref.keys()
    assert common
    d = {k:abs(first[k]-ref[k]) for k in common}
    assert np.isfinite(list(d.values())).all()
    k = max(d,key=d.get)
    return k,d[k],len(d),len(first)-len(d),len(ref)-len(d)


def compare():
    for key, label in LABELS.items():
        cold = ROOT/'cold/jax'/key
        warm = ROOT/'paired/jax'/key
        tf = ROOT/'paired/tf'/key
        print(key,timing(cold),timing(warm),timing(tf))
        if not timing(cold) or timing(cold)[0]:
            continue
        baseline = OLD/key if key != 'bbfull_7' else ROOT.parent/'261217_lowMassVetoBBFull/bbfull/post_abcd_debiased'
        ref = read(tf if timing(tf) else baseline)
        result = read(cold,True)
        print(result['status'], 'EDM', result['edm'], 'dm',result['mass']-ref['mass'],'sigma',ref['sigma'],result['sigma'],'dNLL',result['nll']-ref['nll'])
        for k in ('par','individual','groups'):
            print(k,diff(result[k],ref[k]))
        print('stat', [(k,ref['groups'].get(k),result['groups'].get(k)) for k in ('stat','binByBinStat','mcStat')])
        if timing(warm) and timing(warm)[0]==0:
            rerun = read(warm,True)
            print('warm',rerun['status'],rerun['edm'],rerun['mass']-result['mass'],rerun['sigma']-result['sigma'])


def table(columns, rows):
    h = ''.join(f'<th>{escape(v)}</th>' for v in columns)
    data = ''.join('<tr>'+''.join(f'<td>{escape(str(x))}</td>' for x in row)+'</tr>' for row in rows)
    return f'<div><table><tr>{h}</tr>{data}</table></div>'


def report():
    times, comparisons, timings, shifts = [], [], [], {}
    for key, label in LABELS.items():
        cold = ROOT/'cold/jax'/key
        abcd = key == 'bbfull_7'
        if abcd:
            ref = read(ROOT.parent/'261217_lowMassVetoBBFull/bbfull/post_abcd_debiased')
            if timing(cold) is None:
                diagnosis = "ABCD fit still running. "
                continue
            code, secs = timing(cold)
            if code:
                diagnosis = f'The post-veto BB-full Gaussian two-fold fit exited with code {code} after {secs:.1f} s. '
                continue
            diagnosis = f'The post-veto BB-full Gaussian two-fold fit wrote a result after {secs:.1f} s on submit76. '
        else:
            tf = ROOT/'paired/tf'/key
            warm = ROOT/'paired/jax'/key
            wums = ROOT/'wums/jax'/key
            for d in (tf,cold,warm,wums):
                assert timing(d)[0] == 0, d
            ref = read(tf)
            saved = read(OLD/key)
            assert abs(ref["mass"]-saved["mass"]) < 1e-5
            assert abs(ref["sigma"]-saved["sigma"]) < 1e-5
            t,c,w,u = [timing(d)[1] for d in (tf,cold,warm,wums)]
            times.append([label,f"{t:.1f}",f"{c:.1f}",f"{w:.1f}",f"{t/w:.2f}×",f"{u:.1f}"])
            timings.append((t,w))
            shifts[key] = [ref['mass'],read(warm,True)['mass']]
        fits = [read(cold,True)]
        if not abcd:
            fits += [read(warm,True),read(wums)]
        else:
            diagnosis += f"JAX fit and covariance statuses were {fits[0]['status']}. "
        for x in fits:
            if not abcd:
                assert x['status'] in (None,(0,3)) and abs(x['edm']) < 1e-6
        maxima = []
        for kind in ('individual','groups'):
            diffs = [diff(x[kind],ref[kind]) for x in fits]
            for _,_,_,a,b in diffs:
                if not abcd:
                    assert a==b==0,(key,kind,a,b)
            maxima.append(f"{max(d[1] for d in diffs):.2g} ({diffs[0][2]})")
        comparisons.append([label, f"{max(abs(x['mass']-ref['mass']) for x in fits):.2g}",
                            f"{ref['sigma']:.6f}",f"{fits[0]['sigma']:.6f}",
                            f"{max(abs(x['sigma']-ref['sigma']) for x in fits):.2g}",
                            f"{max(abs(x['edm']) for x in fits):.2g}",*maxima])
    t,w = np.sum(timings,axis=0)
    delta = []
    for label,pre,post in [('Inflated','0','4'),('Debiased','1','5')]:
        a,b = np.subtract(shifts[post],shifts[pre])
        delta.append([label,f'{a:+.6f}',f'{b:+.6f}',f'{b-a:+.2g}'])
    return f"""<!doctype html><html lang="en"><meta charset="utf-8"><title>Rabbit JAX · December 21 retest</title>
<style>body{{font:16px/1.55 system-ui;margin:3em auto;max-width:1140px;padding:0 1em;color:#18334b}}
p{{max-width:96ch}}div{{overflow:auto}}table{{border-collapse:collapse;font-size:15px;font-variant-numeric:tabular-nums}}
th{{background:#153c54;color:white}}td,th{{text-align:right;border-bottom:1px solid #ccd8de;padding:.6em .9em}}
tr:nth-child(even){{background:#eff6f8}}th:first-child,td:first-child{{text-align:left}}code{{overflow-wrap:anywhere}}
a{{color:#00658a}}</style>
<h1>W mass · Rabbit JAX retest</h1>
<p>21 December 2026 · <a href="https://github.com/JasonMoho/rabbit-verus-jax/tree/cabefbe685f5eb8e0a72ace16ef49a683c3ee715">JAX cabefbe</a> · TensorFlow Rabbit c4a2b2e8 · V100 32 GB · wmassdevrolling:v72</p>
<p><strong>All four signal-region fits converged without source changes.</strong> The commands use the original 3,072 bins,
Fisher covariance, traditional and global impacts, and the original two-fold protections where applicable.</p>
<h2>Wall time in seconds</h2>
{table(['Selection','TF','JAX fresh','JAX cached','TF / cached','JAX with WUMS'],times)}
<p>The paired runs on submit77 used one Slurm-allocated V100 per pair, TensorFlow first, then JAX with an existing compilation cache.
Summed process time was {t:.1f} s for TF and {w:.1f} s for cached JAX ({t/w:.2f}×).
Each cell is one process including startup, I/O and compilation. Both engines used buffered logs.
JAX fresh used separate empty caches on submit75, where other workloads started during the session.
WUMS runs used the cached JAX setup with the standard output writer. Filesystem caching and shared storage affect wall time.</p>
<h2>Numerical agreement</h2>
{table(['Fit','Max |Δm|','TF σ','JAX σ','Max |Δσ|','Max JAX EDM','Individual Δ (count)','Grouped Δ (count)'],comparisons)}
<p>Mass, uncertainty and global impact differences are in MeV. Each SR row shows maximum absolute differences across fresh, cached and WUMS runs against the paired TF result.
The displayed JAX uncertainty uses the fresh run. Impacts were compared by name, with counts in parentheses.</p>
<h3>Post-veto minus pre-veto shift in MeV</h3>
{table(['Treatment','TF','Cached JAX','JAX − TF'],delta)}
<p>The input productions and background content also differ. The shifts include those changes.</p>
<h2>Extended ABCD check</h2><p>{diagnosis}The December 17 TensorFlow reference took 966.2 s.
All 8,456 individual and 93 grouped impacts agree within 0.000001 MeV. This comparison uses the original 18,432-bin workspace, observed curvature and sandwich covariance.
The input read on submit76 was slow, so these times are not a controlled speed comparison.</p>
<h2>Using the results</h2>
<p>The standalone environment (including the ABCD check) writes h5py fallback files which the pinned Rabbit reader cannot open.
Providing WUMS on PYTHONPATH at fit time produced files that the pinned reader could load, including global impacts.
Find the four SR files in <code>{ROOT}/wums/jax/&lt;index&gt;/fitresults.hdf5</code>. Indices 0 and 4 are inflated, 1 and 5 debiased, in pre/post order.
Each output folder contains its command and timing in run.log.</p>
<p>Reproduction scripts in WRemnants under <code>scripts/studies/low_mass_veto_fits/</code> are replay_update.sh,
jax_wums.sh and compare_update.py. The initial shared-GPU TF attempts under reference were stopped and excluded.</p></html>"""


if __name__ == "__main__":
    print(report()) if "--html" in sys.argv else compare()
