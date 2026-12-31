"""Compare matched signal-region runs. Only mass differences are reported."""
from pathlib import Path
import re
from html import escape
import h5py
import numpy as np
from rabbit import io_tools

ROOT = Path("/ceph/submit/data/user/d/david_w/WMassAnalysis/261218_rabbitVerusJax/sr")
POI = "massShiftW100MeV"
LABELS = {"0":"Pre-veto, inflated","1":"Pre-veto, debiased","4":"Post-veto, inflated","5":"Post-veto, debiased"}


def timing(folder):
    log = (folder / "run.log").read_text()
    code, seconds = re.search(r"^exit (-?\d+) wall_seconds ([\d.]+)", log, re.M).groups()
    return int(code), float(seconds)


def tf(folder):
    with h5py.File(folder / "fitresults.hdf5") as f:
        r = io_tools.get_fitresult(f)
        p = r["parms"].get()[{"parms": POI}]
        return np.array([100*p.value, 100*np.sqrt(p.variance), r["edmval"], r["nllvalreduced"]])


def jax(folder):
    with h5py.File(folder / "fitresults.hdf5") as f:
        g = f["results"]
        p = g["parms"]
        i = list(p["axes_parms"].asstr()[:]).index(POI)
        a = g.attrs
        assert a["status"] == 0 and a["covstatus"] == 3
        assert np.isfinite(p["values"][:]).all() and (p["variances"][:]>0).all()
        for name in ("impacts", "impacts_grouped"):
            assert np.array_equal(g[name+"/values"][:],g["global_"+name+"/values"][:])
        return np.array([100*p["values"][i], 100*np.sqrt(p["variances"][i]),a["edmval"],a["nllvalreduced"]])


def table(headings, rows):
    head = ''.join(f'<th>{escape(h)}</th>' for h in headings)
    body = ''.join('<tr>'+''.join(f'<td>{escape(str(x))}</td>' for x in row)+'</tr>' for row in rows)
    return f'<div><table><thead><tr>{head}</tr></thead><tbody>{body}</tbody></table></div>'


def elapsed(d):
    code, seconds = timing(d)
    if not code:
        return f"{seconds:.1f}"
    log = (d/'run.log').read_text()
    if 'CUDA_ERROR_OUT_OF_MEMORY' in log:
        return f"OOM at {seconds:.1f}"
    assert 'array must not contain infs or NaNs' in log
    return f"NaN at {seconds:.1f}"


def build():
    times, physics, tests = [], [], []
    ref, obs, results = {}, {}, {}
    for i,label in LABELS.items():
        tfdir = ROOT/"stock/tf"/i
        ref[i] = tf(tfdir)
        obs[i] = tf(ROOT/"observed"/i)
        assert abs(obs[i][0]-ref[i][0]) < 1e-6
        assert max(ref[i][2], obs[i][2]) < 1e-6
        assert np.allclose(tf(ROOT/"buffered/tf"/i)[:2],ref[i][:2],atol=1e-5,rtol=0)
        times.append([label] + [elapsed(ROOT/name/i) for name in
                     ("stock/tf","stock/jax","buffered/jax","buffered/tf","simplified/jax")])
        if i in ("0","4"):
            results[i] = jax(ROOT/"stock/jax"/i)
            for mode in ("buffered", "simplified"):
                assert np.allclose(jax(ROOT/mode/"jax"/i)[:2], results[i][:2],atol=1e-5,rtol=0)
        else:
            d = ROOT/"simplified/jax/1" if i=="1" else ROOT/"fold_check"
            results[i] = jax(d)
            c = ROOT/("variance_"+i)
            r = jax(c)
            tests.append([label,elapsed(c),f"{r[0]-ref[i][0]:+.7f}",f"{r[1]:.6f}",
                          f"{r[1]-obs[i][1]:+.7f}",f"{r[2]:.2g}",f"{r[3]-ref[i][3]:+.5g}"])
        r = results[i]
        physics.append([label, f"{r[0]-ref[i][0]:+.7f}",f"{ref[i][1]:.6f}",f"{obs[i][1]:.6f}",
                        f"{r[1]:.6f}",f"{ref[i][2]:.2g}",f"{r[2]:.2g}",f"{r[3]-ref[i][3]:+.5g}"])
    shifts = []
    for name,pre,post in [('Inflated','0','4'),('Debiased with retries','1','5')]:
        a,b = [m[post][0]-m[pre][0] for m in (ref,results)]
        shifts.append([name,f"{a:+.6f}",f"{b:+.6f}",f"{b-a:+.6f}"])
    repo = "https://github.com/JasonMoho/rabbit-verus-jax/blob/d3542da8933b90e666c404fa5c55a02267a66ce2"
    return f"""<!doctype html><html lang="en"><meta charset="utf-8">
<title>Rabbit SR-only fits | W mass</title>
<style>body{{font:16px/1.5 system-ui;color:#193346;max-width:1160px;margin:3em auto;padding:0 1em}}
p,li{{max-width:99ch}}div{{overflow:auto}}table{{border-collapse:collapse;font-size:15px;min-width:75%;font-variant-numeric:tabular-nums}}
td,th{{text-align:right;padding:.6em .9em;border-bottom:1px solid #ccd8de}}th{{background:#153c54;color:white}}
td:first-child,th:first-child{{text-align:left}}tr:nth-child(even){{background:#f0f6f8}}a{{color:#00658a}}
h2{{margin-top:1.6em}}code{{overflow-wrap:anywhere}}</style>
<h1>W mass · Signal-region-only fits</h1>
<p>18 December 2026 · 3,072 bins · 6,365 pre-veto and 6,920 post-veto parameters · Tesla V100 32 GB</p>
<p><strong>Two of four stock JAX fits completed.</strong> Both inflated fits reproduced the fitted mass within
0.000001 MeV. The pre-veto two-fold fit exhausted GPU memory loading the final likelihood kernel.
The post-veto two-fold fit failed with a nonfinite gradient.</p>
<h2>Time per CLI invocation in seconds</h2>
{table(["Selection","TF direct","JAX direct","JAX buffered","TF buffered","JAX simplified"],times)}
<p>Direct runs used separate GPUs on submit76, with verbose output sent directly to Ceph.
JAX buffered used the same host. The last two columns used one V100 sequentially on submit77
with buffered output. JAX simplified additionally set <code>JAX_USE_SIMPLIFIED_JAXPR_CONSTANTS=1</code>.
Buffering collected stdout and stderr in memory and wrote them in one batch. The measured times include
startup, compilation, impacts and output. OOM and NaN times measure failure. Each cell is a single run,
so filesystem load and cache state can affect the comparison. The direct-run shell wrappers reported a stale file handle after all four subprocesses exited. The timing and status entries come from each individual fit log and were cross-checked against its output.</p>
<h2>Fit results</h2>
<p>Differences are JAX minus TensorFlow. Mass differences and uncertainties are in MeV.
The inflated rows use stock JAX. The debiased rows use simplified constants and, post-veto only,
the shared template correction described below. All rows retain the original fit flags.</p>
{table(["Selection","Δ mass","TF σ Fisher","TF σ observed","JAX σ","TF EDM","JAX EDM","Δ reduced NLL"],physics)}
<p>The original commands request Fisher covariance. JAX uses the
<a href="{repo}/rabbit_jax/fitter.py#L780-L796">inverse observed Hessian</a>.
A second TensorFlow pass at each saved minimum with observed curvature reproduces the inflated JAX
uncertainties. Both engines were asked for global impacts. In every successful JAX file checked, both grouped
and individual global impact arrays exactly equal their traditional counterparts. The
<a href="{repo}/rabbit_jax/fitter.py#L1022">fitter returns a tuple</a> and the
<a href="{repo}/bin/rabbit_fit.py#L303-L316">CLI falls back to traditional impacts</a>.</p>
<h3>Post-veto minus pre-veto shifts in MeV</h3>
{table(["MC treatment","TF","JAX","Difference"],shifts)}
<p>The input samples also differ in production and background content. The shift includes those changes.
The two-fold fits use the original curvature uncertainty, which omits finite-template score noise.</p>
<h2>Isolated checks of the two-fold calculation</h2>
<p>Two low-statistics Quarkonia templates in the post-veto input require the shared response.
The <a href="{repo}/rabbit_jax/fitter.py#L321-L331">caller</a> passes <code>logk=None</code> to
<a href="{repo}/rabbit_jax/mcstat.py#L393-L399">a helper converting it to floating point</a>.
Passing the nominal response instead resolved the NaN. Simplified constants alone resolved the pre-veto memory failure.</p>
<p>The following additional runs supplied the prefit data variance and total variance to the existing
<a href="{repo}/rabbit_jax/mcstat.py#L834-L846">MC-statistics compensator</a>.
They used temporary source copies, simplified constants and buffered logging on submit76.
The uncertainty difference uses the observed TF reference. Including this correction reduced the likelihood gap but did not resolve the mass differences.</p>
{table(["Selection","Time (s)","Δ mass","JAX σ","Δ σ","JAX EDM","Δ reduced NLL"],tests)}
<h2>Reproduction</h2>
<p>Rabbit c4a2b2e8, rabbit-verus-jax d3542da, wmassdevrolling:v72, JAX 0.12.0.1 with CUDA.
Scripts in WRemnants under <code>scripts/studies/low_mass_veto_fits/</code> include
<code>replay_sr.sh</code>, <code>sr_observed.sh</code>, <code>sr_fold_check.sh</code>
and <code>compare_sr.py</code>. Run indices 0, 1, 4 and 5 in the same order as the table.
The original flags include <code>--doImpacts --globalImpacts --covMode fisher --hvpBatch 256</code>.
The two-fold cases add <code>--mcStatDebias kfold --mcStatDebiasCov curvature --mcStatFoldMinKstat 3</code>.</p>
<p>Full commands and logs on Ceph are under <code>{ROOT}/</code> in stock, buffered, simplified,
observed, fold_check and variance_* directories. The latter include the test diffs.</p></html>"""


if __name__ == "__main__":
    print(build())
