"""Render from the benchmark directory, redirect stdout to the report."""
from pathlib import Path
import re
from statistics import median
from html import escape

def stats(tag):
    samples = []
    for f in sorted(Path('.').glob(tag+'/*.time')):
        log = f.read_text()
        assert 'Exit status: 0' in log, f
        wall = next(l.split()[-1] for l in log.splitlines() if 'Elapsed' in l)
        secs = sum(float(x)*60**i for i,x in enumerate(reversed(wall.split(':'))))
        rss = int(re.search(r'Maximum resident set size .*: (\d+)',log)[1])/2**20
        samples.append((secs,rss))
    return median(t for t,m in samples), median(m for t,m in samples), ', '.join(f'{t:.2f}' for t,m in samples)
print("""<!doctype html><meta charset=utf-8><title>Recoil calibration comparison</title>
<style>body{max-width:950px;margin:4em auto;padding:0 1em;color:#192b40;font:17px/1.5 system-ui}table{border-collapse:collapse;width:100%}th,td{padding:8px;text-align:right;border-bottom:1px solid #ccc}th:first-child,td:first-child{text-align:left}pre{overflow:auto;font-size:13px;background:#eff4f9;padding:1em}summary{cursor:pointer;color:#00568b}h2{margin-top:1.7em}small{color:#456}</style>
<small>CMS / W mass · 18 December 2026 · DeepMETPVRobust</small>
<h1>Recoil calibration with Verus and JAX</h1>
<p><b>Keep the production model.</b> Strict extrapolation reproduces the central mapping on the tested wide-model grid. Six systematic signatures are missing and the statistical weights change.</p>
<h2>Resource use on submit82</h2>
<table><tr><th>Workload</th><th>TensorFlow time</th><th>JAX time</th><th>Speedup</th><th>TF peak GiB</th><th>JAX peak GiB</th></tr>""")
rows = [('Z MC, both components','tf','jaxlinear'),('Z MC, parallel only','tfrepeat*','jaxrepeat*'),('Legacy export','legacy','jaxstrict')]
for label,a,b in rows:
    t,m,_=stats(a)
    u,n,_=stats(b)
    print(f'<tr><td>{label}</td><td>{t:.2f} s</td><td>{u:.2f} s</td><td>{t/u:.2f}×</td><td>{m:.2f}</td><td>{n:.2f}</td></tr>')
print('</table><p>Wall time and peak process RSS from GNU time, including imports and compilation. Eight logical CPUs per process, no plots. The parallel-only row uses medians of two runs on the same free cores, in reversed order. TensorFlow took 64.74 and 66.65 seconds, JAX 26.69 and 27.05. A separate pair with busy sibling threads took 143.96 and 65.46 seconds. The two-component row is a single run per framework. TensorFlow shared physical cores for the first six minutes before moving to free cores. Its unconstrained perpendicular fit issued SciPy overflow warnings. Treat that row as a workload example with substantial timing uncertainty. Export shows medians of three runs, in seconds. TF ran in',stats('legacy')[2],'and JAX in',stats('jaxstrict')[2],'. Shared machine load and filesystem caches affect timings. JAX used <code>--strict-extrapolation</code>. The default JAX pair took',stats('jax')[0],'s.</p>')
print("""<p>Warm Python TFLite calls with the Flex delegate, median of five blocks of 300 events after 20 warmups, using the wide fits. The central transform took 201 versus 138 µs/event. Including statistical weights took 850 versus 368 µs/event. The latter outputs differ. These timings exclude the histmaker and systematic calls.</p>
<h2>Compatibility</h2>
<p>The rewrite targets 379d765. Re-exporting identical saved legacy fits with that exporter and current WRemnants math utilities gives all nine signatures. On the 153-point grid through 150 GeV, strict JAX agrees within 1.0 × 10⁻¹⁰ GeV in both components. With default settings the parallel correction differs by 4.35 GeV at qT = 100 GeV for inputs (−30, 30) GeV. The default continues the cubic spline past the last knot. Strict mode uses linear extrapolation.</p>
<p>The deployed wide model (MD5 c0f762c7e593ebf36661339a564e93c4) has 13 signatures. The rewrite exports seven, dropping the four background up/down and two qT parametrization variations. At qT = 200 GeV the largest central difference over nine probes falls from 1.58 GeV to below 10⁻¹² GeV with strict extrapolation. At qT = 20 GeV and (10, −10) GeV the norm of the 1,500 weights minus unity changes from 0.004377 to 0.004163. At 380 GeV, above the usual cap, the same inputs yield 400 nonfinite weights in strict mode and 1,500 by default. Production has zero.</p>
<p>Independent Z refits with the same strict exporter and fixed data fits converged with successful covariance status. Absolute loss differences were 0.00056 perpendicular and 0.00013 parallel. The largest correction difference was 1.58 MeV on the 153-point grid, rising to 7.93 MeV at 200 GeV. The comparison measures event recoil. Its impact on the fitted W mass remains untested. No physics acceptance threshold was imposed.</p>
<h2>Scope and numerical checks</h2>
<p>Verus/JAX 043ab408, 233 proof checks passed. Z fits use the same legacy input_mumu.pkl with RecoilCalibration ab054a3 and the rewrite. The legacy export uses 379d765 with narf math imports redirected to wums. Both exporters use the same saved fits. The comparisons below include fresh Z fits with fixed data fits. Background and data were not refitted. The production wide check uses existing fit files. Neither a full W mass fit nor a production replacement was attempted.</p>""")
for title,file in [('Independent Z fits and transforms','refits.log'),('Legacy export, default then strict','strict.log'),('Wide export, strict','wide.log'),('Inference','inference.log')]:
    lines=Path(file).read_text().splitlines()
    print('<details><summary>'+title+'</summary><pre>'+escape('\n'.join(l for l in lines if l.startswith(('scan ','core ','tails ','names ','para ','perp ','x ','loss_val ','hess ','cov ','[','production ','strict ','default ','jax'))))+'</pre></details>')
