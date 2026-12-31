"""Generate the timing report from original logs and the unmodified JAX replay."""
import re
from pathlib import Path

import h5py
import numpy as np
from rabbit import io_tools

BASE = Path("/ceph/submit/data/user/d/david_w/WMassAnalysis")
REF = BASE / "261217_lowMassVetoBBFull"
TEST = BASE / "261218_rabbitVerusJax"
SHA = "d3542da8933b90e666c404fa5c55a02267a66ce2"
REPO = f"https://github.com/JasonMoho/rabbit-verus-jax/blob/{SHA}"


def timing(folder):
    log = (folder / "run.log").read_text()
    code, seconds = re.search(r"^exit (-?\d+) wall_seconds ([\d.]+)", log, re.M).groups()
    if code == "0":
        return f"{float(seconds):.1f} s", "Completed"
    assert "RESOURCE_EXHAUSTED" in log
    if "Failed to load in-memory CUBIN" in log:
        assert "jit__val_grad_hessp" in log
        cause = "Loading Hessian-vector product kernel"
    else:
        alloc = re.search(r"Out of memory while trying to allocate ([\d.]+)GiB", log)
        cause = f"Fold templates ({alloc[1]} GiB request)"
    return f"{float(seconds):.1f} s", cause


def control():
    sample = TEST / "control"
    with h5py.File(sample / "jax/fitresults.hdf5") as f:
        g = f["results"]
        p = g["parms"]
        i = list(p["axes_parms"].asstr()[:]).index("massShiftW100MeV")
        sigma = np.sqrt(p["variances"][i]) * 100
        mass = p["values"][i]
        status = dict(g.attrs)
    with h5py.File(sample / "tf/fitresults.hdf5") as f:
        r = io_tools.get_fitresult(f)
        param = r["parms"].get()[{"parms": "massShiftW100MeV"}]
        assert status['status'] == 1 and status['covstatus'] == 0
        return (f"JAX took {timing(sample/'jax')[0]} and TensorFlow took {timing(sample/'tf')[0]}. "
                "<strong>JAX exited with code zero but did not converge.</strong> "
                f"JAX status {status['status']}, covariance status {status['covstatus']}, "
                f"EDM {status['edmval']:.4g} (TF {r['edmval']:.3g}). "
                f"Reported mass uncertainty {sigma:.5f} MeV (TF {100*np.sqrt(param.variance):.5f} MeV). "
                f"JAX minus TF fitted mass difference {(mass-param.value)*100:.5g} MeV.")


rows = []
for variant, model, indices in [("bbfull","Full Gaussian","7326"), ("bbgamma","Full gamma","7326"),
                                ("bblite","Lite gamma, covariance only","73")]:
    for index in indices:
        key = variant + "_" + index
        sample = "post" if index in "67" else "pre"
        treatment = "debiased" if index in "37" else "inflated"
        old, = (REF / "logs").glob(key + "*.log")
        match = re.search(r"^real\s+(\d+)m([\d.]+)s", old.read_text(), re.M)
        if match:
            tf = f"{60*int(match[1])+float(match[2]):.1f} s"
        else:
            tf = {"bbfull_6":"55 min limit", "bbgamma_3":"GPU OOM¹"}[key]
        elapsed, status = timing(TEST / "stock" / key)
        rows.append(f"<tr><td>{model}</td><td>{sample}-veto, {treatment}</td><td>{tf}</td>"
                    f"<td>{elapsed}</td><td>{status}</td></tr>")

print(f"""<!doctype html><meta charset="utf-8"><title>W mass • Rabbit JAX replay</title>
<style>body{{font:16px/1.5 system-ui;max-width:1180px;margin:3em auto;padding:0 1em;color:#162e44}}
td,th{{padding:.6em;text-align:left;border-bottom:1px solid #ccd8de}}th{{background:#163753;color:white}}
table{{border-collapse:collapse;font-size:14px}}p{{max-width:92ch}}a{{color:#00658a}}</style>
<h1>W mass · Rabbit JAX replay</h1><p>18 December 2026 · SmoothExtendedABCDIsoMT · 18,432 bins</p>
<p><strong>All ten stock JAX commands ran out of GPU memory.</strong> Times measure one command from process launch to exit, including compilation and I/O.
A failed run measures time to failure. Only completed, equivalent calculations can establish a speedup.</p>
<table><tr><th>BB model</th><th>Selection</th><th>Rabbit TF</th><th>JAX time to failure</th><th>GPU memory failure</th></tr>{''.join(rows)}</table>
<p>¹ The original gamma fit saved its minimum before running out of GPU memory.
The original study used a separate covariance pass. The inflated post-veto gamma
solution has extreme Υ pulls and is diagnostic only.</p>
<h2>Post-veto Gaussian fit with debiasing</h2>
<p>Both JAX attempts failed before minimization. The default allocator failed while reading the
fold responses back to the host. A retry with XLA_PYTHON_CLIENT_ALLOCATOR=platform
failed after {timing(TEST / 'platform/bbfull_7')[0]} while putting the processed responses back on the GPU.
Both requested another 10.77 GiB. See the <a href="{REPO}/rabbit_jax/fitter.py#L311-L348">fold setup</a>.</p>
<h2>Attempts to reduce memory use</h2>
<p>On the pre-veto inflated Gaussian fit, setting JAX_USE_SIMPLIFIED_JAXPR_CONSTANTS=1
moved the failure to covariance autotuning ({timing(TEST/'constants/bbfull_2')[0]}).
Adding XLA_FLAGS=--xla_gpu_autotune_level=0 and XLA_PYTHON_CLIENT_ALLOCATOR=platform
let both inflated Gaussian runs reach <a href="{REPO}/rabbit_jax/fitter.py#L1004">global impacts</a>.
The full Jacobian exhausted memory after {timing(TEST/'tuned/bbfull_2')[0]} pre-veto
and {timing(TEST/'tuned/bbfull_6')[0]} post-veto.</p>
<h2>Control without global impacts</h2>
<p>Using control_jax.sh, we ran the pre-veto inflated Gaussian case sequentially on the same
submit75 V100. Both kept traditional impacts. JAX used all three settings above.
{control()} TF stopped with optimizer status 2 (no further improvement). Its EDM is negligible and its uncertainty matches the original 9.50614 MeV. The JAX numbers are diagnostic only.</p>
<h2>What the CLI actually computes</h2>
<ul><li>The <a href="{REPO}/rabbit_jax/fitter.py#L780-L796">covariance routine</a> inverts the Hessian.
The requested sandwich correction is absent from this fit path. The Hessian uses fixed batches of 16.</li>
<li>The CLI parses external snapshots but does not restore them. With
<a href="{REPO}/bin/rabbit_fit.py#L239-L260">--noFit</a> it skips minimization and reads the initialized covariance.
The gamma warm starts and BB-lite covariance jobs therefore differ from the originals.</li>
<li>The <a href="{REPO}/rabbit_jax/fitter.py#L1021">global impact function</a> returns a tuple.
The <a href="{REPO}/bin/rabbit_fit.py#L303-L316">CLI expects a dictionary</a> and falls back to traditional impacts.</li></ul>
<h2>Reproduction</h2><p>Unmodified JAX checkout {SHA[:10]}, source setup.sh, JAX 0.12.0.1,
CUDA on submit76, Tesla V100 32 GB, wmassdevrolling:v72. Original Rabbit c4a2b2e8
used V100s except for the pre-veto inflated Gaussian job on an A30.
The WRemnants script scripts/studies/low_mass_veto_fits/replay_jax.sh reads the original
commands and changes only the output directory. Logs are under <code>{TEST}/stock/&lt;variant&gt;_&lt;index&gt;/run.log</code>.
Indices 2, 3, 6 and 7 denote pre-inflated, pre-debiased, post-inflated and post-debiased.</p>""")
