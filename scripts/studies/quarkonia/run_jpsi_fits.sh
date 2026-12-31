#!/usr/bin/env bash
# Rebuild Rabbit card and run Asimov closure + observed Charmonium fits for J/psi unfolding.
set -eo pipefail

FITDIR="${1:?Usage: run_jpsi_fits.sh <fitdir> [cell_axes] [slope_axes] [postfix]}"
CELL_AXES="${2:-pt,absy}"
SLOPE_AXES="${3:-pt,absy}"
TAG="${4:-}"
REPO="$(cd "$(dirname "$0")/../../.." && pwd)"
cd "$REPO"

source setup.sh

if [[ "${SKIP_SETUP:-0}" != "1" ]]; then
  echo "=== Rebuild Rabbit card ==="
  python3 -u scripts/studies/quarkonia/setup_jpsi_rabbit.py "$FITDIR"
fi

COMMON=(
  --paramModel AxisExpModel jpsi HFBackground mass "$CELL_AXES" "$SLOPE_AXES"
  --unblind
  --precondition --preconditionBlocks none
  --minimizerMethod trust-exact
  --hvpBatch 16
  -t 0
  --saveHists --saveHistsPerProcess --noChi2 --computeHistErrors --computeHistCov
  -m Select JPsi_masked
  -m Project jpsi mass
  -m Project jpsi absy mass
  -m Project jpsi pt
  -m Project jpsi angle
  -v 3
)

ASIMOV_POST="asimov${TAG:+_$TAG}"
OBS_POST="observed${TAG:+_$TAG}"

if [[ "${SKIP_ASIMOV:-0}" != "1" ]]; then
  echo "=== Asimov closure fits ($ASIMOV_POST, cell=$CELL_AXES, slope=$SLOPE_AXES) ==="
  python3 -u rabbit/bin/rabbit_fit.py "$FITDIR/jpsi_masked.hdf5" -o "$FITDIR" \
    "${COMMON[@]}" --pseudoData nominalAsimov injectedAsimov --postfix "$ASIMOV_POST"
fi

echo "=== Observed Charmonium data fit ($OBS_POST, cell=$CELL_AXES, slope=$SLOPE_AXES) ==="
python3 -u rabbit/bin/rabbit_fit.py "$FITDIR/jpsi_masked.hdf5" -o "$FITDIR" \
  "${COMMON[@]}" --postfix "$OBS_POST"

if [[ -n "${PLOT_OUTDIR:-}" ]]; then
  echo "=== Generate CMS plots -> $PLOT_OUTDIR ==="
  python3 -u scripts/studies/quarkonia/plot_jpsi_unfolding.py "$FITDIR" \
    --fitresult "$FITDIR/fitresults_${OBS_POST}.hdf5" --outdir "$PLOT_OUTDIR"
fi

echo "=== Fit diagnostics & closure summary ==="
python3 - "$FITDIR" "$ASIMOV_POST" "$OBS_POST" <<'PY'
import sys
from pathlib import Path
import h5py
import numpy as np
from rabbit import io_tools

fitdir = Path(sys.argv[1])
asimov_post = sys.argv[2]
obs_post = sys.argv[3]

with h5py.File(fitdir / "jpsi_masked.hdf5") as card:
    ref = card["jpsi/reference_pb"][:]
    inj = card["jpsi/injected_pb"][:]
    gen_pt = card["jpsi/gen_pt_edges"][:]
    gen_y = card["jpsi/gen_absy_edges"][:]

def scalar(x):
    return float(x.get()) if hasattr(x, "get") else float(x)

def summarize_fit(path, result_name=None):
    res, _ = io_tools.get_fitresult(str(path), result=result_name, meta=True)
    edm = scalar(res["edmval"]) if "edmval" in res else None
    nll = scalar(res["nllvalreduced"]) if "nllvalreduced" in res else None
    ndf = int(scalar(res["ndfsat"])) if "ndfsat" in res else None
    sel_key = [k for k in res["mappings"] if "JPsi_masked" in res["mappings"][k].get("channels", {})][0]
    ch = res["mappings"][sel_key]["channels"]["JPsi_masked"]
    h = ch["hist_postfit_inclusive"].get()
    vals = h.values()
    errs = np.sqrt(np.maximum(h.variances(), 0.0))
    return dict(edm=edm, nll=nll, ndf=ndf, vals=vals, errs=errs)

for label, target in (("nominalAsimov", ref), ("injectedAsimov", inj)):
    s = summarize_fit(fitdir / f"fitresults_{asimov_post}.hdf5", result_name=label)
    diff = s["vals"] - target
    max_abs = float(np.max(np.abs(diff)))
    max_pull = float(np.max(np.abs(diff) / np.maximum(s["errs"], 1e-12)))
    print(f"[ASIMOV {label}] edm={s['edm']:.3e} max|diff|={max_abs:.3e} pb max|pull|={max_pull:.3e}")

obs = summarize_fit(fitdir / f"fitresults_{obs_post}.hdf5")
dev = 2.0 * obs["nll"] if obs["nll"] is not None else None
print(f"[OBSERVED] edm={obs['edm']:.3e} 2*nllvalreduced={dev:.1f} ndfsat={obs['ndf']} (dev/ndf={dev/obs['ndf']:.2f})")
H = obs["vals"]
Herr = obs["errs"]
print(f"  Min H_UL = {H[...,0].min():.4f} pb, Max H_UL = {H[...,0].max():.4f} pb, Total H_UL = {H[...,0].sum():.2f} pb (Pythia ref = {ref[...,0].sum():.2f} pb)")
n_neg_eig = 0
min_eig = 1e9
for idx in np.ndindex(H.shape[:2]):
    hul, h0, h1, h2 = H[idx]
    if hul <= 0:
        n_neg_eig += 1
        continue
    a0, a1, a2 = h0 / hul, h1 / hul, h2 / hul
    rho = np.array([
        [0.5 * (1.0 - 0.5 * a0), a1 / (2.0 * np.sqrt(2.0)), 0.25 * a2],
        [a1 / (2.0 * np.sqrt(2.0)), 0.5 * a0, -a1 / (2.0 * np.sqrt(2.0))],
        [0.25 * a2, -a1 / (2.0 * np.sqrt(2.0)), 0.5 * (1.0 - 0.5 * a0)],
    ])
    ev = np.linalg.eigvalsh(rho)
    min_eig = min(min_eig, float(ev.min()))
    if ev.min() < 0:
        n_neg_eig += 1
print(f"  Spin density matrices with negative eigenvalue: {n_neg_eig}/{H.shape[0]*H.shape[1]} (min eig = {min_eig:.4f})")
PY
