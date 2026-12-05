"""Analyse the output of resolution_weight_closure.py: mean resolution variation weight per gen muon,
<w_k> - 1, for the ONNX and the spline helper, overall, versus gen pt, and versus the reco-pt category.
Writes a text summary and figures."""

import argparse
import os

import h5py
import matplotlib.pyplot as plt
import mplhep as hep
import numpy as np

from wums import ioutils, logging, output_tools, plot_tools

hep.style.use(hep.style.ROOT)
logger = logging.child_logger(__name__)

p = argparse.ArgumentParser()
p.add_argument("infile")
p.add_argument("--outpath", required=True)
p.add_argument(
    "--templates",
    default=None,
    help="resolution_onnx_vs_splines.txt, to compare with the template yield changes",
)
args = p.parse_args()
os.makedirs(args.outpath, exist_ok=True)

f = h5py.File(args.infile, "r")
out = ioutils.pickle_load_h5py(f[[k for k in f.keys() if k.startswith("Zmumu")][0]])[
    "output"
]


def get(name):
    return sum(out[f"{name}_mu{n}"].get().values() for n in range(2))


cnt = get("count")  # genPt, genEta, recoPtCat
# ONNX, splines and the response tables of resolution_weight_closure.py --responseTables
METHODS = [
    k[len("sumw_") : -len("_mu0")]
    for k in out.keys()
    if k.startswith("sumw_") and k.endswith("_mu0")
]
S = {m: get(f"sumw_{m}") for m in METHODS}  # + variation
S2 = {m: get(f"sumw2_{m}") for m in METHODS}
nvar = S["onnx"].shape[-1]
ax = out["count_mu0"].get().axes
ptedges = ax["genPt"].edges


def mean(sel_axes):
    """mean - 1 and its uncertainty, summing over the given axes (tuple)"""
    n = cnt.sum(axis=sel_axes)
    r = {}
    for m in S:
        s = S[m].sum(axis=sel_axes)
        s2 = S2[m].sum(axis=sel_axes)
        mu = s / n[..., None]
        var = (s2 / n[..., None] - mu**2) / n[..., None]
        r[m] = (mu - 1, np.sqrt(np.maximum(var, 0)))
    return n, r


lines = []
n, r = mean((0, 1, 2))
lines.append(
    f"{int(n)} gen-matched muons, no cuts. <w_k> - 1 in units of 1e-4 (stat. uncertainty), per variation k:"
)
lines.append(
    f"{'k':>3s} | {'ONNX':>14s} | {'splines':>14s} | {'ONNX reco pT>25':>16s} {'splines reco pT>25':>19s}"
)
n25, r25 = mean((0, 1))  # keep recoPtCat
for k in range(nvar):
    lines.append(
        f"{k:3d} | {r['onnx'][0][k] * 1e4:+7.2f} +- {r['onnx'][1][k] * 1e4:4.2f} | {r['splines'][0][k] * 1e4:+7.2f} +- {r['splines'][1][k] * 1e4:4.2f} | "
        f"{(r25['onnx'][0][1:, k] * n25[1:]).sum() / n25[1:].sum() * 1e4:+16.2f} {(r25['splines'][0][1:, k] * n25[1:]).sum() / n25[1:].sum() * 1e4:+19.2f}"
    )
for lo, hi in ((0, 24), (24, 48), (48, 72)):
    for m in METHODS:
        d = r[m][0][lo:hi]
        lines.append(
            f"variations {lo}-{hi - 1} {m:13s}: mean <w>-1 {np.mean(d) * 1e4:+.2f}e-4, rms <w>-1 {np.sqrt(np.mean(d**2)) * 1e4:.2f}e-4, max |.| {np.abs(d).max() * 1e4:.2f}e-4, median stat unc {np.median(r[m][1][lo:hi]) * 1e4:.2f}e-4"
        )

# per family and generated-pT range (e.g. the range of the response-table nodes), including the pT flow bins
cntF = sum(out[f"count_mu{n}"].get().values(flow=True) for n in range(2))
SF = {
    m: sum(out[f"sumw_{m}_mu{n}"].get().values(flow=True) for n in range(2))
    for m in METHODS
}
S2F = {
    m: sum(out[f"sumw2_{m}_mu{n}"].get().values(flow=True) for n in range(2))
    for m in METHODS
}
# flow=True also adds the flow bins of the variation axis, if it has them
for m in METHODS:
    if SF[m].shape[-1] == nvar + 2:
        SF[m], S2F[m] = SF[m][..., 1:-1], S2F[m][..., 1:-1]
ptF = np.concatenate([[-np.inf], ptedges, [np.inf]])  # flow bins included
ranges = [(-np.inf, 56.0), (56.0, 80.0), (80.0, np.inf)]
lines.append("")
lines.append(
    "rms over the variations of a family of <w_k> - 1 [1e-4] (median stat. unc.), per generated-pT range:"
)
for lo, hi in ranges:
    if not (np.isin(lo, ptF) and np.isin(hi, ptF)):
        lines.append(f"  pT range {lo}-{hi} not on the genPt edges")
        continue
    sel = (ptF[:-1] >= lo) & (ptF[1:] <= hi)
    n = cntF[sel].sum()
    for m in METHODS:
        s = SF[m][sel].sum(axis=(0, 1, 2))
        s2 = S2F[m][sel].sum(axis=(0, 1, 2))
        mu = s / n - 1
        err = np.sqrt(np.maximum((s2 / n - (s / n) ** 2) / n, 0))
        fam = " ".join(
            f"{lab} {np.sqrt(np.mean(mu[a:b] ** 2)) * 1e4:6.2f} ({np.median(err[a:b]) * 1e4:4.2f})"
            for a, b, lab in ((0, 24, "c"), (24, 48, "a"), (48, 72, "b"))
        )
        lines.append(f"  genPt {lo:>5g}-{hi:<5g} ({int(n):9d} mu) {m:13s}: {fam}")
if args.templates:
    yO, yS = [], []
    for ln in open(args.templates):
        t = ln.split("|")
        if len(t) > 2 and t[0].strip().isdigit():
            a = t[1].split()
            yO.append(float(a[0]))
            yS.append(float(a[1]))
    yO, yS = np.array(yO), np.array(yS)
    # the template yield change is per event (2 muons) and in the dilepton acceptance
    for m, y in (("onnx", yO), ("splines", yS)):
        c = np.corrcoef(r[m][0] * 1e4, y)[0, 1]
        sl = np.sum(r[m][0] * 1e4 * y) / np.sum((r[m][0] * 1e4) ** 2)
        lines.append(
            f"template yield change vs per-muon closure ({m}): correlation {c:+.2f}, template / closure {sl:.2f}"
        )

txt = "\n".join(lines)
print(txt)
open(f"{args.outpath}/closure.txt", "w").write(txt + "\n")
output_tools.write_logfile(
    args.outpath, "closure", args=args, wd=os.path.dirname(os.path.abspath(__file__))
)

# per-variation overview
k = np.arange(nvar)
fig, axs = plt.subplots(2, 1, figsize=(14, 9), sharex=True)
for a, m, c in ((axs[0], "onnx", "tab:blue"), (axs[0], "splines", "tab:orange")):
    a.errorbar(
        k + (0.15 if m == "splines" else -0.15),
        r[m][0] * 1e4,
        yerr=r[m][1] * 1e4,
        fmt="o",
        ms=4,
        color=c,
        label="ONNX" if m == "onnx" else "splines",
    )
axs[0].axhline(0, color="k", lw=0.8)
axs[0].set_ylabel(r"$\langle w_k\rangle - 1$ [$10^{-4}$], no cuts", fontsize=16)
axs[0].legend(fontsize=14)
for m, c in (("onnx", "tab:blue"), ("splines", "tab:orange")):
    v = r25[m][0][1:, :]
    axs[1].plot(
        k,
        (v * n25[1:, None]).sum(0) / n25[1:].sum() * 1e4,
        "o",
        ms=4,
        color=c,
        label=("ONNX" if m == "onnx" else "splines") + r", reco $p_T$>25 GeV",
    )
axs[1].axhline(0, color="k", lw=0.8)
axs[1].set_ylabel(r"$\langle w_k\rangle - 1$ [$10^{-4}$]", fontsize=16)
axs[1].legend(fontsize=14)
axs[1].set_xlabel("resolution variation index")
for a in axs:
    for x in (23.5, 47.5):
        a.axvline(x, color="gray", ls="--", lw=0.8)
fig.tight_layout()
plot_tools.save_pdf_and_png(args.outpath, "closure_per_variation")
output_tools.write_logfile(
    args.outpath,
    "closure_per_variation",
    args=args,
    wd=os.path.dirname(os.path.abspath(__file__)),
)
plt.close(fig)

# versus gen pt for the variations with the largest ONNX non-closure
nP, rP = mean((1, 2))
top = np.argsort(-np.abs(r["onnx"][0]))[:6]
fig, axs = plt.subplots(2, 3, figsize=(20, 11), sharex=True)
ctr = 0.5 * (ptedges[1:] + ptedges[:-1])
for a, kk in zip(axs.ravel(), top):
    for m, c in (("onnx", "tab:blue"), ("splines", "tab:orange")):
        a.errorbar(
            ctr,
            rP[m][0][:, kk] * 1e4,
            yerr=rP[m][1][:, kk] * 1e4,
            fmt="o",
            color=c,
            label="ONNX" if m == "onnx" else "splines",
        )
    a.axhline(0, color="k", lw=0.8)
    a.set_xscale("log")
    a.set_title(f"variation {kk}", fontsize=16)
    a.set_xlabel(r"gen $p_T$ [GeV]", fontsize=14)
    a.set_ylabel(r"$\langle w\rangle - 1$ [$10^{-4}$]", fontsize=14)
axs[0, 0].legend(fontsize=13)
fig.tight_layout()
plot_tools.save_pdf_and_png(args.outpath, "closure_vs_genPt")
output_tools.write_logfile(
    args.outpath,
    "closure_vs_genPt",
    args=args,
    wd=os.path.dirname(os.path.abspath(__file__)),
)
plt.close(fig)
