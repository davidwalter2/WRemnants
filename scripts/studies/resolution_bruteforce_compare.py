"""Compare the resolution variation templates from resolution_bruteforce_templates.py: brute-force re-smearing
(truth for the Gaussian-convolution definition of the variations) vs ONNX and spline reweighting, per variation.

Per variation k and method: relative template change t_k = T_k / T_nom - 1 in etaAbsEta x mll; yield change;
shape (per-eta normalisation removed); mass-like component in MeV per unit nuisance (projection on the mZ
template of a dilepton rabbit input, normalisation per eta free, as in compare_resolution_onnx_splines.py); and the
agreement with the brute force (shape correlation, rms of the difference relative to the brute-force shape).
"""

import argparse
import os

import h5py
import hdf5plugin  # noqa: F401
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
    "--massTensor",
    default="/ceph/submit/data/user/d/david_w/WMassAnalysis/rabbit_results/261112_mzBisect/ZMassDilepton_etaAbsEta_mll_u_onnx/ZMassDilepton.hdf5",
    help="rabbit input with the massShiftZ100MeV template on the same etaAbsEta x mll bins",
)
p.add_argument("--lambdaLarge", type=float, default=10.0)
p.add_argument("--noPerVariation", action="store_true")
args = p.parse_args()
os.makedirs(args.outpath, exist_ok=True)
wd = os.path.dirname(os.path.abspath(__file__))

f = h5py.File(args.infile, "r")
out = ioutils.pickle_load_h5py(f[[k for k in f.keys() if k.startswith("Zmumu")][0]])[
    "output"
]
hnom = out["nominal"].get()
nom = hnom.values()  # eta, mll
eta_edges, m_edges = hnom.axes["etaAbsEta"].edges, hnom.axes["mll"].edges
T = {
    "brute": out["res_brute"].get().values(),
    "onnx": out["res_onnx"].get().values(),
    "splines": out["res_splines"].get().values(),
    "brute10": out["res_brute_lam10"].get().values() / args.lambdaLarge
    + nom[..., None] * (1 - 1 / args.lambdaLarge),  # rescaled to one unit
}
# point-weight templates of response tables (resolution_bruteforce_templates.py --responseTables)
known = {"res_brute", "res_onnx", "res_splines", "res_brute_lam10"}
tables = [
    k[len("res_") :]
    for k in out.keys()
    if k.startswith("res_") and k not in known and not k.endswith("_folds")
]
for t in tables:
    T[t] = out[f"res_{t}"].get().values()
nvar = T["onnx"].shape[-1]
rel = {m: T[m] / nom[..., None] - 1 for m in T}
w = nom

with h5py.File(args.massTensor, "r") as g:
    names = lambda k: [
        x.decode() if isinstance(x, bytes) else str(x) for x in g[k][...]
    ]
    arr = lambda k: g[k][...].reshape(g[k].attrs["original_shape"])
    procs, systs = names("hprocs"), names("hsysts")
    dmass = arr("hlogk")[:, procs.index("Z"), systs.index("massShiftZ100MeV")].reshape(
        nom.shape
    )


def centre(t):
    return (
        t
        - (
            np.sum(w[..., None] * t, axis=1, keepdims=True)
            / w.sum(axis=1)[:, None, None]
        )
        if t.ndim == 3
        else t - (np.sum(w * t, axis=1) / w.sum(axis=1))[:, None]
    )


dmc = centre(dmass)
proj = {
    m: np.einsum("em,emk->k", w * dmc, centre(rel[m])) / np.sum(w * dmc**2) * 100.0
    for m in rel
}  # MeV / unit
yld = {m: np.einsum("em,emk->k", w, rel[m]) / w.sum() for m in rel}
shp = {m: centre(rel[m]) for m in rel}
norm2 = lambda x: np.einsum("em,emk->k", w, x**2)
srms = {m: np.sqrt(norm2(shp[m]) / w.sum()) for m in rel}
corr = {
    m: np.einsum("em,emk->k", w, shp[m] * shp["brute"])
    / np.sqrt(norm2(shp[m]) * norm2(shp["brute"]))
    for m in ("onnx", "splines", "brute10", *tables)
}
dsh = {
    m: np.sqrt(norm2(shp[m] - shp["brute"]) / norm2(shp["brute"]))
    for m in ("onnx", "splines", "brute10", *tables)
}
# the same against the brute force at lambda = 10 (less noisy reference)
corr10 = {
    m: np.einsum("em,emk->k", w, shp[m] * shp["brute10"])
    / np.sqrt(norm2(shp[m]) * norm2(shp["brute10"]))
    for m in rel
}
dsh10 = {
    m: np.sqrt(norm2(shp[m] - shp["brute10"]) / norm2(shp["brute10"])) for m in rel
}

lines = [
    f"nominal yield {nom.sum():.0f} (sign-weighted events). Per variation (one unit of the nuisance, before the x10 scaling in setupRabbit):",
    "yield change [1e-4]; shape rms [1e-4]; mass-like component [MeV/unit]; shape agreement with brute force: corr, |diff|/|brute|",
    f"{'k':>3s} | {'yield B':>7s} {'O':>7s} {'S':>7s} | {'shape B':>7s} {'O':>6s} {'S':>6s} | {'mass B':>7s} {'O':>7s} {'S':>7s} {'B10':>7s} | {'corr O':>6s} {'S':>5s} {'B10':>5s} | {'diff O':>6s} {'S':>5s} {'B10':>5s}",
]
for k in range(nvar):
    if k in (24, 48):
        lines.append("-" * 120)
    lines.append(
        f"{k:3d} | {yld['brute'][k] * 1e4:+7.2f} {yld['onnx'][k] * 1e4:+7.2f} {yld['splines'][k] * 1e4:+7.2f} | "
        f"{srms['brute'][k] * 1e4:7.2f} {srms['onnx'][k] * 1e4:6.2f} {srms['splines'][k] * 1e4:6.2f} | "
        f"{proj['brute'][k]:+7.3f} {proj['onnx'][k]:+7.3f} {proj['splines'][k]:+7.3f} {proj['brute10'][k]:+7.3f} | "
        f"{corr['onnx'][k]:+6.2f} {corr['splines'][k]:+5.2f} {corr['brute10'][k]:+5.2f} | {dsh['onnx'][k]:6.2f} {dsh['splines'][k]:5.2f} {dsh['brute10'][k]:5.2f}"
    )
lines.append("")
for lo, hi, lab in (
    (0, 24, "0-23 (c)"),
    (24, 48, "24-47 (mostly a)"),
    (48, 72, "48-71 (mostly b)"),
    (0, 72, "all"),
):
    s = slice(lo, hi)
    lines.append(
        f"{lab:17s}: rms mass-like B {np.sqrt(np.mean(proj['brute'][s] ** 2)):.3f} O {np.sqrt(np.mean(proj['onnx'][s] ** 2)):.3f} S {np.sqrt(np.mean(proj['splines'][s] ** 2)):.3f} MeV; "
        f"rms (method - B): O {np.sqrt(np.mean((proj['onnx'][s] - proj['brute'][s]) ** 2)):.3f} S {np.sqrt(np.mean((proj['splines'][s] - proj['brute'][s]) ** 2)):.3f} B10 {np.sqrt(np.mean((proj['brute10'][s] - proj['brute'][s]) ** 2)):.3f}; "
        f"corr with B: O {np.corrcoef(proj['onnx'][s], proj['brute'][s])[0, 1]:+.2f} S {np.corrcoef(proj['splines'][s], proj['brute'][s])[0, 1]:+.2f}; "
        f"median shape corr O {np.median(corr['onnx'][s]):+.2f} S {np.median(corr['splines'][s]):+.2f}; "
        f"rms yield B {np.sqrt(np.mean(yld['brute'][s] ** 2)) * 1e4:.2f} O {np.sqrt(np.mean(yld['onnx'][s] ** 2)) * 1e4:.2f} S {np.sqrt(np.mean(yld['splines'][s] ** 2)) * 1e4:.2f} e-4"
    )
# statistical precision of the brute-force mass-like components from the folds
sig_b10 = None
if "res_brute_lam10_folds" in out and "nominal_folds" in out:
    nomf = out["nominal_folds"].get().values()  # eta, mll, fold
    b10f = out["res_brute_lam10_folds"].get().values()  # eta, mll, var, fold
    nf = nomf.shape[-1]
    projf = []
    for i in range(nf):
        n_i = nomf[..., i]
        t_i = b10f[..., i] / args.lambdaLarge + n_i[..., None] * (
            1 - 1 / args.lambdaLarge
        )
        with np.errstate(divide="ignore", invalid="ignore"):
            r_i = np.where(n_i[..., None] > 0, t_i / n_i[..., None] - 1, 0.0)
        projf.append(
            np.einsum("em,emk->k", w * dmc, centre(r_i)) / np.sum(w * dmc**2) * 100.0
        )
    projf = np.array(projf)
    # error of the full-sample component: spread of the folds / sqrt(nfolds)
    sig_b10 = np.std(projf, axis=0, ddof=1) / np.sqrt(nf)

lines.append("")
lines.append(
    "Per family against brute force lambda = 10 (B10): mass-like components [MeV/unit] as slope "
    "sum(X B10)/sum(B10^2) and correlation, rms; yield change rms and mean [1e-4]; median shape corr and "
    "median |shape diff|/|B10 shape|"
)
methods = ["brute10", "brute", "splines", "onnx", *tables]
lines.append(
    f"{'family':17s} {'method':>13s} | {'slope':>6s} {'(B10 stat)':>9s} {'corr':>5s} {'rms':>6s} | {'yld rms':>7s} {'yld mean':>8s} | {'shp corr':>8s} {'shp diff':>8s}"
)
for lo, hi, lab in (
    (0, 24, "0-23 (c)"),
    (24, 48, "24-47 (mostly a)"),
    (48, 72, "48-71 (mostly b)"),
    (0, 72, "all"),
):
    s_ = slice(lo, hi)
    b = proj["brute10"][s_]
    for m in methods:
        x = proj[m][s_]
        slope = np.sum(x * b) / np.sum(b**2)
        # uncertainty of the slope from the brute-force noise alone
        dslope = (
            np.sqrt(np.sum((x - 2 * slope * b) ** 2 * sig_b10[s_] ** 2)) / np.sum(b**2)
            if sig_b10 is not None
            else np.nan
        )
        lines.append(
            f"{lab:17s} {m:>13s} | {slope:6.3f} +- {dslope:5.3f} {np.corrcoef(x, b)[0, 1]:+5.2f} "
            f"{np.sqrt(np.mean(x**2)):6.3f} | {np.sqrt(np.mean(yld[m][s_] ** 2)) * 1e4:7.2f} {np.mean(yld[m][s_]) * 1e4:+8.2f} | "
            f"{np.median(corr10[m][s_]):+8.2f} {np.median(dsh10[m][s_]):8.2f}"
        )
if sig_b10 is not None:
    lines.append("")
    for lo, hi, lab in (
        (0, 24, "0-23 (c)"),
        (24, 48, "24-47 (mostly a)"),
        (48, 72, "48-71 (mostly b)"),
    ):
        s_ = slice(lo, hi)
        lines.append(
            f"{lab:17s}: brute force lambda=10 mass-like rms {np.sqrt(np.mean(proj['brute10'][s_] ** 2)):.4f}, "
            f"median stat. error {np.median(sig_b10[s_]):.4f} MeV/unit (from {nf} folds)"
        )
txt = "\n".join(lines)
print(txt)
open(f"{args.outpath}/bruteforce_comparison.txt", "w").write(txt + "\n")
output_tools.write_logfile(args.outpath, "bruteforce_comparison", args=args, wd=wd)
np.savez(
    f"{args.outpath}/bruteforce_comparison.npz",
    **{f"proj_{m}": proj[m] for m in proj},
    **{f"yield_{m}": yld[m] for m in yld},
)

# summary figure
k = np.arange(nvar)
sty = {
    "brute": ("k", "brute force"),
    "onnx": ("tab:blue", "ONNX"),
    "splines": ("tab:orange", "splines"),
}
fig, axs = plt.subplots(3, 1, figsize=(14, 13), sharex=True)
for a, q, lab in zip(
    axs,
    (yld, srms, proj),
    ("yield change [$10^{-4}$]", "shape rms [$10^{-4}$]", "mass-like comp. [MeV]"),
):
    sc = 1e4 if q is not proj else 1.0
    for i, m in enumerate(("brute", "onnx", "splines")):
        a.bar(
            k + (i - 1) * 0.28, q[m] * sc, width=0.28, color=sty[m][0], label=sty[m][1]
        )
    a.axhline(0, color="k", lw=0.8)
    for x in (23.5, 47.5):
        a.axvline(x, color="gray", ls="--", lw=0.8)
    a.set_ylabel(lab, fontsize=16)
    a.legend(fontsize=13, ncol=3)
axs[2].plot(
    k,
    proj["brute10"],
    "x",
    color="tab:green",
    label=rf"brute force, $\lambda$={args.lambdaLarge:g} (scaled)",
)
axs[2].legend(fontsize=13, ncol=2)
axs[-1].set_xlabel("resolution variation index")
axs[-1].set_xlim(-1, nvar)
fig.tight_layout()
plot_tools.save_pdf_and_png(args.outpath, "summary")
output_tools.write_logfile(args.outpath, "summary", args=args, wd=wd)
plt.close(fig)

fig, ax = plt.subplots(figsize=(8, 8))
lim = 1.1 * max(np.abs(proj[m]).max() for m in ("brute", "onnx", "splines"))
ax.scatter(proj["brute"], proj["onnx"], color="tab:blue", label="ONNX")
ax.scatter(proj["brute"], proj["splines"], color="tab:orange", label="splines")
ax.plot([-lim, lim], [-lim, lim], "k--", lw=0.8)
ax.set_xlim(-lim, lim)
ax.set_ylim(-lim, lim)
ax.set_xlabel("mass-like component, brute force [MeV]")
ax.set_ylabel("mass-like component, reweighting [MeV]")
ax.legend(fontsize=14)
plot_tools.save_pdf_and_png(args.outpath, "massProjection_scatter")
output_tools.write_logfile(args.outpath, "massProjection_scatter", args=args, wd=wd)
plt.close(fig)

if not args.noPerVariation:
    pdir = f"{args.outpath}/perVariation"
    os.makedirs(pdir, exist_ok=True)
    neta = len(eta_edges) - 1
    for kk in range(nvar):
        fig, axs = plt.subplots(3, 5, figsize=(24, 13), sharex=True)
        axs = axs.ravel()
        for j in range(neta + 1):
            a = axs[j]
            for m in ("brute", "onnx", "splines"):
                y = (
                    rel[m][j, :, kk]
                    if j < neta
                    else np.sum(w[..., None] * rel[m], axis=0)[:, kk] / w.sum(axis=0)
                )
                hep.histplot(y * 1e3, m_edges, ax=a, color=sty[m][0], label=sty[m][1])
            a.axhline(0, color="k", lw=0.6)
            a.set_title(
                (
                    f"{eta_edges[j]:+.1f} < $\\eta$ < {eta_edges[j + 1]:+.1f}"
                    if j < neta
                    else "all $\\eta$"
                ),
                fontsize=14,
            )
            a.tick_params(labelsize=11)
            if j % 5 == 0:
                a.set_ylabel("$T_k/T_{nom}-1$ [$10^{-3}$]", fontsize=14)
            if j >= 10:
                a.set_xlabel("$m_{\\mu\\mu}$ [GeV]", fontsize=14)
        axs[0].legend(fontsize=12)
        fig.suptitle(
            f"variation {kk}: mass-like brute {proj['brute'][kk]:+.3f}, ONNX {proj['onnx'][kk]:+.3f}, splines {proj['splines'][kk]:+.3f} MeV per unit",
            fontsize=16,
        )
        fig.tight_layout()
        plot_tools.save_pdf_and_png(pdir, f"variation{kk}")
        output_tools.write_logfile(pdir, f"variation{kk}", args=args, wd=wd)
        plt.close(fig)
