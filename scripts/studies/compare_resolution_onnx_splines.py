"""Nuisance-by-nuisance comparison of the 72 muon resolution variation templates
(Resolution_correction_smearing_variation0..71) between two dilepton mZ rabbit inputs made with
--muonScaleVariation onnxReweight and smearingWeightsSplines (same events, same model otherwise).

For every nuisance and both inputs: yield change, shape (per-eta normalisation removed) rms and the correlation
between the two methods, the mass-like component (MeV per unit nuisance), postfit pull, global impact on mZ,
and the mZ shift from swapping only that template (single-nuisance hybrid fits of the 261112 bisection).
Writes a text table and summary + per-nuisance figures.
"""

import argparse
import datetime
import os

import h5py
import hdf5plugin  # noqa: F401, compression filters of the tensors
import matplotlib.pyplot as plt
import mplhep as hep
import numpy as np

from rabbit import io_tools
from wums import logging, output_tools, plot_tools

hep.style.use(hep.style.ROOT)
logger = logging.child_logger(__name__)

R = "/ceph/submit/data/user/d/david_w/WMassAnalysis/rabbit_results/261112_mzBisect"
SWAPS = "/ceph/submit/data/user/d/david_w/WMassAnalysis/logs/261112_mzBisect/resolution_single_swaps.npy"
NAME = "Resolution_correction_smearing_variation{}"
NVAR = 72


def parse_args():
    p = argparse.ArgumentParser()
    p.add_argument("--tagA", default="u_onnx", help="tensor tag of the ONNX input")
    p.add_argument("--tagB", default="u_splines", help="tensor tag of the splines input")
    p.add_argument("--swaps", default=SWAPS, help="npy with the single-swap shifts [2, 72] (from scan_table.py)")
    p.add_argument("--outpath", default=os.path.expanduser(
        f"~/public_html/ZMass/{datetime.date.today():%y%m%d}_resolutionOnnxVsSplines/"))
    p.add_argument("--noPerNuisance", action="store_true", help="skip the 72 per-nuisance figures")
    return p.parse_args()


def load(tag):
    d = f"{R}/ZMassDilepton_etaAbsEta_mll_{tag}"
    with h5py.File(f"{d}/ZMassDilepton.hdf5", "r") as f:
        names = lambda k: [x.decode() if isinstance(x, bytes) else str(x) for x in f[k][...]]
        arr = lambda k: f[k][...].reshape(f[k].attrs["original_shape"])
        procs, systs = names("hprocs"), names("hsysts")
        lk, norm = arr("hlogk"), arr("hnorm")
    iz = procs.index("Z")
    fr = io_tools.get_fitresult(f"{d}/fitresults_full.hdf5")
    hp = fr["parms"].get()
    pn = [str(x) for x in hp.axes["parms"]]
    val = dict(zip(pn, zip(hp.values(), np.sqrt(hp.variances()))))
    gi = fr["global_impacts"].get()
    ip = [str(x) for x in gi.axes[0]]
    gimp = gi.values()[ip.index("massShiftZ100MeV")] * 100.0  # MeV
    gname = [str(x) for x in gi.axes[1]]
    return dict(systs=systs, lk=lk[:, iz, :], norm=norm[:, iz], val=val, gimp=dict(zip(gname, gimp)),
                mass=val["massShiftZ100MeV"][0] * 100.0, merr=val["massShiftZ100MeV"][1] * 100.0)


def main():
    args = parse_args()
    os.makedirs(args.outpath, exist_ok=True)
    A, B = load(args.tagA), load(args.tagB)
    assert A["systs"] == B["systs"]
    assert np.allclose(A["norm"], B["norm"]), "different nominal templates"
    eta_edges = np.array([-2.4, -2, -1.6, -1.4, -1.2, -1, -0.6, 0, 0.6, 1, 1.2, 1.4, 1.6, 2, 2.4])
    m_edges = np.array([60, 70, 75, 78, 80, 82, 84, 85, 86, 87, 88, 89, 90, 91, 92, 93, 94, 95, 96, 97, 98,
                        100, 102, 105, 110, 120], dtype=float)
    neta, nm = len(eta_edges) - 1, len(m_edges) - 1
    assert A["norm"].size == neta * nm, A["norm"].shape
    w = A["norm"].reshape(neta, nm)
    dmass = A["lk"][:, A["systs"].index("massShiftZ100MeV")].reshape(neta, nm)
    dmassB = B["lk"][:, B["systs"].index("massShiftZ100MeV")].reshape(neta, nm)
    assert np.allclose(dmass, dmassB)

    def centre(t):  # remove the yield-weighted mean per eta bin (normalisation per eta free)
        return t - (np.sum(w * t, axis=1) / w.sum(axis=1))[:, None]

    dmc = centre(dmass)

    def stats(t):
        tc = centre(t)
        return dict(
            yld=np.sum(w * t) / w.sum(),
            rms=np.sqrt(np.sum(w * t**2) / w.sum()),
            srms=np.sqrt(np.sum(w * tc**2) / w.sum()),
            proj=np.sum(w * tc * dmc) / np.sum(w * dmc**2) * 100.0,  # MeV per unit nuisance
        )

    swaps = np.load(args.swaps)  # [0]: ONNX input with template k from splines - ONNX; [1]: splines - splines with k from ONNX
    rows = []
    for k in range(NVAR):
        n = NAME.format(k)
        i = A["systs"].index(n)
        ta, tb = A["lk"][:, i].reshape(neta, nm), B["lk"][:, i].reshape(neta, nm)
        sa, sb = stats(ta), stats(tb)
        ca, cb = centre(ta), centre(tb)
        corr = np.sum(w * ca * cb) / np.sqrt(np.sum(w * ca**2) * np.sum(w * cb**2))
        dshape = np.sqrt(np.sum(w * (ca - cb) ** 2) / np.sum(w * cb**2))
        rows.append(dict(k=k, A=sa, B=sb, corr=corr, dshape=dshape, ta=ta, tb=tb,
                         pA=A["val"][n], pB=B["val"][n], gA=A["gimp"].get(n, np.nan), gB=B["gimp"].get(n, np.nan),
                         swA=swaps[0, k], swB=swaps[1, k]))

    # ---- table
    lines = []
    lines.append(f"ONNX ({args.tagA}): mZ shift {A['mass']:+.3f} +- {A['merr']:.3f} MeV; splines ({args.tagB}): {B['mass']:+.3f} +- {B['merr']:.3f} MeV; difference {B['mass'] - A['mass']:+.3f} MeV")
    lines.append("Columns (O = ONNX, S = splines): yield change and shape rms [1e-4 per unit nuisance; shape = per-eta normalisation removed],")
    lines.append("  shape correlation O-S and |shape O - shape S| / |shape S|, mass-like component [MeV per unit], postfit pull,")
    lines.append("  proj x pull [MeV], global impact on mZ [MeV], mZ shift (S - O) from swapping only this template, in the ONNX fit / in the splines fit / average")
    hdr = (f"{'var':>3s} | {'yldO':>6s} {'yldS':>6s} | {'shpO':>5s} {'shpS':>5s} {'corr':>5s} {'dshp':>5s} | {'projO':>6s} {'projS':>6s} | "
           f"{'pullO':>12s} {'pullS':>12s} | {'pxpO':>6s} {'pxpS':>6s} | {'impO':>5s} {'impS':>5s} | {'swapO':>6s} {'swapS':>6s} {'avg':>6s}")
    lines.append(hdr)
    lines.append("-" * len(hdr))
    for r in rows:
        if r["k"] in (24, 48):
            lines.append("-" * len(hdr))
        lines.append(
            f"{r['k']:3d} | {r['A']['yld'] * 1e4:+6.2f} {r['B']['yld'] * 1e4:+6.2f} | {r['A']['srms'] * 1e4:5.2f} {r['B']['srms'] * 1e4:5.2f} "
            f"{r['corr']:+5.2f} {r['dshape']:5.2f} | {r['A']['proj']:+6.3f} {r['B']['proj']:+6.3f} | "
            f"{r['pA'][0]:+5.2f}+-{r['pA'][1]:4.2f} {r['pB'][0]:+5.2f}+-{r['pB'][1]:4.2f} | "
            f"{r['A']['proj'] * r['pA'][0]:+6.3f} {r['B']['proj'] * r['pB'][0]:+6.3f} | {r['gA']:5.2f} {r['gB']:5.2f} | "
            f"{r['swA']:+6.3f} {r['swB']:+6.3f} {0.5 * (r['swA'] + r['swB']):+6.3f}")
    lines.append("")
    for lo, hi, lab in ((0, 24, "0-23 (c, pt^2 term)"), (24, 48, "24-47 (mostly a)"), (48, 72, "48-71 (mostly b)"), (0, 72, "all")):
        sel = rows[lo:hi]
        f = lambda key: np.array([key(r) for r in sel])
        lines.append(
            f"variations {lab:22s}: swap sum O {f(lambda r: r['swA']).sum():+.3f} S {f(lambda r: r['swB']).sum():+.3f} MeV | "
            f"sum proj x pull O {f(lambda r: r['A']['proj'] * r['pA'][0]).sum():+.3f} S {f(lambda r: r['B']['proj'] * r['pB'][0]).sum():+.3f} | "
            f"median shape corr {np.median(f(lambda r: r['corr'])):+.2f} | rms shape O/S {np.sqrt(np.mean(f(lambda r: r['A']['srms']) ** 2)) / np.sqrt(np.mean(f(lambda r: r['B']['srms']) ** 2)):.2f} | "
            f"rms yield O {np.sqrt(np.mean(f(lambda r: r['A']['yld']) ** 2)) * 1e4:.2f} S {np.sqrt(np.mean(f(lambda r: r['B']['yld']) ** 2)) * 1e4:.2f} e-4 | "
            f"corr of proj {np.corrcoef(f(lambda r: r['A']['proj']), f(lambda r: r['B']['proj']))[0, 1]:+.2f}")
    txt = "\n".join(lines)
    print(txt)
    with open(f"{args.outpath}/resolution_onnx_vs_splines.txt", "w") as fo:
        fo.write(txt + "\n")
    output_tools.write_logfile(args.outpath, "resolution_onnx_vs_splines", args=args, wd=os.path.dirname(os.path.abspath(__file__)))

    # ---- summary figure
    k = np.arange(NVAR)
    g = lambda key: np.array([key(r) for r in rows])
    fig, axs = plt.subplots(5, 1, figsize=(14, 18), sharex=True)
    panels = [
        ("yield change [$10^{-4}$]", lambda r: r["A"]["yld"] * 1e4, lambda r: r["B"]["yld"] * 1e4),
        ("shape rms [$10^{-4}$]", lambda r: r["A"]["srms"] * 1e4, lambda r: r["B"]["srms"] * 1e4),
        ("mass-like comp. [MeV]", lambda r: r["A"]["proj"], lambda r: r["B"]["proj"]),
        ("postfit pull", lambda r: r["pA"][0], lambda r: r["pB"][0]),
        ("swap shift S$-$O [MeV]", lambda r: r["swA"], lambda r: r["swB"]),
    ]
    for ax, (lab, fa, fb) in zip(axs, panels):
        ax.bar(k - 0.2, g(fa), width=0.4, color="tab:blue", label="ONNX" if "swap" not in lab else "in the ONNX fit")
        ax.bar(k + 0.2, g(fb), width=0.4, color="tab:orange", label="splines" if "swap" not in lab else "in the splines fit")
        ax.axhline(0, color="k", lw=0.8)
        for x in (23.5, 47.5):
            ax.axvline(x, color="gray", ls="--", lw=0.8)
        ax.set_ylabel(lab, fontsize=16)
        ax.tick_params(labelsize=13)
        ax.legend(fontsize=13, ncol=2, loc="upper right")
    axs[3].errorbar(k - 0.2, g(lambda r: r["pA"][0]), yerr=g(lambda r: r["pA"][1]), fmt="none", ecolor="tab:blue", lw=0.8)
    axs[3].errorbar(k + 0.2, g(lambda r: r["pB"][0]), yerr=g(lambda r: r["pB"][1]), fmt="none", ecolor="tab:orange", lw=0.8)
    ax2 = axs[1].twinx()
    ax2.plot(k, g(lambda r: r["corr"]), "k.", ms=6)
    ax2.set_ylabel("shape corr. O-S", fontsize=14)
    ax2.set_ylim(-1.05, 1.05)
    ax2.tick_params(labelsize=12)
    for x, t in ((11.5, "c ($p_T^2$ term)"), (35.5, "mostly a"), (59.5, "mostly b")):
        axs[0].text(x, 1.02, t, transform=axs[0].get_xaxis_transform(), ha="center", fontsize=14)
    axs[-1].set_xlabel("resolution variation index", fontsize=16)
    axs[-1].set_xlim(-1, NVAR)
    fig.tight_layout()
    plot_tools.save_pdf_and_png(args.outpath, "summary")
    output_tools.write_logfile(args.outpath, "summary", args=args, wd=os.path.dirname(os.path.abspath(__file__)))
    plt.close(fig)

    # scatter of the mass-like components
    fig, ax = plt.subplots(figsize=(8, 8))
    for (lo, hi), c, lab in zip(((0, 24), (24, 48), (48, 72)), ("tab:red", "tab:green", "tab:purple"), ("0-23", "24-47", "48-71")):
        ax.scatter(g(lambda r: r["B"]["proj"])[lo:hi], g(lambda r: r["A"]["proj"])[lo:hi], color=c, label=f"variations {lab}")
    lim = 1.1 * np.abs(np.concatenate([g(lambda r: r["A"]["proj"]), g(lambda r: r["B"]["proj"])])).max()
    ax.plot([-lim, lim], [-lim, lim], "k--", lw=0.8)
    ax.set_xlim(-lim, lim); ax.set_ylim(-lim, lim)
    ax.set_xlabel("mass-like component, splines [MeV]"); ax.set_ylabel("mass-like component, ONNX [MeV]")
    ax.legend(fontsize=14)
    plot_tools.save_pdf_and_png(args.outpath, "massProjection_scatter")
    output_tools.write_logfile(args.outpath, "massProjection_scatter", args=args, wd=os.path.dirname(os.path.abspath(__file__)))
    plt.close(fig)

    if args.noPerNuisance:
        return
    pdir = f"{args.outpath}/perNuisance"
    os.makedirs(pdir, exist_ok=True)
    for r in rows:
        fig, axs = plt.subplots(3, 5, figsize=(24, 13), sharex=True)
        axs = axs.ravel()
        tot_a = np.sum(w * r["ta"], axis=0) / w.sum(axis=0)
        tot_b = np.sum(w * r["tb"], axis=0) / w.sum(axis=0)
        for j in range(neta + 1):
            ax = axs[j]
            ya, yb = (r["ta"][j], r["tb"][j]) if j < neta else (tot_a, tot_b)
            hep.histplot(ya * 1e3, m_edges, ax=ax, color="tab:blue", label="ONNX")
            hep.histplot(yb * 1e3, m_edges, ax=ax, color="tab:orange", label="splines")
            ax.axhline(0, color="k", lw=0.6)
            t = f"{eta_edges[j]:+.1f} < $\\eta$ < {eta_edges[j + 1]:+.1f}" if j < neta else "all $\\eta$ (yield weighted)"
            ax.set_title(t, fontsize=14)
            ax.tick_params(labelsize=11)
            if j % 5 == 0:
                ax.set_ylabel("log k [$10^{-3}$]", fontsize=14)
            if j >= 10:
                ax.set_xlabel("$m_{\\mu\\mu}$ [GeV]", fontsize=14)
        axs[0].legend(fontsize=12)
        fig.suptitle(
            f"variation {r['k']}: mass-like ONNX {r['A']['proj']:+.3f} / splines {r['B']['proj']:+.3f} MeV per unit, "
            f"pulls {r['pA'][0]:+.2f} / {r['pB'][0]:+.2f}, shape corr {r['corr']:+.2f}, swap shift {r['swA']:+.3f} / {r['swB']:+.3f} MeV",
            fontsize=16)
        fig.tight_layout()
        plot_tools.save_pdf_and_png(pdir, f"variation{r['k']}")
        output_tools.write_logfile(pdir, f"variation{r['k']}", args=args, wd=os.path.dirname(os.path.abspath(__file__)))
        plt.close(fig)


if __name__ == "__main__":
    main()
