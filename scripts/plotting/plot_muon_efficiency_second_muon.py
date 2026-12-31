"""Plots of scripts/studies/muon_efficiency_second_muon.py: trigger, online and offline isolation of W and
low-mass DY, for all events and for events where the second muon is a PF muon with loose ID.

Fixed-bin plots (eta, pt, ut): the variables that are not shown are fixed to one bin (--fixBins).
Second-muon plots (dr, ratio): DY efficiency relative to the W one at the same (|eta|, pT, uT)."""

import argparse
import os

import h5py
import matplotlib.pyplot as plt
import mplhep as hep
import numpy as np
from wums import ioutils, logging, output_tools, plot_tools

from wremnants.utilities.styles import styles

hep.style.use(hep.style.ROOT)
logger = logging.child_logger(__name__)

STEPS = {
    "trigger": "HLT efficiency (given ID)",
    "onlineIso": "HLT isolation eff. (given ID, HLT muon)",
    "offlineIso": "Offline isolation eff. (given ID, HLT)",
}
LABELS = {"eta": r"Muon $\eta$", "pt": r"Muon $p_{T}$ (GeV)", "ut": r"Generator-level $u_{T}$ (GeV)"}
# both samples belong to ZmumuLowMass: predefined colour, and a darker blue for the lowest masses
DY = {"DY2to10": (r"DY, $2<m<10$ GeV", styles.process_colors["ZmumuLowMass"]), "DY0p2to2": (r"DY, $m<2$ GeV", "navy")}
CATS = {
    0: ("PF muon, loose ID", "#3f90da", "o"),
    2: (r"no muon found, $p_{T}>3$ GeV", "#bd1f01", "s"),
    3: (r"$p_{T}<3$ GeV or $|\eta|>2.4$", "#717581", "^"),
}


def counts(v, step):
    """numerator, denominator; the last axes of v are (non-isolated HLT, isolated HLT, offline isolation)"""
    if step == "trigger":
        return v[..., :, 1, :].sum((-1, -2)), v.sum((-1, -2, -3))
    if step == "onlineIso":
        return v[..., 1, 1, :].sum(-1), v[..., 1, :, :].sum((-1, -2))
    return v[..., :, 1, 1].sum(-1), v[..., :, 1, :].sum((-1, -2))


def draw(ax, x, xe, y, ye, **k):
    ax.errorbar(x, y, yerr=ye, xerr=xe, linestyle="", capsize=0, **k)


def finish(fig, ax, outdir, name, args):
    hep.cms.label(llabel="Simulation Work in progress", data=False, ax=ax, com=13, fontsize=20)
    plot_tools.save_pdf_and_png(outdir, name)
    output_tools.write_logfile(outdir, name, args=args, wd=os.path.dirname(__file__))
    plt.close(fig)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--indir", required=True)
    parser.add_argument("--fixBins", nargs=4, type=float, default=[0.55, 39, 1, 60], metavar=("ETA", "PT", "CHARGE", "UT"))
    parser.add_argument("-o", "--outpath", required=True)
    args = parser.parse_args()
    outdir = output_tools.make_plot_dir(args.outpath)

    def load(sample, name):
        with h5py.File(f"{args.indir}/{sample}.hdf5") as f:
            return ioutils.pickle_load_h5py(f[name])

    fine = {s: load(s, "fine") for s in DY}
    fine["W"] = load("Wplus", "fine") + load("Wminus", "fine")
    ax_ = {a: fine["W"].axes[a] for a in ("eta", "pt", "charge", "ut")}
    fixed = [ax_[a].index(x) for a, x in zip(ax_, args.fixBins)]
    edges = {a: ax_[a].edges for a in ("eta", "pt", "ut")}
    rng = {a: (edges[a][i], edges[a][i + 1]) for a, i in zip(ax_, fixed) if a != "charge"}
    text = {
        "eta": rf"${rng['eta'][0]:.1f}<\eta<{rng['eta'][1]:.1f}$",
        "pt": rf"${rng['pt'][0]:.0f}<p_{{T}}<{rng['pt'][1]:.0f}$ GeV",
        "ut": rf"${rng['ut'][0]:.0f}<u_{{T}}<{rng['ut'][1]:.0f}$ GeV",
    }
    for step, ylabel in STEPS.items():
        for var in ("pt", "eta", "ut"):
            x = edges[var].copy()
            sel = [slice(i, i + 1) for i in fixed]
            sel[["eta", "pt", "charge", "ut"].index(var)] = slice(None)
            if var == "eta" and step == "onlineIso":  # range of the non-isolated trigger
                sel[0] = slice(3, 45)
                x = x[3:46]
            c, w = (x[1:] + x[:-1]) / 2, np.diff(x) / 2
            sums = tuple(i for i, a in enumerate(("eta", "pt", "charge", "ut")) if a != var)

            def get(h, cats):
                p, v = (a[(*sel, cats)].sum((*sums, 4)) for a in (h.values(flow=False), h.variances(flow=False)))
                n, d = counts(p, step)
                vn, vd = counts(v, step)
                with np.errstate(all="ignore"):
                    e = n / d
                    err = np.sqrt((1 - e) ** 2 * vn + e**2 * (vd - vn)) / d
                    bad = (n <= 0) | (d - n <= 0) | (d**2 < 20 * vd)
                return np.where(bad, np.nan, e), np.where(bad, np.nan, err)

            fig, (ax, rax) = plt.subplots(2, 1, figsize=(10, 10), sharex=True, gridspec_kw=dict(height_ratios=[3, 1.2], hspace=0.07))
            ew, dw = get(fine["W"], slice(None))
            draw(ax, c, w, ew, dw, color=styles.process_colors["Wmunu"], marker="s", ms=6, label=styles.process_labels["Wmunu"])
            rax.axhline(1, color="grey", ls="--", lw=1)
            for s, (lab, col) in DY.items():
                for cats, what, mfc, m in ((slice(None), "all", "white", "o"), (slice(0, 1), "2nd muon reco.", col, "D")):
                    e, d = get(fine[s], cats)
                    draw(ax, c, w, e, d, color=col, mfc=mfc, marker=m, ms=7, label=f"{lab}, {what}")
                    with np.errstate(all="ignore"):
                        draw(rax, c, w, e / ew, e / ew * np.hypot(d / e, dw / ew), color=col, mfc=mfc, marker=m, ms=6)
            lo, hi = ax.get_ylim()
            ax.set_ylim(lo, hi + 0.75 * (hi - lo))
            ax.text(0.04, 0.625, ", ".join([*(t for a, t in text.items() if a != var), r"$\mu^{+}$" if args.fixBins[2] > 0 else r"$\mu^{-}$"]), transform=ax.transAxes, fontsize=19, va="top")
            ax.legend(loc="upper left", fontsize=17, ncol=1)
            ax.set_ylabel(ylabel, fontsize=21)
            rax.set_ylabel("DY / W", loc="center")
            rax.set_xlabel(LABELS[var])
            rax.set_xlim(x[0], x[-1])
            fig.align_ylabels()
            finish(fig, ax, outdir, f"{step}_{var}_fixedBins", args)

    part = {s: load(s, "partner") for s in DY}
    pw = load("Wplus", "partner") + load("Wminus", "partner")
    # (|eta| < 2.1, pt, ut, cat, dr, ratio, status)
    arr = lambda h: h.values(flow=True)[:3, :4].sum(6)
    vw = arr(pw).sum((3, 4, 5))
    for step, ylabel in STEPS.items():
        nw, dw = counts(vw, step)
        ref = np.where(dw > 30, nw / np.maximum(dw, 1), np.nan)
        for var, xlabel in (("dr", r"$\Delta R$ (muon, generated 2nd muon)"), ("ratio", r"$p_{T}$(2nd muon) / $p_{T}$(muon), $0.05<\Delta R<0.3$")):
            x = pw.axes[var].edges
            x = np.append(x, x[-1] + (0.1 if var == "dr" else 0.4))  # last bin: overflow
            c, w = (x[1:] + x[:-1]) / 2, np.diff(x) / 2
            fig, axs = plt.subplots(1, 2, figsize=(18, 9), sharey=True, gridspec_kw=dict(wspace=0.04))
            for ax, (s, (lab, _)) in zip(axs, DY.items()):
                a = arr(part[s])
                a = a.sum(5) if var == "dr" else a[:, :, :, :, 2:5].sum(4)
                for k, (clab, col, m) in CATS.items():
                    n, d = counts(a[:, :, :, k], step)
                    ok = np.isfinite(ref)[..., None]
                    N, D_ = (n * ok).sum((0, 1, 2)), (d * ok).sum((0, 1, 2))
                    E = (d * np.nan_to_num(ref)[..., None]).sum((0, 1, 2))
                    with np.errstate(all="ignore"):
                        r = np.where((D_ > 100) & (N > 0), N / E, np.nan)
                        err = np.sqrt(np.maximum(N * (1 - N / D_), 0)) / E
                    draw(ax, c, w, r, err, color=col, marker=m, ms=9, label=clab)
                    logger.info(f"{step} vs {var} {s} {clab}: {np.round(r, 3).tolist()}")
                ax.axhline(1, color="grey", ls="--", lw=1)
                if var == "dr" and step != "offlineIso":
                    ax.axvline(0.3, color="black", ls=":", lw=1.5)
                if var == "dr" and step == "offlineIso":
                    ax.axvline(0.4, color="black", ls=":", lw=1.5)
                if var == "ratio":
                    ax.axvline(0.15 if step == "offlineIso" else 0.09, color="black", ls=":", lw=1.5)
                ax.set_xlim(x[0], x[-1])
                ax.set_ylim(0, 1.5)
                ax.xaxis.set_major_locator(plt.MaxNLocator(6, prune="both"))
                ax.set_xlabel(xlabel, fontsize=24)
                ax.legend(loc="upper left", title=lab, title_fontsize=20, fontsize=18, alignment="left")
            axs[0].set_ylabel({"trigger": "HLT eff., DY / W", "onlineIso": "HLT isolation eff., DY / W", "offlineIso": "Offline isolation eff., DY / W"}[step])
            finish(fig, axs[0], outdir, f"{step}_{var}_secondMuon", args)
