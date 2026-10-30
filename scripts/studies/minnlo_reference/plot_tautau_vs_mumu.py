"""Compare the MiNNLO Z -> tautau and Z -> mumu NanoAOD reference histograms (same gridpack, vdecaymode 3 vs 2).

Inputs: the per-chunk outputs of the w_z_gen_dists histmaker (--onlyNominalGen --addHelicityAxis, sign weights),
read with combine.load_sample. Both samples are normalised to xsec / weight_sum. Output: UL ratio plots in pT,
|Y| and mass, the differences of A0-A7 versus pT, and a JSON summary with the chi2 of each comparison.
"""

import argparse
import datetime
import glob
import json
import os
import pickle
import sys

import hist
import matplotlib.pyplot as plt
import mplhep as hep
import numpy as np

from wums import logging, output_tools, plot_tools

hep.style.use(hep.style.ROOT)
logger = logging.child_logger(__name__)


def parse_args():
    p = argparse.ArgumentParser()
    p.add_argument(
        "--production", default="/work/submit/david_w/minnlo_ref_hists/production"
    )
    p.add_argument(
        "--diag",
        default="/work/submit/david_w/minnlo_ref_hists/diag/out",
        help="weight_diag.py outputs (NanoAOD_*, NanoAODTauTau_*) for the stored-mass and LHE comparisons",
    )
    p.add_argument(
        "--samples", nargs=2, default=["ZtautauNanoAOD_MiNNLO", "ZmumuNanoAOD_MiNNLO"]
    )
    p.add_argument("--labels", nargs=2, default=[r"Z$\to\tau\tau$", r"Z$\to\mu\mu$"])
    p.add_argument("--outpath", default=None)
    p.add_argument("--postfix", default="")
    p.add_argument("--title", default="CMS")
    p.add_argument("--subtitle", default="Work in progress")
    return p.parse_args()


SEL = {
    "pt": (
        {
            "massVgen": slice(hist.loc(60), hist.loc(120), sum),
            "absYVgen": slice(None, hist.loc(2.5), sum),
            "chargeVgen": sum,
        },
        r"$p_{T}^{V}$ (GeV)",
        r"$60<m<120$ GeV, $|Y|<2.5$",
    ),
    "absy": (
        {
            "massVgen": slice(hist.loc(60), hist.loc(120), sum),
            "ptVgen": slice(None, hist.loc(60), sum),
            "chargeVgen": sum,
        },
        r"$|Y^{V}|$",
        r"$60<m<120$ GeV, $p_T<60$ GeV",
    ),
    "mass": (
        {
            "massVgen": slice(hist.loc(50), None),
            "absYVgen": slice(None, hist.loc(2.5), sum),
            "ptVgen": sum,
            "chargeVgen": sum,
        },
        r"$m^{V}$ (GeV)",
        r"$|Y|<2.5$, all $p_T$",
    ),
}
XR = {"pt": (0.25, 300), "absy": (0, 5), "mass": (50, 200)}


def centers(edges, what):
    x = 0.5 * (edges[1:] + edges[:-1])
    if what == "pt":
        x[0] = 0.35
    return x


def decorate(ax, args, outdir, name):
    plot_tools.add_decor(ax, args.title, args.subtitle, data=False, lumi=None, loc=2)
    plot_tools.save_pdf_and_png(outdir, name)
    output_tools.write_logfile(
        outdir, name, args=args, wd=os.path.dirname(os.path.abspath(__file__))
    )
    plt.close()


def load_diag(pattern):
    tot = None
    for fn in sorted(glob.glob(pattern)):
        with open(fn, "rb") as fh:
            d = pickle.load(fh)
        if tot is None:
            tot = dict(hists=dict(d["hists"]), sums=dict(d["sums"]))
        else:
            tot["hists"] = {
                k: tot["hists"][k] + v
                for k, v in d["hists"].items()
                if k in tot["hists"]
            }
            tot["sums"] = {k: tot["sums"][k] + v for k, v in d["sums"].items()}
    return tot


def diag_comparisons(args, outdir, pf, summary):
    """tautau / mumu from the weight diagnostic (sign weights): pre-FSR with and without the tau-mass restoration,
    and at LHE level"""
    tau = load_diag(f"{args.diag}/NanoAODTauTau_*of4.pkl")
    mu = load_diag(f"{args.diag}/NanoAOD_*of4.pkl")
    if tau is None or mu is None:
        logger.warning(
            "weight_diag outputs not found, skipping the stored-mass comparison"
        )
        return
    norm_t, norm_m = tau["sums"]["w_sign"], mu["sums"]["w_sign"]
    for what in ["mass", "absy", "pt"]:
        fig, ax = plt.subplots(figsize=(9, 6.5))
        for key, lev, label, col in [
            ("gen_w_sign", "gen", "pre-FSR, tau mass restored", "black"),
            ("gst_w_sign", "gst", "pre-FSR, stored GenPart_mass (0)", "tab:red"),
            ("lhe_w_sign", "lhe", "LHE", "tab:blue"),
        ]:
            m, y, pt = f"massV{lev}", f"absYV{lev}", f"ptV{lev}"
            sel = {
                "mass": {
                    y: slice(None, hist.loc(2.5), sum),
                    pt: sum,
                    m: slice(hist.loc(50), None),
                },
                "absy": {
                    m: slice(hist.loc(60), hist.loc(120), sum),
                    pt: slice(None, hist.loc(60), sum),
                },
                "pt": {
                    m: slice(hist.loc(60), hist.loc(120), sum),
                    y: slice(None, hist.loc(2.5), sum),
                },
            }[what]
            ht = tau["hists"][key][sel]
            mkey = key.replace(
                "gst", "gen"
            )  # mumu: stored and restored definitions coincide
            hm = mu["hists"][mkey][{k.replace("gst", "gen"): v for k, v in sel.items()}]
            vt, et = ht.values() / norm_t, ht.variances() / norm_t**2
            vm, em = hm.values() / norm_m, hm.variances() / norm_m**2
            r = vt / vm - 1
            er = (vt / vm) * np.sqrt(et / vt**2 + em / vm**2)
            ok = np.isfinite(r) & (er > 0)
            c2 = float(np.sum((r[ok] / er[ok]) ** 2))
            summary["comparisons"][f"diag {what} {label}"] = dict(
                chi2=c2,
                ndf=int(ok.sum()),
                rel=r.tolist(),
                err=er.tolist(),
                edges=ht.axes[0].edges.tolist(),
            )
            ax.errorbar(
                centers(ht.axes[0].edges, what)[ok],
                100 * r[ok],
                yerr=100 * er[ok],
                fmt="o",
                ms=4,
                color=col,
                label=f"{label}: $\\chi^2$/ndf = {c2:.0f}/{ok.sum()}",
            )
        ax.axhline(0, color="gray", lw=1)
        ax.set_xlim(*XR[what])
        if what == "pt":
            ax.set_xscale("log")
        ax.set_xlabel(SEL[what][1])
        ax.set_ylabel(r"Z$\to\tau\tau$ / Z$\to\mu\mu$ $-$ 1 (%)")
        ax.legend(
            loc="lower right",
            title=SEL[what][2],
            frameon=False,
            fontsize=13,
            title_fontsize=13,
        )
        decorate(ax, args, outdir, f"tautau_vs_mumu_taumass_{what}{pf}")


def main():
    args = parse_args()
    sys.path.insert(0, args.production)
    import combine

    today = datetime.date.today().strftime("%y%m%d")
    outpath = args.outpath or os.path.expanduser(
        f"~/public_html/scetlib-cms/{today}_minnlo-sample-settings/"
    )
    outdir = output_tools.make_plot_dir(outpath)
    pf = f"_{args.postfix}" if args.postfix else ""
    a, b = (combine.norm(combine.load_sample(s)) for s in args.samples)
    la, lb = args.labels
    summary = {"samples": args.samples, "comparisons": {}}

    for what, (sel, xlabel, seltxt) in SEL.items():
        ha, hb = a[sel], b[sel]
        va, vb = ha.values()[:, 0], hb.values()[:, 0]
        ea, eb = ha.variances()[:, 0], hb.variances()[:, 0]
        r = va / vb - 1
        er = (va / vb) * np.sqrt(ea / va**2 + eb / vb**2)
        ok = np.isfinite(r) & (er > 0)
        c2 = float(np.sum((r[ok] / er[ok]) ** 2))
        edges = ha.axes[0].edges
        summary["comparisons"][f"UL {what}"] = dict(
            chi2=c2,
            ndf=int(ok.sum()),
            rel=r.tolist(),
            err=er.tolist(),
            edges=edges.tolist(),
        )
        fig, ax = plt.subplots(figsize=(9, 6.5))
        ax.errorbar(
            centers(edges, what)[ok],
            100 * r[ok],
            yerr=100 * er[ok],
            fmt="o",
            ms=4,
            color="black",
            label=f"$\\chi^2$/ndf = {c2:.0f}/{ok.sum()}",
        )
        ax.axhline(0, color="gray", lw=1)
        ax.set_xlim(*XR[what])
        if what == "pt":
            ax.set_xscale("log")
        ax.set_xlabel(xlabel)
        ax.set_ylabel(f"{la} / {lb} $-$ 1 (%), pre-FSR")
        ax.legend(
            loc="lower right",
            title=seltxt,
            frameon=False,
            fontsize=14,
            title_fontsize=14,
        )
        decorate(ax, args, outdir, f"tautau_vs_mumu_UL_{what}{pf}")

    sel, xlabel, seltxt = SEL["pt"]
    ha, hb = a[sel], b[sel]
    edges = ha.axes[0].edges
    fig, axs = plt.subplots(2, 4, figsize=(20, 9), sharex=True)
    for i, ax in enumerate(axs.flat):
        res = []
        for h in (ha, hb):
            v, e = h.values(), h.variances()
            A = v[:, i + 1] / v[:, 0]
            eA = np.sqrt(e[:, i + 1] + A**2 * e[:, 0]) / v[:, 0]
            res.append((A, eA))
        d = res[0][0] - res[1][0]
        ed = np.hypot(res[0][1], res[1][1])
        ok = np.isfinite(d) & (ed > 0)
        c2 = float(np.sum((d[ok] / ed[ok]) ** 2))
        summary["comparisons"][f"A{i} pt"] = dict(
            chi2=c2, ndf=int(ok.sum()), diff=d.tolist(), err=ed.tolist()
        )
        ax.errorbar(
            centers(edges, "pt")[ok], d[ok], yerr=ed[ok], fmt="o", ms=3, color="black"
        )
        ax.axhline(0, color="gray", lw=1)
        ax.set_xscale("log")
        ax.set_xlim(0.25, 300)
        ax.set_title(f"$A_{i}$: $\\chi^2$/ndf = {c2:.0f}/{ok.sum()}", fontsize=16)
        ax.tick_params(labelsize=13)
        if i >= 4:
            ax.set_xlabel(xlabel)
        if i % 4 == 0:
            ax.set_ylabel(f"$A_i$({la}) $-$ $A_i$({lb})")
    fig.suptitle(seltxt, fontsize=16)
    fig.subplots_adjust(wspace=0.4, hspace=0.25)
    plot_tools.save_pdf_and_png(outdir, f"tautau_vs_mumu_Ai_pt{pf}")
    output_tools.write_logfile(
        outdir,
        f"tautau_vs_mumu_Ai_pt{pf}",
        args=args,
        wd=os.path.dirname(os.path.abspath(__file__)),
    )
    plt.close()

    diag_comparisons(args, outdir, pf, summary)

    with open(f"{outdir}/tautau_vs_mumu_summary{pf}.json", "w") as f:
        json.dump(summary, f, indent=1)
    for k, v in summary["comparisons"].items():
        print(f"{k}: chi2/ndf = {v['chi2']:.1f}/{v['ndf']}")
    print("wrote", outdir)


if __name__ == "__main__":
    main()
