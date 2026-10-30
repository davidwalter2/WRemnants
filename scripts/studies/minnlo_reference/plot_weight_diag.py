"""Compare the MiNNLO Z NanoGen (PDFExt_2WVars) and NanoAOD (PDFExt and nominal) samples with sign and true weights.

Input: the per-chunk pickles of weight_diag.py. Output: ratio plots at pre-FSR and LHE level, the within-sample
true/sign shape ratio, the event-weight spectrum, and a JSON summary with the chi2 of each comparison.
Spectra are normalised to the total weight sum of their own weight type (all events, flow included), as in the
reference-histogram normalisation (xsec / weight_sum). The NanoGen mumu and ee samples are normalised separately
and averaged.
"""

import argparse
import datetime
import glob
import json
import os
import pickle
import re

import hist
import matplotlib.pyplot as plt
import mplhep as hep
import numpy as np

from wums import logging, output_tools, plot_tools

hep.style.use(hep.style.ROOT)
logger = logging.child_logger(__name__)

PARTS = {"NanoAOD": ["NanoAOD"], "NanoGen": ["NanoGenMuMu", "NanoGenEE"]}
WSUM = {"w_sign": "w_sign", "w_sign_nm": "w_sign_nm", "w_true": "w_true"}


def parse_args():
    p = argparse.ArgumentParser()
    p.add_argument("--indir", default="/work/submit/david_w/minnlo_ref_hists/diag/out")
    p.add_argument("--outpath", default=None)
    p.add_argument("--title", default="CMS")
    p.add_argument("--subtitle", default="Work in progress")
    return p.parse_args()


def load(indir, name):
    files = sorted(glob.glob(f"{indir}/{name}_*of*.pkl"))
    if not files:
        raise RuntimeError(f"no output for {name}")
    n = {int(re.search(r"of(\d+)\.pkl$", f).group(1)) for f in files}
    if len(n) != 1 or len(files) != n.pop():
        raise RuntimeError(f"{name}: incomplete chunks {files}")
    tot = None
    for f in files:
        with open(f, "rb") as fh:
            d = pickle.load(fh)
        if tot is None:
            tot = dict(
                hists=dict(d["hists"]),
                sums=dict(d["sums"]),
                counts=dict(d["counts"]),
                monster_r=list(d["monster_r"]),
                w0={d["w0"]},
                nfiles=len(d["files"]),
            )
            continue
        for k, h in d["hists"].items():
            tot["hists"][k] = tot["hists"][k] + h
        for k, v in d["sums"].items():
            tot["sums"][k] += v
        for k, v in d["counts"].items():
            tot["counts"][k] += v
        tot["monster_r"] += list(d["monster_r"])
        tot["w0"].add(d["w0"])
        tot["nfiles"] += len(d["files"])
    return tot


def project(h, level, what):
    m, y, pt = f"massV{level}", f"absYV{level}", f"ptV{level}"
    if what == "pt":
        sel = {
            m: slice(hist.loc(60), hist.loc(120), sum),
            y: slice(None, hist.loc(2.5), sum),
        }
    elif what == "absy":
        sel = {
            m: slice(hist.loc(60), hist.loc(120), sum),
            pt: slice(None, hist.loc(60), sum),
        }
    else:
        sel = {y: slice(None, hist.loc(2.5), sum), pt: sum}
    hp = h[sel]
    return hp.values(), hp.variances(), hp.axes[0].edges


def spectrum(samples, part, level, wname, what):
    """normalised spectrum (values, variances, edges); NanoGen: average of the separately normalised parts"""
    vs, es = [], []
    for s in PARTS[part]:
        d = samples[s]
        v, e, edges = project(d["hists"][f"{level}_{wname}"], level, what)
        norm = d["sums"][WSUM[wname]]
        vs.append(v / norm)
        es.append(e / norm**2)
    k = len(vs)
    return sum(vs) / k, sum(es) / k**2, edges


def true_over_sign(samples, part, level, what):
    """within-sample (true/sign) shape ratio - 1, error from the excess-weight histogram (T = S_nm + E exactly)"""
    rs, es = [], []
    for s in PARTS[part]:
        d = samples[s]
        S, _, edges = project(d["hists"][f"{level}_w_sign_nm"], level, what)
        E, varE, _ = project(d["hists"][f"{level}_w_excess"], level, what)
        f = d["sums"]["w_sign_nm"] / d["sums"]["w_true"]
        rs.append((1 + E / S) * f - 1)
        es.append(varE / S**2 * f**2)
    k = len(rs)
    return sum(rs) / k, np.sqrt(sum(es)) / k, edges


def ratio(a, b):
    (va, ea, edges), (vb, eb, _) = a, b
    r = va / vb
    return r - 1, r * np.sqrt(ea / va**2 + eb / vb**2), edges


def chi2(r, e):
    ok = np.isfinite(r) & np.isfinite(e) & (e > 0)
    return float(np.sum((r[ok] / e[ok]) ** 2)), int(ok.sum())


XLAB = {"pt": r"$p_{T}^{V}$ (GeV)", "absy": r"$|Y^{V}|$", "mass": r"$m^{V}$ (GeV)"}
SEL = {
    "pt": r"$60<m<120$ GeV, $|Y|<2.5$",
    "absy": r"$60<m<120$ GeV, $p_T<60$ GeV",
    "mass": r"$|Y|<2.5$, all $p_T$",
}
XR = {"pt": (0.25, 300), "absy": (0, 5), "mass": (50, 200)}


def draw(ax, rel, err, edges, what, **kw):
    x = 0.5 * (edges[1:] + edges[:-1])
    if what == "pt":
        x[0] = 0.35
    ax.errorbar(x, 100 * rel, yerr=100 * err, xerr=None, fmt="o", ms=4, capsize=0, **kw)
    vis = (x >= XR[what][0]) & (x <= XR[what][1]) & np.isfinite(rel) & np.isfinite(err)
    lo, hi = np.min(100 * (rel - err)[vis]), np.max(100 * (rel + err)[vis])
    ax._yrange = (
        min(lo, getattr(ax, "_yrange", (lo, hi))[0]),
        max(hi, getattr(ax, "_yrange", (lo, hi))[1]),
    )


def finish(ax, what, ylabel, args, outdir, name, extra=None):
    ax.axhline(0, color="gray", lw=1)
    lo, hi = ax._yrange
    span = max(hi - lo, 0.05)
    ax.set_ylim(lo - 0.55 * span, hi + 0.6 * span)
    ax.set_xlabel(XLAB[what])
    ax.set_ylabel(ylabel)
    ax.set_xlim(*XR[what])
    if what == "pt":
        ax.set_xscale("log")
    ax.legend(
        loc="lower right",
        fontsize=14,
        title=SEL[what],
        title_fontsize=14,
        frameon=False,
    )
    if extra:
        ax.text(
            0.97, 0.95, extra, transform=ax.transAxes, ha="right", va="top", fontsize=13
        )
    plot_tools.add_decor(ax, args.title, args.subtitle, data=False, lumi=None, loc=2)
    plot_tools.save_pdf_and_png(outdir, name)
    output_tools.write_logfile(
        outdir, name, args=args, wd=os.path.dirname(os.path.abspath(__file__))
    )
    plt.close()


def main():
    args = parse_args()
    today = datetime.date.today().strftime("%y%m%d")
    outpath = args.outpath or os.path.expanduser(
        f"~/public_html/scetlib-cms/{today}_minnlo-sample-settings/"
    )
    outdir = output_tools.make_plot_dir(outpath)
    samples = {s: load(args.indir, s) for parts in PARTS.values() for s in parts}
    summary = {"samples": {}, "comparisons": {}}
    for s, d in samples.items():
        c, sm = d["counts"], d["sums"]
        summary["samples"][s] = dict(
            files=d["nfiles"],
            events=c["all"],
            w0=sorted(d["w0"]),
            excess_event_fraction=c["excess"] / c["all"],
            dropped_weight_fraction=sm["w_excess"] / sm["w_true"],
            monsters=c["monster"],
            monster_r=sorted(d["monster_r"], key=abs)[-10:],
            sign_weight_sum=sm["w_sign"],
            true_weight_sum=sm["w_true"],
        )

    for level, lname in [("gen", "pre-FSR"), ("lhe", "LHE")]:
        for what in ["pt", "absy", "mass"]:
            fig, ax = plt.subplots(figsize=(9, 6.5))
            txt = []
            for wname, label, col in [
                ("w_sign", "sign weights (WRemnants nominal)", "black"),
                ("w_true", "true weights (|r| < 1000)", "tab:red"),
            ]:
                rel, err, edges = ratio(
                    spectrum(samples, "NanoGen", level, wname, what),
                    spectrum(samples, "NanoAOD", level, wname, what),
                )
                c2, ndf = chi2(rel, err)
                summary["comparisons"][f"NanoGen/NanoAOD {lname} {what} {wname}"] = (
                    dict(
                        chi2=c2,
                        ndf=ndf,
                        rel=[float(x) for x in rel],
                        err=[float(x) for x in err],
                        edges=[float(x) for x in edges],
                    )
                )
                draw(ax, rel, err, edges, what, color=col, label=label)
                txt.append(f"{wname.replace('w_', '')}: $\\chi^2$/ndf = {c2:.0f}/{ndf}")
            finish(
                ax,
                what,
                f"NanoGen/NanoAOD $-$ 1 (%), {lname}",
                args,
                outdir,
                f"ratio_{what}_{level}",
                extra="\n".join(txt),
            )

            fig, ax = plt.subplots(figsize=(9, 6.5))
            for part, col in [("NanoAOD", "tab:blue"), ("NanoGen", "tab:orange")]:
                rel, err, edges = true_over_sign(samples, part, level, what)
                summary["comparisons"][f"{part} true/sign {lname} {what}"] = dict(
                    rel=[float(x) for x in rel],
                    err=[float(x) for x in err],
                    edges=[float(x) for x in edges],
                )
                draw(ax, rel, err, edges, what, color=col, label=part)
            finish(
                ax,
                what,
                f"true/sign $-$ 1 (%), {lname}",
                args,
                outdir,
                f"true_over_sign_{what}_{level}",
            )

    fig, ax = plt.subplots(figsize=(9, 6.5))
    for s, col in [
        ("NanoAOD", "tab:blue"),
        ("NanoGenMuMu", "tab:orange"),
        ("NanoGenEE", "tab:green"),
    ]:
        h = samples[s]["hists"]["log10absr"]
        hep.histplot(
            h.values() / samples[s]["counts"]["all"],
            h.axes[0].edges,
            ax=ax,
            color=col,
            label=s,
        )
    ax.set_yscale("log")
    ax.set_xlabel(r"$\log_{10}|w / w_0|$")
    ax.set_ylabel("fraction of events")
    ax.set_xlim(-0.5, 16)
    ax.legend(loc="upper right")
    plot_tools.add_decor(ax, args.title, args.subtitle, data=False, lumi=None, loc=2)
    plot_tools.save_pdf_and_png(outdir, "event_weight_spectrum")
    output_tools.write_logfile(
        outdir,
        "event_weight_spectrum",
        args=args,
        wd=os.path.dirname(os.path.abspath(__file__)),
    )
    plt.close()

    with open(f"{outdir}/summary.json", "w") as f:
        json.dump(summary, f, indent=1)
    for s, v in summary["samples"].items():
        logger.info(
            f"{s}: {v['events']:.4g} events, excess {100 * v['excess_event_fraction']:.3f}% of events, "
            f"dropped by sign weights {100 * v['dropped_weight_fraction']:.3f}% of the weight, "
            f"{v['monsters']} monsters, w0 {v['w0']}"
        )
    for k, v in summary["comparisons"].items():
        if "chi2" in v:
            logger.info(f"{k}: chi2/ndf = {v['chi2']:.1f}/{v['ndf']}")
    logger.info(f"wrote {outdir}")


if __name__ == "__main__":
    main()
