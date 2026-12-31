#!/usr/bin/env python3
"""MET and mT(tag, MET) in the in-situ Z fail categories, by number of nonprompt muons in the pair.

Input: the histograms of 261228_insitu_metmt (mz_dilepton.py --insituMassStudy tags with a replaced booking, see run_tagiso.py there).
"""

import argparse
import os

import h5py
import matplotlib.pyplot as plt
import mplhep as hep
import numpy as np

from wremnants.utilities.styles import styles
from wums import ioutils, logging, output_tools, plot_tools

hep.style.use(hep.style.ROOT)
logger = logging.child_logger(__name__)

BASE = "/ceph/submit/data/user/d/david_w/WMassAnalysis/histmaker_results/261228_insitu_metmt"
CATS = {"nominal": "pass", "failIso": "fail iso", "failHLT": "fail HLT", "failID": "fail ID"}
COL = styles.process_colors
# key: label, colour, (groups, numbers of nonprompt muons)
STACK = {
    "qcd": ("QCD", COL["QCD"], ["QCD"], (1, 2)),
    "w": ("W (nonprompt)", COL["W"], ["W"], (1, 2)),
    "top": ("Top (nonprompt)", COL["NonpromptTop"], ["Top"], (1, 2)),
    "other_np": ("Other nonprompt", COL["Diboson"], ["Z", "Ztautau", "EW"], (1, 2)),
    "prompt_ew": ("Top, VV, $\\tau\\tau$, $\\gamma$-ind. (prompt)", COL["Top"], ["Top", "Ztautau", "EW", "W"], (0,)),
    "z": ("Z (prompt)", COL["Z"], ["Z"], (0,)),
}


def group(k):
    for a, b in (("Zmumu", "Z"), ("Ztautau", "Ztautau"), ("Wplus", "W"), ("Wminus", "W"), ("QCD", "QCD"), ("TT", "Top"), ("Single", "Top")):
        if k.startswith(a):
            return b
    return "EW"


def load(base):
    """(category, group) -> [values, variances] on met, mt (with overflow added to the last bin), tagIso, probeIso, mll, sign(, nNonprompt)"""
    out, raw, lumi = {}, [], None
    for t in ("data", "z", "w", "top", "ewk", "otherdy", "qcd"):
        with h5py.File(f"{base}/hist/mz_dilepton_{t}.hdf5") as f:
            for k in f:
                if k.startswith("meta"):
                    continue
                r = ioutils.pickle_load_h5py(f[k])
                if r["dataset"]["is_data"]:
                    lumi = r["lumi"]
                raw.append((k, r, {n: h.get() for n, h in r["output"].items() if n.removesuffix("_pf") in CATS}))
    for k, r, hs in raw:
        data = r["dataset"]["is_data"]
        sc = 1 if data else lumi * 1000 * r["dataset"]["xsec"] * r.get("gen_filter_eff", 1) / r["weight_sum"]
        for n, h in hs.items():
            v = h.values(flow=True) * sc
            w = v if data else h.variances(flow=True) * sc**2
            arr = []
            for x in (v, w):
                for ax in (0, 1):
                    x = np.moveaxis(x, ax, 0)
                    y = x[:-1].copy()
                    y[-1] += x[-1]
                    x = np.moveaxis(y, 0, ax)
                arr.append(x)
            key = (n, "data" if data else group(k))
            out[key] = out[key] + np.array(arr) if key in out else np.array(arr)
    return out, lumi


def spectrum(H, cat, groups, nnp, var, sign, tag, rebin=1):
    tot = 0
    for g in groups:
        a = H[cat, g][:, :, :, tag, :, :, sign]
        if nnp is not None:
            a = a[..., list(nnp)]
        x = np.moveaxis(a, 1 + ("met", "mt").index(var), 1)
        tot = tot + x.reshape(2, x.shape[1], -1).sum(-1)
    return tot.reshape(2, -1, rebin).sum(-1)


def main():
    p = argparse.ArgumentParser()
    p.add_argument("--base", default=BASE)
    p.add_argument("--outpath", default=os.path.expanduser("~/public_html/CMS/WMass/261228_insitu_metmt"))
    p.add_argument("--pf", action="store_true", help="raw PF MET instead of DeepMETPVRobust")
    args = p.parse_args()
    H, lumi = load(args.base)
    outdir = output_tools.make_plot_dir(args.outpath)
    suf = "_pf" if args.pf else ""
    met = "PF $p_\\mathrm{T}^\\mathrm{miss}$" if args.pf else "$p_\\mathrm{T}^\\mathrm{miss}$"
    xlab = {"met": met + " (GeV)", "mt": "$m_\\mathrm{T}$(tag, " + met + ") (GeV)"}
    tags = {"": slice(None), "_tagIso": slice(0, 1), "_tagNonIso": slice(1, 3)}

    def save(fig, name):
        plot_tools.save_pdf_and_png(outdir, name)
        output_tools.write_logfile(outdir, name, args=args, wd=os.path.dirname(os.path.abspath(__file__)))
        plt.close(fig)

    for cat, clab in CATS.items():
        c = cat + suf
        for var in ("met", "mt"):
            for tname, tag in tags.items():
                tlab = {"": "", "_tagIso": ", isolated tag", "_tagNonIso": ", non-isolated tag"}[tname]
                for s, sign in enumerate(("OS", "SS")):
                    rb = 1 if s == 0 else 2
                    e = np.linspace(0, 200, 40 // rb + 1)
                    d = spectrum(H, c, ["data"], None, var, s, tag, rb)
                    comp = {k: spectrum(H, c, g, n, var, s, tag, rb) for k, (_, _, g, n) in STACK.items()}
                    tot = sum(comp.values())
                    for log in ((True, False) if s == 0 else (False,)):
                        fig, (ax, rx) = plt.subplots(2, 1, figsize=(9, 9), sharex=True, gridspec_kw=dict(height_ratios=[3, 1], hspace=0.06))
                        hep.histplot([x[0] for x in comp.values()], e, stack=True, histtype="fill", ax=ax, color=[STACK[k][1] for k in comp], label=[STACK[k][0] for k in comp])
                        hep.histplot(d[0], e, yerr=np.sqrt(d[1]), histtype="errorbar", color="black", ax=ax, label="Data")
                        ax.set_ylabel(f"Events / {5*rb} GeV")
                        ax.set_xlabel("")
                        if log:
                            ax.set_yscale("log")
                            ax.set_ylim(max(0.3, tot[0][tot[0] > 0].min() * 0.2), tot[0].max() * 300)
                        else:
                            ax.set_ylim(0, 1.9 * max(tot[0].max(), d[0].max(), 1))
                        h, l = ax.get_legend_handles_labels()
                        ax.legend(h[::-1], l[::-1], ncol=2, fontsize=14, loc="upper right")
                        ax.text(0.03, 0.74, f"{sign}, {clab}{tlab}", transform=ax.transAxes, fontsize=16, va="top")
                        ok = tot[0] > 0
                        with np.errstate(all="ignore"):
                            rx.fill_between(e, *[np.append(y, y[-1]) for y in (np.where(ok, 1 - np.sqrt(tot[1]) / tot[0], 1), np.where(ok, 1 + np.sqrt(tot[1]) / tot[0], 1))], step="post", color="silver", label="MC stat.")
                            rx.errorbar((e[1:] + e[:-1]) / 2, np.where(ok, d[0] / tot[0], np.nan), yerr=np.where(ok, np.sqrt(d[1]) / tot[0], 0), fmt="o", color="black", ms=5)
                        rx.axhline(1, color="grey", lw=1)
                        rx.set_ylim(0.5, 1.5)
                        rx.set_xlim(0, 200)
                        rx.set_ylabel("Data / MC")
                        rx.set_xlabel(xlab[var])
                        plot_tools.add_decor(ax, "CMS", "Work in progress", data=True, lumi=round(float(lumi), 1), loc=0)
                        save(fig, f"stack_{cat}_{var}_{sign}{tname}{suf}{'' if log or s else '_lin'}")
                if cat == "nominal":
                    continue
                fig, ax = plt.subplots(figsize=(9, 7))
                e = np.linspace(0, 200, 21)
                top = 0
                for lab, col, g, n, ls in (
                    ("0 nonprompt: Z", COL["Z"], ["Z"], (0,), "-"),
                    ("1 nonprompt: W", COL["W"], ["W"], (1,), "-"),
                    ("1 nonprompt: top", COL["NonpromptTop"], ["Top"], (1,), "-"),
                    ("2 nonprompt: QCD", COL["QCD"], ["QCD"], (2,), "--"),
                ):
                    x = spectrum(H, c, g, n, var, 0, tag, 2)
                    if x[0].sum() <= 0:
                        continue
                    y, dy = x[0] / x[0].sum(), np.sqrt(x[1]) / x[0].sum()
                    top = max(top, y.max())
                    hep.histplot(y, e, yerr=dy, ax=ax, color=col, label=lab, lw=2.5, ls=ls)
                ax.set_xlim(0, 200)
                ax.set_ylim(0, 1.5 * top)
                ax.set_xlabel(xlab[var])
                ax.set_ylabel("Fraction of events / 10 GeV")
                ax.legend(fontsize=17, loc="upper right")
                ax.text(0.03, 0.96, f"OS, {clab}{tlab}", transform=ax.transAxes, fontsize=16, va="top")
                plot_tools.add_decor(ax, "CMS", "Work in progress", data=False, lumi=None, loc=0)
                save(fig, f"shape_{cat}_{var}{tname}{suf}")

    # numbers
    print(f"lumi {lumi}")
    for cat in CATS:
        c = cat + suf
        d = [int(H[c, "data"][0][..., s].sum()) for s in (0, 1)]
        print(f"\n{cat}: data OS {d[0]} SS {d[1]}")
        for g, n in (("Z", 0), ("Z", 1), ("Z", 2), ("W", 1), ("W", 2), ("Top", 0), ("Top", 1), ("Top", 2), ("QCD", 0), ("QCD", 1), ("QCD", 2)):
            for tname, tag in (("all", slice(None)), ("tagIso", slice(0, 1))):
                a = H[c, g][:, :, :, tag, :, :, 0, n]
                t = a[0].sum()
                if t < 1:
                    continue
                me, mt = a[0].sum((1, 2, 3, 4)), a[0].sum((0, 2, 3, 4))
                print(f"  {g:4s} nNP={n} {tname:7s} OS {t:10.1f}+-{a[1].sum()**.5:6.1f} | MET>30/40/50: {me[6:].sum()/t:.3f} {me[8:].sum()/t:.3f} {me[10:].sum()/t:.3f} | mT>40/50/60: {mt[8:].sum()/t:.3f} {mt[10:].sum()/t:.3f} {mt[12:].sum()/t:.3f}")
        for lab, sel in (("mT<20", (slice(None), slice(0, 4))), ("mT>40", (slice(None), slice(8, None))), ("mT>60", (slice(None), slice(12, None))), ("MET>40", (slice(8, None), slice(None)))):
            for s, sn in enumerate(("OS", "SS")):
                y = lambda g, n: H[c, g][0][sel][:, :, 0:1, :, :, s][..., n].sum() if n is not None else H[c, g][0][sel][:, :, 0:1, :, :, s].sum()
                np_ = {g: y(g, slice(1, 3)) for g in ("QCD", "W", "Top")}
                np_["other"] = sum(y(g, slice(1, 3)) for g in ("Z", "Ztautau", "EW"))
                pr = sum(y(g, slice(0, 1)) for g in ("Z", "Ztautau", "EW", "Top", "W"))
                tot = sum(np_.values()) + pr
                print(f"  isolated tag, {lab:7s} {sn} data {y('data', None):9.0f} prompt {pr:11.1f} (Z {y('Z', slice(0,1)):.0f})", {k: round(float(v), 1) for k, v in np_.items()}, f"NP frac {100*sum(np_.values())/tot:.2f}% data/MC {y('data', None)/tot:.3f}")


if __name__ == "__main__":
    main()
