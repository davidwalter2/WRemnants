"""MC trigger and isolation efficiencies of the selected muon in the single-muon W selection, for the
events that pass or fail the low-mass dimuon veto, compared with the W efficiency map.

Input: mw_with_mu_eta_pt.py --makeMCefficiency --noLowMassDimuonVeto --noScaleFactors, with the study
histograms of the worktree 261210_vetoEfficiency:
  yieldsForWeffMC_{pass,fail}Veto        eta, pt, ut, charge, passIso, passMT, passTrigger; ut as in the
                                         analysis (generated boson for W and Z/DY; 0 for the onia, whose
                                         muons are not prompt)
  yieldsForWeffMC_utPair_{pass,fail}Veto the same with ut from the generated muon pair where there is one
  yieldsForWeffMC_cat_{pass,fail}Veto    coarse eta, pt, ut (pair), passIso, passMT, passTrigger, and
                                         partner: 0 no generated partner muon, 1 partner pt < 3 GeV,
                                                  2 pt >= 3 GeV and |eta| >= 2.4, 3 pt >= 3 GeV and |eta| < 2.4
                                         prod:    0 direct (or no onium), 1 from chi, 2 from a higher 3S1 state

Efficiencies: trigger = P(trigger | selection), iso = P(iso | trigger), trigiso = P(trigger, iso | selection),
where "selection" is the W selection without the trigger and isolation requirements.
For each sample S the efficiency is compared with the W map in (eta, pt, ut, charge) averaged over the
population of S: eps_S / eps_W->S. This is 1 if the efficiency depends on the event only through these
variables, the assumption behind applying the scale factors measured at the Z to all samples.
"""

import argparse
import datetime
import os

import h5py
import hist
import matplotlib.pyplot as plt
import mplhep as hep
import numpy as np

from wums import ioutils, logging, output_tools, plot_tools

hep.style.use(hep.style.ROOT)
logger = logging.child_logger(__name__)

_Y = "Upsilon{}SToMuMu_2016PostVFP"
SAMPLES = {
    "W": (r"W$\to\mu\nu$", ["Wplusmunu_2016PostVFP", "Wminusmunu_2016PostVFP"]),
    "Z": (r"DY $m>50$", ["Zmumu_2016PostVFP"]),
    "DY10to50": (r"DY 10-50", ["Zmumu10to50_2016PostVFP"]),
    "DY2to10": (r"DY 2-10", ["Zmumu2to10_2016PostVFP"]),
    "DY0p2to2": (r"DY 0.2-2", ["Zmumu0p2to2_2016PostVFP"]),
    "Upsilon1S": (r"$\Upsilon$(1S)", [_Y.format(1)]),
    "Upsilon2S": (r"$\Upsilon$(2S)", [_Y.format(2)]),
    "Upsilon3S": (r"$\Upsilon$(3S)", [_Y.format(3)]),
    "JPsi": (r"J/$\psi$", ["JPsiToMuMu_2016PostVFP"]),
    "Psi2S": (r"$\psi$(2S)", ["Psi2SToMuMu_2016PostVFP"]),
}
REBIN = {"eta": 4, "ut": 2}
STEPS = {
    "trigger": "P(trigger)",
    "iso": "P(iso | trigger)",
    "trigiso": "P(trigger, iso)",
}
VETO = {"all": "before the veto", "fail": "vetoed", "pass": "after the veto"}
PARTNER = ["no generated partner", "partner $p_T<3$ GeV", r"partner $|\eta|>2.4$", r"partner $p_T>3$ GeV, $|\eta|<2.4$"]
PROD = ["direct", r"from $\chi$", "from higher S"]


def parse_args():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("infile")
    parser.add_argument("--minNeff", type=float, default=10, help="Effective W events a map bin needs")
    parser.add_argument("--outpath", default=None)
    parser.add_argument("--title", default="CMS")
    parser.add_argument("--subtitle", default="Work in progress")
    return parser.parse_args()


def load(f, sample, histname):
    """Sum of the datasets of a sample, normalised to the cross section."""
    h = None
    for d in SAMPLES[sample][1]:
        r = ioutils.pickle_load_h5py(f[d])
        hd = r["output"][histname].get()
        hd = hd * (r["dataset"]["xsec"] / r["weight_sum"])
        h = hd if h is None else h + hd
    # coarser eta and uT bins than the scale factors (0.4 in eta, 10 GeV in uT) for a populated W map
    for name, n in REBIN.items():
        if name in h.axes.name and h.axes[name].size % n == 0 and h.axes[name].size > 15:
            h = h[{name: slice(None, None, hist.rebin(n))}]
    return h


def pass_total(h, step, mt, variances=False):
    """(pass, total) over the non-flag axes (flow included). mt: 'all' or 'SR' (passMT)."""
    names = [a.name for a in h.axes]
    v = h.variances(flow=True) if variances else h.values(flow=True)
    # flags to the end, in the order passIso, passMT, passTrigger
    for i, n in enumerate(("passIso", "passMT", "passTrigger")):
        v = np.moveaxis(v, names.index(n), -1)
        names.append(names.pop(names.index(n)))
    v = v[..., 1, :] if mt == "SR" else v.sum(axis=-2)  # -> (..., passIso, passTrigger)
    if step == "trigger":
        return v[..., 1].sum(axis=-1), v.sum(axis=(-1, -2))
    if step == "iso":
        return v[..., 1, 1], v[..., 1].sum(axis=-1)
    if step == "trigiso":
        return v[..., 1, 1], v.sum(axis=(-1, -2))
    raise ValueError(step)


def closure(hs, hw, step, mt, min_neff):
    """Efficiency of S, its binomial error, ratio to the W map and its error, coverage."""
    sp, st = pass_total(hs, step, mt)
    sw2p, sw2t = pass_total(hs, step, mt, variances=True)
    wp, wt = pass_total(hw, step, mt)
    _, ww2t = pass_total(hw, step, mt, variances=True)
    with np.errstate(divide="ignore", invalid="ignore"):
        eps_w = np.nan_to_num(wp / wt)
        neff = np.nan_to_num(wt**2 / ww2t)
    sel = (neff >= min_neff) & (st > 0)
    tot, npass = st[sel].sum(), sp[sel].sum()
    if tot <= 0:
        return np.nan, np.nan, np.nan, np.nan, 0.0
    eff = npass / tot
    err = np.sqrt(sw2p[sel].sum() * (1 - eff) ** 2 + (sw2t[sel].sum() - sw2p[sel].sum()) * eff**2) / tot
    pred = (st[sel] * eps_w[sel]).sum() / tot
    return eff, err, eff / pred, err / pred, tot / st.sum()


def main():
    args = parse_args()
    today = datetime.date.today().strftime("%y%m%d")
    outdir = output_tools.make_plot_dir(
        args.outpath
        or os.path.expanduser(f"~/public_html/CMS/WMass/{today}_muonEfficiencyMC_lowMassDimuonVeto/")
    )
    wd = os.path.dirname(os.path.abspath(__file__))
    lines = []
    results = {}
    with h5py.File(args.infile, "r") as f:
        hists = {}
        for s in SAMPLES:
            for tag in ("", "_utPair", "_cat"):
                hp = load(f, s, f"yieldsForWeffMC{tag}_passVeto")
                hf = load(f, s, f"yieldsForWeffMC{tag}_failVeto")
                hists[s, tag] = {"pass": hp, "fail": hf, "all": hp + hf}

    for tag, title in (
        ("", "uT as in the analysis (generated boson; 0 for the onia)"),
        ("_utPair", "uT from the generated muon pair"),
    ):
        hw = hists["W", tag]["pass"]
        for mt in ("all", "SR"):
            lines += [f"## W map in (eta, pt, uT, charge), {title}; " + ("all mT" if mt == "all" else "mT > 40 GeV"), ""]
            for step in STEPS:
                lines += [
                    f"### {step}: {STEPS[step]}",
                    "",
                    "| sample | vetoed fraction | " + " | ".join(f"eff {VETO[v]} | ratio to W map" for v in VETO) + " |",
                    "|---|---|" + "---|---|" * len(VETO),
                ]
                for s in SAMPLES:
                    _, tall = pass_total(hists[s, tag]["all"], "trigger", mt)
                    _, tfail = pass_total(hists[s, tag]["fail"], "trigger", mt)
                    row = [f"{100 * tfail.sum() / tall.sum():.1f}%"]
                    for v in VETO:
                        eff, err, ratio, rerr, cov = closure(hists[s, tag][v], hw, step, mt, args.minNeff)
                        results[tag, mt, step, s, v] = (eff, err, ratio, rerr, cov)
                        row += [
                            f"{eff:.3f} ± {err:.3f}",
                            f"{ratio:.3f} ± {rerr:.3f}" + (f" ({100 * cov:.0f}%)" if cov < 0.98 else ""),
                        ]
                    lines.append(f"| {s} | " + " | ".join(row) + " |")
                lines.append("")

    # breakdown of the events after the veto by the generated partner and by the origin of the onium
    hw_ref = hists["W", "_cat"]["pass"][{"partner": sum, "prod": sum}]
    for axis, labels in (("partner", PARTNER), ("prod", PROD)):
        other = "prod" if axis == "partner" else "partner"
        lines += [f"## After the veto, by {axis} (coarse W map in eta, pt, uT from the pair; all mT)", ""]
        lines += [
            "| sample | category | fraction | "
            + " | ".join(f"{STEPS[st]} | ratio to W map" for st in STEPS)
            + " |",
            "|---|---|---|" + "---|---|" * len(STEPS),
        ]
        for s in SAMPLES:
            if s == "W" or (axis == "prod" and not any(k in s for k in ("Upsilon", "Psi"))):
                continue
            hs = hists[s, "_cat"]["pass"][{other: sum}]
            tot = hs.sum(flow=True).value
            for i, lab in enumerate(labels):
                hi = hs[{axis: i}]
                frac = hi.sum(flow=True).value / tot if tot else 0
                if frac < 0.005:
                    continue
                row = [lab.replace("$", ""), f"{100 * frac:.1f}%"]
                for step in STEPS:
                    eff, err, ratio, rerr, cov = closure(hi, hw_ref, step, "all", args.minNeff)
                    results["cat", axis, step, s, i] = (eff, err, ratio, rerr, frac)
                    row += [f"{eff:.3f} ± {err:.3f}", f"{ratio:.3f} ± {rerr:.3f}"]
                lines.append(f"| {s} | " + " | ".join(row) + " |")
        lines.append("")

    text = "\n".join(lines)
    print(text)
    with open(os.path.join(outdir, "summary.md"), "w") as fo:
        fo.write(text + "\n")
    output_tools.write_logfile(outdir, "summary", args=args, wd=wd)

    # summary figures: ratio to the W map per sample, before the veto, vetoed, after the veto
    samples = [s for s in SAMPLES if s != "W"]
    x = np.arange(len(samples))
    style = {"all": ("o", "#9c9ca1", "none"), "fail": ("s", "#5790fc", "none"), "pass": ("D", "#e42536", "full")}
    for tag, mt, name in (("", "all", "ratioToW_analysisUt"), ("", "SR", "ratioToW_analysisUt_SR"), ("_utPair", "all", "ratioToW_pairUt")):
        fig, axs = plt.subplots(len(STEPS), 1, figsize=(10, 3.2 * len(STEPS) + 1.5), sharex=True)
        for ax, step in zip(axs, STEPS):
            for iv, v in enumerate(VETO):
                marker, color, fill = style[v]
                vals = np.array([results[tag, mt, step, s, v][2] for s in samples])
                errs = np.array([results[tag, mt, step, s, v][3] for s in samples])
                ax.errorbar(
                    x + 0.18 * (iv - 1), vals, yerr=errs, fmt=marker, ms=7, color=color,
                    fillstyle=fill, label=VETO[v],
                )
            ax.axhline(1, color="gray", lw=1)
            ax.set_ylabel(f"{STEPS[step]}\n" + r"$\epsilon_S$ / $\epsilon_{W\to S}$", fontsize=15)
            ax.set_ylim(0.45, 1.12)
            ax.grid(axis="y", alpha=0.3)
        axs[-1].set_xticks(x, [SAMPLES[s][0] for s in samples], rotation=30, ha="right", fontsize=15)
        axs[0].legend(fontsize=14, ncols=3, loc="lower left", frameon=False)
        axs[1].text(
            0.02, 0.08,
            ("$u_T$ as in the analysis" if tag == "" else "$u_T$ from the generated pair")
            + (", $m_T>40$ GeV" if mt == "SR" else ", all $m_T$"),
            transform=axs[1].transAxes, ha="left", fontsize=14,
        )
        plot_tools.add_decor(axs[0], args.title, args.subtitle, data=False, lumi=None, loc=0)
        plot_tools.save_pdf_and_png(outdir, name)
        output_tools.write_logfile(outdir, name, args=args, wd=wd)
        plt.close(fig)


if __name__ == "__main__":
    main()
