"""MC efficiencies of the muon in the triggering-muon slot, for DY m>50 (where the scale
factors are measured), DY 10-50, DY 2-10, Y(1S,2S,3S) and J/psi, in the binning of the 3D
tag-and-probe measurement (eta, pt, charge, uT).

Steps, in the order of the scale-factor chain:
  id:      P(medium ID | global high-purity muon with standalone track and the IP cut, loose ID)
  trigger: P(HLT and matched to the muon | ID)
  iso:     P(iso | ID, trigger)

Input: mz_dilepton.py output with --muonEfficiencyHists (histogram 'muonEff_trigMuon').

For each sample S and each variable v, two efficiencies are compared as a function of v:
  - eps_S: the efficiency measured in S;
  - eps_Z->S: the Z-pole (DY m>50) efficiency evaluated in each (eta, pt, charge, uT) bin and averaged
    with the population of S, sum_x N_S(x) eps_Z(x) / sum_x N_S(x) over the other variables.
Their ratio tests whether the efficiency depends only on (eta, pt, charge, uT): if it does, the Z-pole
efficiency map (and the scale factors measured with it) applies to S. Bins without Z events are
dropped from both.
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

# sample: (label, datasets, mll window in GeV, color)
SAMPLES = {
    "Z": (r"DY $m_{\mu\mu}$ 60-120", ["Zmumu_2016PostVFP"], (60, 120), "black"),
    "DY10to50": (
        r"DY 10-50, $m_{\mu\mu}$ 10-50",
        ["Zmumu10to50_2016PostVFP"],
        (10.5, 50),
        "#5790fc",
    ),
    "DY2to10": (
        r"DY 2-10, $m_{\mu\mu}$ 2-10.5",
        ["Zmumu2to10_2016PostVFP"],
        (2, 10.5),
        "#964a8b",
    ),
    "Upsilon": (
        r"$\Upsilon$(1S,2S,3S), $m_{\mu\mu}$ 9.2-10.5",
        [
            "Upsilon1SToMuMu_2016PostVFP",
            "Upsilon2SToMuMu_2016PostVFP",
            "Upsilon3SToMuMu_2016PostVFP",
        ],
        (9.2, 10.5),
        "#e42536",
    ),
    "JPsi": (
        r"J/$\psi$, $m_{\mu\mu}$ 2.95-3.25",
        ["JPsiToMuMu_2016PostVFP"],
        (2.95, 3.25),
        "#f89c20",
    ),
}
VARS = {"eta": r"$\eta^{\mu}$", "pt": r"$p_{T}^{\mu}$ (GeV)", "charge": "charge", "ut": r"$u_{T}$ (GeV)"}


def parse_args():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("infile", help="mz_dilepton.py output with isoEff_trigMuon")
    parser.add_argument("--outpath", default=None)
    parser.add_argument("--title", default="CMS")
    parser.add_argument("--subtitle", default="Work in progress")
    return parser.parse_args()


def default_outpath():
    today = datetime.date.today().strftime("%y%m%d")
    return os.path.expanduser(f"~/public_html/CMS/WMass/{today}_muonEfficiencyMC_quarkonia/")


def load(infile):
    """{sample: hist (eta, pt, charge, ut, passID, passTrigger, passIso)} summed over its datasets, in its mll window."""
    out = {}
    with h5py.File(infile, "r") as f:
        for s, (_, datasets, (lo, hi), _) in SAMPLES.items():
            h = None
            for d in datasets:
                r = ioutils.pickle_load_h5py(f[d])
                hd = r["output"]["muonEff_trigMuon"].get()
                hd = hd[{"mll": slice(hist.loc(lo), hist.loc(hi), hist.sum)}]
                # per-dataset normalisation to the cross section (the onia samples are summed)
                hd = hd * (r["dataset"]["xsec"] / r["weight_sum"])
                h = hd if h is None else h + hd
            out[s] = h
    return out


def eff_and_err(npass, ntot, w2pass, w2tot):
    with np.errstate(divide="ignore", invalid="ignore"):
        eff = npass / ntot
        w2fail = w2tot - w2pass
        err = np.sqrt(w2pass * (1 - eff) ** 2 + w2fail * eff**2) / ntot
    return eff, err


STEPS = {
    "id": r"P(ID)",
    "trigger": r"P(trigger | ID)",
    "iso": r"P(iso | ID, trigger)",
}
RATIO_RANGE = {"id": (0.96, 1.02), "trigger": (0.45, 1.1), "iso": (0.7, 1.08)}
YRANGE = {"id": (0.8, 1.04), "trigger": (0.25, 1.1), "iso": (0.45, 1.2)}


def arrays(h, step):
    """(n pass, n total, sum w2 pass, sum w2 total) vs (eta, pt, charge, ut) for an efficiency step."""
    v, w2 = h.values(flow=True), h.variances(flow=True)
    # axes: eta, pt, charge, ut, passID, passTrigger, passIso (boolean: index 1 = True)
    if step == "id":
        v, w2 = v.sum(axis=(5, 6)), w2.sum(axis=(5, 6))
    elif step == "trigger":
        v, w2 = v[..., 1, :, :].sum(axis=-1), w2[..., 1, :, :].sum(axis=-1)
    else:
        v, w2 = v[..., 1, 1, :], w2[..., 1, 1, :]
    return v[..., 1], v.sum(axis=-1), w2[..., 1], w2.sum(axis=-1)


def main():
    args = parse_args()
    outdir = output_tools.make_plot_dir(args.outpath or default_outpath())
    hs = load(args.infile)
    axes_names = ["eta", "pt", "charge", "ut"]
    lines = []
    for step, steplabel in STEPS.items():
        lines += plot_step(args, outdir, hs, axes_names, step, steplabel)
    text = "\n".join(lines)
    print(text)
    with open(os.path.join(outdir, "summary.md"), "w") as fo:
        fo.write(text + "\n")
    output_tools.write_logfile(outdir, "summary", args=args, wd=os.path.dirname(os.path.abspath(__file__)))


def plot_step(args, outdir, hs, axes_names, step, steplabel):
    zpass, ztot, zw2p, zw2t = arrays(hs["Z"], step)
    eps_z, _ = eff_and_err(zpass, ztot, zw2p, zw2t)
    valid_z = ztot > 0

    hZ = hs["Z"]
    summary = []
    for iv, var in enumerate(axes_names):
        ax_h = hZ.axes[var]
        flow_lo = 1 if ax_h.traits.underflow else 0
        n = ax_h.size
        edges = ax_h.edges
        others = tuple(i for i in range(4) if i != iv)

        fig, (ax, rax) = plt.subplots(
            2, 1, figsize=(9, 8), sharex=True, gridspec_kw={"height_ratios": [3, 1.3]}
        )
        for s, (label, _, _, color) in SAMPLES.items():
            spass, stot, sw2p, sw2t = arrays(hs[s], step)
            sel = valid_z & (stot > 0)
            sp = np.where(sel, spass, 0).sum(axis=others)
            st = np.where(sel, stot, 0).sum(axis=others)
            w2p = np.where(sel, sw2p, 0).sum(axis=others)
            w2t = np.where(sel, sw2t, 0).sum(axis=others)
            eps_s, err_s = eff_and_err(sp, st, w2p, w2t)
            with np.errstate(divide="ignore", invalid="ignore"):
                eps_zs = np.where(sel, stot * np.nan_to_num(eps_z), 0).sum(axis=others) / st
            sl = slice(flow_lo, flow_lo + n)
            eps_s, err_s, eps_zs = eps_s[sl], err_s[sl], eps_zs[sl]
            centers = 0.5 * (edges[1:] + edges[:-1])
            ax.errorbar(centers, eps_s, yerr=err_s, fmt="o", ms=4, color=color, label=label)
            if s != "Z":
                ax.stairs(eps_zs, edges, color=color, ls="--", lw=1.2)
                with np.errstate(divide="ignore", invalid="ignore"):
                    rax.errorbar(centers, eps_s / eps_zs, yerr=err_s / eps_zs, fmt="o", ms=4, color=color)
            if iv == 0:
                tot_s = eff_and_err(
                    np.where(sel, spass, 0).sum(),
                    np.where(sel, stot, 0).sum(),
                    np.where(sel, sw2p, 0).sum(),
                    np.where(sel, sw2t, 0).sum(),
                )
                tot_zs = (np.where(sel, stot * np.nan_to_num(eps_z), 0).sum()) / np.where(sel, stot, 0).sum()
                frac = np.where(sel, stot, 0).sum() / stot.sum()
                summary.append((s, label, tot_s[0], tot_s[1], tot_zs, frac))
        ax.plot([], [], color="gray", ls="--", label=r"DY $m_{\mu\mu}$ 60-120 map, sample population")
        ax.set_ylabel(f"MC $\\epsilon_{{\\mathrm{{{step}}}}}$ = {steplabel}")
        ax.set_ylim(*YRANGE[step])
        ax.legend(fontsize=12, loc="lower left", ncols=2, frameon=False)
        rax.axhline(1, color="gray", lw=1)
        rax.set_ylim(*RATIO_RANGE[step])
        rax.set_ylabel(r"$\epsilon_{S}$ / $\epsilon_{Z\to S}$")
        rax.set_xlabel(VARS[var])
        if var == "charge":
            rax.set_xticks(0.5 * (edges[1:] + edges[:-1]), ["-1", "+1"])
        plot_tools.add_decor(ax, args.title, args.subtitle, data=False, lumi=None, loc=2)
        name = f"{step}Eff_vs_{var}"
        plot_tools.save_pdf_and_png(outdir, name)
        output_tools.write_logfile(outdir, name, args=args, wd=os.path.dirname(os.path.abspath(__file__)))
        plt.close(fig)

    lines = [
        f"### {step}: {steplabel}",
        "",
        "| sample | eps_S | eps_Z->S (Z map, S population) | eps_S / eps_Z->S | fraction of S in bins with Z events |",
        "|---|---|---|---|---|",
    ]
    for s_, label, e, de, ezs, frac in summary:
        lines.append(f"| {s_} | {e:.4f} +- {de:.4f} | {ezs:.4f} | {e/ezs:.4f} | {frac:.4f} |")
    return lines + [""]


if __name__ == "__main__":
    main()
