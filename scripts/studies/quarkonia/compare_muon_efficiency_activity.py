"""Which variables make the MC trigger and isolation efficiencies of a muon independent of the event
topology, so that efficiencies (and scale factors) measured at the Z pole can be transferred?

Input: mz_dilepton.py output with --muonEfficiencyHists. Histograms (muons passing the medium ID):
  muonEffActivity_trigMuon: eta, pt, ut, passTrigger, passIso, mll, dRll, jetActivity
  muonEffLocal_trigMuon:    eta, pt, ut, passTrigger, passIso, mll, jetActivity, dRhad, outActivity
with
  ut           muon pt projected on the reconstructed dimuon pt;
  dRll         distance between the two muons;
  jetActivity  Muon_jetRelIso (jet pt / muon pt - 1, PF isolation without a matched jet) minus the second
               muon if it is in the same jet: the non-muon activity in the jet of the muon;
  dRhad        distance between the muon and the hadronic rest of its jet (overflow: no jet or no rest);
  outActivity  muon-subtracted raw pt of the other jets within dR < 1 of the muon, over the muon pt.

For each sample S, step (trigger = P(trigger | ID), iso = P(iso | ID, trigger)) and Z map M:
  eps_S(v)    measured efficiency vs v;
  eps_Z->S(v) the Z-pole efficiency in each bin of the map variables M, averaged with the population of S.
If eps_S / eps_Z->S is 1, the efficiency depends on the event only through the variables of M. Bins
without Z events are dropped.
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

SAMPLES = {
    "Z": (r"DY $m_{\mu\mu}$ 60-120", ["Zmumu_2016PostVFP"], (60, 120), "black"),
    "DY10to50": (r"DY 10-50", ["Zmumu10to50_2016PostVFP"], (10.5, 50), "#5790fc"),
    "DY2to10": (r"DY 2-10", ["Zmumu2to10_2016PostVFP"], (2, 10.5), "#964a8b"),
    "Upsilon": (
        r"$\Upsilon$(1S,2S,3S)",
        [
            "Upsilon1SToMuMu_2016PostVFP",
            "Upsilon2SToMuMu_2016PostVFP",
            "Upsilon3SToMuMu_2016PostVFP",
        ],
        (9.2, 10.5),
        "#e42536",
    ),
    "JPsi": (r"J/$\psi$", ["JPsiToMuMu_2016PostVFP"], (2.95, 3.25), "#f89c20"),
}
STEPS = {
    "trigger": "P(trigger | ID)",
    "iso": "P(iso | ID, trigger)",
    "isonotrig": "P(iso | ID)",
    "trigiso": "P(trigger, iso | ID)",
}
YLIM = {"trigger": (0.3, 1.2), "iso": (0.6, 1.15), "isonotrig": (0.6, 1.15), "trigiso": (0.3, 1.2)}
LABELS = {
    "eta": r"$\eta^{\mu}$",
    "pt": r"$p_{T}^{\mu}$ (GeV)",
    "ut": r"$u_{T}$ (GeV)",
    "dRll": r"$\Delta R(\mu,\mu)$",
    "jetActivity": r"jet activity (jet $p_T$ / $p_T^{\mu}$ - 1, without the second muon)",
    "dRhad": r"$\Delta R$(muon, hadronic rest of its jet)",
    "outActivity": r"activity of other jets within $\Delta R<1$ ($\Sigma p_T$ / $p_T^{\mu}$)",
}
SHORT = {
    "eta": r"\eta",
    "pt": r"p_T",
    "ut": r"u_T",
    "dRll": r"\Delta R_{\mu\mu}",
    "jetActivity": r"\mathrm{act}",
    "dRhad": r"\Delta R_{\mathrm{had}}",
    "outActivity": r"\mathrm{act}_{\mathrm{out}}",
}


def parse_args():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("infile")
    parser.add_argument("--hist", default="muonEffActivity_trigMuon")
    parser.add_argument(
        "--maps",
        nargs="+",
        default=["eta,pt,ut", "eta,pt,ut,jetActivity"],
        help="Z maps to test: comma-separated axis names each",
    )
    parser.add_argument(
        "--vars",
        nargs="+",
        default=["dRll", "jetActivity", "ut", "pt"],
        help="Variables the closure is plotted against",
    )
    parser.add_argument(
        "--steps", nargs="+", default=["trigger", "iso"], choices=list(STEPS)
    )
    parser.add_argument("--outpath", default=None)
    parser.add_argument("--title", default="CMS")
    parser.add_argument("--subtitle", default="Work in progress")
    return parser.parse_args()


def load(infile, histname="muonEffActivity_trigMuon"):
    out = {}
    with h5py.File(infile, "r") as f:
        for s, (_, datasets, (lo, hi), _) in SAMPLES.items():
            h = None
            for d in datasets:
                r = ioutils.pickle_load_h5py(f[d])
                hd = r["output"][histname].get()
                edges = hd.axes["mll"].edges
                i0, i1 = np.searchsorted(edges, lo), np.searchsorted(edges, hi)
                assert np.isclose(edges[i0], lo) and np.isclose(edges[i1], hi), (lo, hi)
                hd = hd[{"mll": slice(int(i0), int(i1), hist.sum)}]
                hd = hd * (r["dataset"]["xsec"] / r["weight_sum"])
                h = hd if h is None else h + hd
            out[s] = h
    return out


def dims(h):
    """The axes left after the pass/fail axes are removed, in the order of the arrays of arrays()."""
    return [a.name for a in h.axes if a.name not in ("passTrigger", "passIso")]


def arrays(h, step, variances=False):
    """(pass, total) vs dims(h), flow bins included; sums of weights, or of squared weights with
    variances=True."""
    names = [a.name for a in h.axes]
    v = h.variances(flow=True) if variances else h.values(flow=True)
    it, ii = names.index("passTrigger"), names.index("passIso")
    if step == "trigiso":
        # both required, relative to all
        p = np.take(np.take(v, 1, axis=max(it, ii)), 1, axis=min(it, ii))
        return p, v.sum(axis=(it, ii))
    if step == "trigger":
        # integrate the isolation, then split by the trigger
        v = v.sum(axis=ii)
        ax = it - (1 if ii < it else 0)
    elif step == "iso":
        # require the trigger, then split by the isolation
        v = np.take(v, 1, axis=it)
        ax = ii - (1 if it < ii else 0)
    elif step == "isonotrig":
        # integrate the trigger, then split by the isolation
        v = v.sum(axis=it)
        ax = ii - (1 if it < ii else 0)
    else:
        raise ValueError(step)
    return np.take(v, 1, axis=ax), v.sum(axis=ax)


def z_prediction(zp, zt, st, mapvars, alldims):
    """Z-map efficiency in the map variables, broadcast to all dims; and where the Z map is defined."""
    other = tuple(i for i, d in enumerate(alldims) if d not in mapvars)
    zp_m = zp.sum(axis=other, keepdims=True)
    zt_m = zt.sum(axis=other, keepdims=True)
    with np.errstate(divide="ignore", invalid="ignore"):
        eps = zp_m / zt_m
    valid = np.broadcast_to(zt_m > 0, st.shape)
    return np.broadcast_to(np.nan_to_num(eps), st.shape), valid


def plot_edges(ax_h):
    """Bin edges including the flow bins, drawn with the width of their neighbour."""
    edges = list(ax_h.edges)
    if ax_h.traits.underflow:
        edges = [edges[0] - (edges[1] - edges[0])] + edges
    if ax_h.traits.overflow:
        edges = edges + [edges[-1] + (edges[-1] - edges[-2])]
    return np.array(edges)


def main():
    args = parse_args()
    today = datetime.date.today().strftime("%y%m%d")
    outpath = args.outpath or os.path.expanduser(
        f"~/public_html/CMS/WMass/{today}_muonEfficiencyMC_activity/"
    )
    outdir = output_tools.make_plot_dir(outpath)
    hs = load(args.infile, args.hist)
    hZ = hs["Z"]
    alldims = dims(hZ)
    maps = {m: m.split(",") for m in args.maps}
    for mv in maps.values():
        assert all(v in alldims for v in mv), (mv, alldims)
    wd = os.path.dirname(os.path.abspath(__file__))
    lines = []
    for step in args.steps:
        steplabel = STEPS[step]
        zp, zt = arrays(hZ, step)
        lines += [
            f"### {step}: {steplabel}",
            "",
            "eps_S / eps_Z->S for the Z map in the given variables",
            "",
            "| sample | eps_S | " + " | ".join(maps) + " |",
            "|---|---|" + "---|" * len(maps),
        ]
        for s in SAMPLES:
            if s == "Z":
                continue
            sp, st = arrays(hs[s], step)
            row = [f"{sp.sum() / st.sum():.4f}"]
            for mv in maps.values():
                eps_zm, valid = z_prediction(zp, zt, st, mv, alldims)
                sel = valid & (st > 0)
                frac = np.where(sel, st, 0).sum() / st.sum()
                row.append(
                    f"{np.where(sel, sp, 0).sum() / np.where(sel, st * eps_zm, 0).sum():.4f}"
                    + (f" ({100 * frac:.1f}% in Z bins)" if frac < 0.995 else "")
                )
            lines.append(f"| {s} | " + " | ".join(row) + " |")
        lines.append("")
        # efficiency and population of each candidate variable, to see how degenerate it is
        for var in alldims:
            if var in ("eta", "pt"):
                continue
            iv = alldims.index(var)
            others = tuple(i for i in range(len(alldims)) if i != iv)
            lines.append(f"{step} efficiency (population) per {var} bin, flow bins included:")
            lines.append("")
            for s in ["Z", "Upsilon", "JPsi"]:
                sp, st = arrays(hs[s], step)
                with np.errstate(divide="ignore", invalid="ignore"):
                    e = sp.sum(axis=others) / st.sum(axis=others)
                pop = st.sum(axis=others) / st.sum()
                lines.append(
                    f"- {s}: " + ", ".join(f"{a:.3f} ({b:.3f})" for a, b in zip(e, pop))
                )
            lines.append("")

        for var in args.vars:
            if var not in alldims:
                continue
            iv = alldims.index(var)
            ax_h = hZ.axes[var]
            edges = plot_edges(ax_h)
            centers = 0.5 * (edges[1:] + edges[:-1])
            others = tuple(i for i in range(len(alldims)) if i != iv)
            fig, axs = plt.subplots(
                len(maps), 1, figsize=(9, 2.2 + 2.9 * len(maps)), sharex=True, squeeze=False
            )
            axs = axs[:, 0]
            for im, (mname, mvars) in enumerate(maps.items()):
                rax = axs[im]
                for s, (label, _, _, color) in SAMPLES.items():
                    if s == "Z" and var in mvars:
                        continue
                    sp, st = arrays(hs[s], step)
                    sw2p, sw2t = arrays(hs[s], step, variances=True)
                    eps_zm, valid = z_prediction(zp, zt, st, mvars, alldims)
                    sel = valid & (st > 0)
                    meas = np.where(sel, sp, 0).sum(axis=others)
                    tot = np.where(sel, st, 0).sum(axis=others)
                    pred = np.where(sel, st * eps_zm, 0).sum(axis=others)
                    w2p = np.where(sel, sw2p, 0).sum(axis=others)
                    w2f = np.where(sel, sw2t - sw2p, 0).sum(axis=others)
                    with np.errstate(divide="ignore", invalid="ignore"):
                        ratio = meas / pred
                        eps = meas / tot
                        # binomial error of the measured efficiency, the Z map taken as exact
                        err = np.sqrt(w2p * (1 - eps) ** 2 + w2f * eps**2) / pred
                    rax.errorbar(
                        centers, ratio, yerr=err, fmt="o", ms=4, color=color, label=label
                    )
                rax.axhline(1, color="gray", lw=1)
                rax.set_ylim(*YLIM[step])
                rax.set_ylabel(r"$\epsilon_{S}$ / $\epsilon_{Z\to S}$")
                rax.text(
                    0.03,
                    0.07,
                    "Z map in ($" + ", ".join(SHORT.get(v, v) for v in mvars) + "$)",
                    transform=rax.transAxes,
                    fontsize=14,
                )
            axs[-1].set_xlabel(LABELS.get(var, var))
            axs[-1].legend(
                fontsize=13,
                ncols=3,
                loc="upper center",
                bbox_to_anchor=(0.5, -0.42),
                frameon=False,
            )
            plot_tools.add_decor(
                axs[0], args.title, args.subtitle, data=False, lumi=None, loc=0
            )
            axs[0].text(
                0.97, 0.86, steplabel, transform=axs[0].transAxes, ha="right", fontsize=14
            )
            name = f"{step}Ratio_vs_{var}"
            plot_tools.save_pdf_and_png(outdir, name)
            output_tools.write_logfile(outdir, name, args=args, wd=wd)
            plt.close(fig)
    text = "\n".join(lines)
    print(text)
    with open(os.path.join(outdir, "summary.md"), "w") as fo:
        fo.write(text + "\n")
    output_tools.write_logfile(outdir, "summary", args=args, wd=wd)


if __name__ == "__main__":
    main()
