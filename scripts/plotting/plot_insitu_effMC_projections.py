"""Compare the W and Z MC efficiencies of the in-situ method (ID, HLT, iso) as a
function of probe pT, eta and uT, one figure per step and variable.

The efficiencies are ratios of the summed effMCprobe_* counts, i.e. each process
is averaged over its own spectrum in the variables that are not shown. The
integrated efficiency of each process is also compared to the W efficiency in the
same (eta, pT, charge, uT) bins, to separate the kinematics from the rest.
"""

import argparse
import os
import pickle

import h5py
import lz4.frame
import matplotlib.pyplot as plt
import mplhep as hep
import numpy as np

from wums import ioutils, logging, output_tools, plot_tools

hep.style.use(hep.style.ROOT)

CATS = ("nominal", "failIso", "failHLT", "failID")
# step -> (passing categories, failing categories)
STEPS = {
    "idip": (("nominal", "failIso", "failHLT"), ("failID",)),
    "trigger": (("nominal", "failIso"), ("failHLT",)),
    "iso": (("nominal",), ("failIso",)),
}
STEP_LABEL = {
    "idip": "ID efficiency",
    "trigger": "HLT efficiency (given ID)",
    "iso": "Isolation efficiency (given ID, HLT)",
}
AXES = {"eta": 0, "pt": 1, "ut": 3}
AXIS_LABEL = {
    "eta": r"Muon $\eta$",
    "pt": r"Muon $p_{T}$ (GeV)",
    "ut": r"Generator-level $u_{T}$ (GeV)",
}
from wremnants.utilities.styles import styles  # noqa: E402


def style(group, **kw):
    """predefined label and colour of the process group"""
    return dict(label=styles.process_labels[group], color=styles.process_colors[group], **kw)


PROCS = {
    "Z": style("Zmumu", samples=["Zmumu_2016PostVFP", "Zmumu10to50_2016PostVFP"], marker="o"),
    "W": style(
        "Wmunu",
        samples=["Wplusmunu_2016PostVFP", "Wminusmunu_2016PostVFP"],
        marker="s",
    ),
}

# single-muon histmaker, all processes selected in the same way (one muon, no tag)
PROCS_DY = {
    "W": PROCS["W"],
    "DYhigh": style("Zmumu", samples=["Zmumu_2016PostVFP"], marker="o"),
    "DYmid": style("DYlowMass", samples=["Zmumu10to50_2016PostVFP"], marker="^"),
    "DYlow": style(
        "ZmumuLowMass",
        samples=["Zmumu2to10_2016PostVFP", "Zmumu0p2to2_2016PostVFP"],
        marker="D",
    ),
}


def load(path, samples):
    """Cross-section weighted counts and variances per category."""
    n, v = {}, {}
    with h5py.File(path) as f:
        for s in samples:
            r = ioutils.pickle_load_h5py(f[s])
            scale = r["dataset"]["xsec"] / r["weight_sum"]
            for c in CATS:
                h = r["output"][f"effMCprobe_{c}"].get()
                n[c] = n.get(c, 0) + h.values() * scale
                v[c] = v.get(c, 0) + h.variances() * scale**2
    return n, v, [np.asarray(a.edges) for a in h.axes]


def efficiency(n, v, step, keep, min_entries=0):
    """Efficiency and MC stat uncertainty, summed over all axes not in keep. Bins with
    fewer effective entries than min_entries (or a negative sum of weights) are NaN."""
    drop = tuple(i for i in range(4) if i not in keep)
    ps, fl = STEPS[step]
    p, f = (sum(n[c] for c in cs).sum(drop) for cs in (ps, fl))
    vp, vf = (sum(v[c] for c in cs).sum(drop) for cs in (ps, fl))
    with np.errstate(divide="ignore", invalid="ignore"):
        e = p / (p + f)
        err = np.sqrt(vp * (1 - e) ** 2 + vf * e**2) / (p + f)
        if min_entries:
            # no passing or no failing entries: the uncertainty would be 0
            bad = ~((p > 0) & (f > 0) & ((p + f) ** 2 > min_entries * (vp + vf)))
            e, err = np.where(bad, np.nan, e), np.where(bad, np.nan, err)
    return e, err


def fixed_bins(step, var, values, edges):
    """Slices fixing the variables the step is binned in, except the shown one, to the
    bins containing values = (eta, pT, charge, uT), and the text describing them.
    ID is summed over uT and iso over charge, as in the efficiencies used in the fit."""
    used = {"idip": (0, 1, 2), "trigger": (0, 1, 2, 3), "iso": (0, 1, 3)}[step]
    sl, text = [slice(None)] * 4, []
    for i in used:
        if i == AXES[var]:
            continue
        b = int(np.searchsorted(edges[i], values[i], side="right")) - 1
        sl[i] = slice(b, b + 1)
        lo, hi = edges[i][b], edges[i][b + 1]
        text.append(
            [
                rf"${lo:.1f} < \eta < {hi:.1f}$",
                rf"${lo:.0f} < p_{{T}} < {hi:.0f}$ GeV",
                r"$\mu^{+}$" if b else r"$\mu^{-}$",
                rf"${lo:.0f} < u_{{T}} < {hi:.0f}$ GeV",
            ][i]
        )
    return tuple(sl), ", ".join(text)


def read_pkl(path):
    with lz4.frame.open(path) as f:
        d = pickle.load(f)
    return next(x for k, x in d.items() if "meta" not in k)["effMC"]


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--zFile", help="mz_dilepton --makeInsituEffMC output")
    parser.add_argument("--wFile", required=True, help="mw_with_mu_eta_pt --makeInsituEffMC output")
    parser.add_argument(
        "--dyMassRanges",
        action="store_true",
        help="Compare W and Drell-Yan in three mass ranges, all from --wFile (no --zFile)",
    )
    parser.add_argument("--zEffMC", help="insitu_effMC pkl to validate the Z counts against")
    parser.add_argument("--wEffMC", help="insitu_effMC pkl to validate the W counts against")
    parser.add_argument(
        "--fixBins",
        nargs=4,
        type=float,
        metavar=("ETA", "PT", "CHARGE", "UT"),
        help="Instead of summing over the variables that are not shown, fix them to the bin containing these values",
    )
    parser.add_argument("-o", "--outpath", required=True)
    args = parser.parse_args()
    logger = logging.setup_logger("plot_insitu_effMC_projections", 3)
    os.makedirs(args.outpath, exist_ok=True)

    if args.dyMassRanges:
        PROCS, ref, ratio_label = PROCS_DY, "W", "DY / W"
        files = {p: args.wFile for p in PROCS}
    else:
        ref, ratio_label = "Z", "W / Z"
        files = {"Z": args.zFile, "W": args.wFile}
    data = {p: load(files[p], PROCS[p]["samples"]) for p in PROCS}
    edges = data["W"][2]
    keep_fit = {"idip": (0, 1, 2), "trigger": (0, 1, 2, 3), "iso": (0, 1, 3)}
    for p, path in (("Z", args.zEffMC), ("W", args.wEffMC)):
        if path:
            fit_eff = read_pkl(path)
            for step in STEPS:
                e, _ = efficiency(*data[p][:2], step, keep_fit[step])
                logger.info(f"{p} {step}: max |diff| to {os.path.basename(path)} = {np.abs(e - fit_eff[step].values()).max():.2e}")

    for step, (ps, fl) in STEPS.items():
        den = {p: sum(data[p][0][c] for c in ps + fl) for p in PROCS}
        eff = {p: efficiency(*data[p][:2], step, ()) for p in PROCS}
        for p, (e, d) in eff.items():
            # the W efficiency map with the spectrum of this process
            wcell, _ = efficiency(*data["W"][:2], step, (0, 1, 2, 3))
            okw = np.isfinite(wcell)
            wmap = (wcell[okw] * den[p][okw]).sum() / den[p][okw].sum()
            logger.info(
                f"{step} {p}: {e:.5f} +- {d:.5f}; W efficiency in the same (eta, pT, charge, uT) "
                f"{wmap:.5f} -> ratio {e / wmap:.4f} +- {d / wmap:.4f}"
            )

        if args.dyMassRanges:
            for smp in PROCS["DYlow"]["samples"]:
                n1, v1, _ = load(args.wFile, [smp])
                e, d = efficiency(n1, v1, step, ())
                d1 = sum(n1[c] for c in ps + fl)
                wmap = (wcell[okw] * d1[okw]).sum() / d1[okw].sum()
                ut = d1.sum((0, 1, 2)) / d1.sum()
                logger.info(f"   {smp}: {e:.4f} +- {d:.4f}, ratio to W map {e / wmap:.4f}, share of DYlow {d1.sum() / den['DYlow'].sum():.3f}, uT spectrum {np.round(ut, 3).tolist()}")
        for var, i in AXES.items():
            x = edges[i]
            c, hw = 0.5 * (x[1:] + x[:-1]), 0.5 * np.diff(x)
            if args.fixBins:
                sl, text = fixed_bins(step, var, args.fixBins, edges)
                res = {
                    p: efficiency(*({c: y[sl] for c, y in d.items()} for d in data[p][:2]), step, (i,), min_entries=20)
                    for p in PROCS
                }
            else:
                res = {p: efficiency(*data[p][:2], step, (i,), min_entries=100) for p in PROCS}
                for p in PROCS:
                    # hide the far tails, e.g. low uT for low-mass Drell-Yan
                    share = den[p].sum(tuple(k for k in range(4) if k != i)) / den[p].sum()
                    res[p] = tuple(np.where(share < 1e-3, np.nan, y) for y in res[p])
                    if (share < 1e-3).any():
                        logger.info(f"  {step} {var} {p}: bins below 0.1% of the probes not shown: {np.flatnonzero(share < 1e-3).tolist()}")
            fig, (ax, rax) = plt.subplots(
                2, 1, figsize=(10, 10), sharex=True, gridspec_kw=dict(height_ratios=[3, 1], hspace=0.07)
            )
            for p, s in PROCS.items():
                e, err = res[p]
                ax.errorbar(c, e, yerr=err, xerr=hw, fmt=s["marker"], ms=6, color=s["color"], label=s["label"])
            r0, d0 = res[ref]
            for p, st in PROCS.items():
                if p != ref:
                    e, d = res[p]
                    q = e / r0
                    rax.errorbar(
                        c, q, yerr=q * np.hypot(d / e, d0 / r0), xerr=hw, fmt=st["marker"], ms=5, color=st["color"]
                    )
            rax.axhline(1, color="gray", ls="--", lw=1)
            lo = min(np.nanmin(e - d) for e, d in res.values())
            hi = max(np.nanmax(e + d) for e, d in res.values())
            ax.set_ylim(lo - 0.08 * (hi - lo), hi + (0.45 if len(PROCS) > 2 else 0.3) * (1.3 if args.fixBins else 1) * (hi - lo))
            ax.set_ylabel(STEP_LABEL[step])
            rax.set_ylabel(ratio_label, loc="center")
            rax.set_xlabel(AXIS_LABEL[var])
            rax.set_xlim(x[0], x[-1])
            ax.legend(loc="upper right", ncol=2, fontsize=17 if len(PROCS) > 2 else 22)
            hep.cms.label(llabel="Simulation Work in progress", data=False, ax=ax, com=13, fontsize=20)
            name = f"effMC_{step}_{var}"
            if args.fixBins:
                name += "_fixedBins"
                ax.text(0.04, 0.80 if len(PROCS) > 2 else 0.87, text, transform=ax.transAxes, fontsize=20, va="top")
                for p in PROCS:
                    if p != ref:
                        q = res[p][0] / res[ref][0]
                        dq = q * np.hypot(res[p][1] / res[p][0], res[ref][1] / res[ref][0])
                        g = np.isfinite(q) & (dq > 0)
                        m = np.average(q[g], weights=dq[g] ** -2)
                        logger.info(
                            f"{step} vs {var} [{text}] {p}/{ref}: mean {m:.4f} +- {(dq[g] ** -2).sum() ** -0.5:.4f}, "
                            f"range {q[g].min():.4f} to {q[g].max():.4f}, chi2 vs 1 {(((q[g] - 1) / dq[g]) ** 2).sum():.0f}/{g.sum()}, "
                            f"median unc {np.median(dq[g]):.4f}, bins shown {g.sum()}/{q.size}"
                        )
            plot_tools.save_pdf_and_png(args.outpath, name, fig)
            output_tools.write_logfile(args.outpath, name, args=args, wd=os.path.dirname(os.path.abspath(__file__)))
            plt.close(fig)
