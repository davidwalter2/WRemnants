"""QCD MC closure of the simultaneous smooth extended ABCD fit.

Reads a rabbit fitresult produced from a QCD-MC-only fit input (QCD MC used both
as the observation and as the ABCD prediction) and plots, in the signal region
D (pass-iso, mt>40), the ratio prediction/truth versus muon pt.

Two predictions are shown:
  * prefit  -- the blind extended-ABCD extrapolation, i.e. the polynomial
               coefficients fitted to the five sideband regions only, with D
               never used. This is the actual closure test.
  * postfit -- after the simultaneous fit of all six regions, where D is also
               part of the likelihood and the extrapolation is pulled towards it.
"""

import argparse
import datetime
import os

import h5py
import matplotlib.pyplot as plt
import mplhep as hep
import numpy as np

from wums import ioutils, logging, output_tools, plot_tools

hep.style.use(hep.style.ROOT)
logger = logging.child_logger(__name__)

# axis indices of the ABCD regions in the fit channel
RELISO_PASS = 0
MT_SIGNAL = 2


def parse_args():
    parser = argparse.ArgumentParser()
    parser.add_argument(
        "-i",
        "--fitresult",
        type=str,
        required=True,
        help="rabbit fitresults.hdf5 from the QCD-MC-only ABCD fit",
    )
    parser.add_argument(
        "--results",
        type=str,
        default="results_unweighted",
        help="Name of the results group in the fitresult file",
    )
    parser.add_argument(
        "--mapping",
        type=str,
        default=f"Select None relIso:{RELISO_PASS},mt:{MT_SIGNAL}",
        help="Name of the signal-region mapping stored in the fitresult",
    )
    parser.add_argument("--outpath", type=str, default=None)
    parser.add_argument("--postfix", type=str, default="")
    parser.add_argument("--title", type=str, default="CMS")
    parser.add_argument("--subtitle", type=str, default="Work in progress")
    parser.add_argument("--titlePos", type=int, default=2)
    return parser.parse_args()


def default_outpath(script_path):
    stem = os.path.splitext(os.path.basename(script_path))[0]
    repo_root = os.path.dirname(os.path.abspath(script_path))
    while (
        repo_root
        and repo_root != "/"
        and not os.path.isdir(os.path.join(repo_root, ".git"))
    ):
        repo_root = os.path.dirname(repo_root)
    repo_name = os.path.basename(repo_root) if repo_root != "/" else "plots"
    today = datetime.date.today().strftime("%y%m%d")
    return os.path.expanduser(f"~/public_html/{repo_name}/{today}_{stem}/")


def read_hists(args):
    with h5py.File(args.fitresult, "r") as f:
        res = ioutils.pickle_load_h5py(f[args.results])
        ch = res["mappings"][args.mapping]["channels"]["ch0"]
        return {
            k: ch[k].get()
            for k in ("hist_nobs", "hist_prefit_inclusive", "hist_postfit_inclusive")
        }


def make_plot(outdir, args, hists, outfile_stem):
    truth = hists["hist_nobs"].project("pt")
    edges = truth.axes["pt"].edges
    centers = 0.5 * (edges[:-1] + edges[1:])
    n = truth.values()

    fig, ax = plt.subplots(figsize=(9, 6))

    # Poisson band of the MC truth itself
    rel = 1.0 / np.sqrt(n)
    ax.fill_between(
        edges,
        np.append(1 - rel, (1 - rel)[-1]),
        np.append(1 + rel, (1 + rel)[-1]),
        step="post",
        color="silver",
        alpha=0.6,
        label="QCD MC stat. unc.",
    )
    ax.axhline(1.0, color="black", lw=1)

    for key, label, color in (
        ("hist_prefit_inclusive", "prefit (blind ABCD extrapolation)", "#e42536"),
        ("hist_postfit_inclusive", "postfit (all 6 regions in fit)", "#5790fc"),
    ):
        h = hists[key].project("pt")
        ratio = h.values() / n
        err = np.sqrt(h.variances()) / n
        ax.errorbar(
            centers,
            ratio,
            yerr=err,
            xerr=np.diff(edges) / 2,
            fmt="o",
            ms=4,
            color=color,
            label=label,
        )
        logger.info(f"{label}: integrated ratio {h.values().sum() / n.sum():.4f}")

    ax.set_xlabel(r"muon $p_\mathrm{T}$ (GeV)")
    ax.set_ylabel("prediction / QCD MC truth")
    ax.set_xlim(edges[0], edges[-1])
    # headroom so the legend clears the CMS decoration
    lo, hi = ax.get_ylim()
    ax.set_ylim(lo, lo + (hi - lo) / 0.62)
    ax.legend(loc="upper right", fontsize=14, frameon=False)
    ax.text(
        0.05,
        0.58,
        r"signal region D: iso, $m_\mathrm{T}>40$ GeV",
        transform=ax.transAxes,
        fontsize=16,
    )

    plot_tools.add_decor(
        ax, args.title, args.subtitle, data=False, lumi=None, loc=args.titlePos
    )

    name = "_".join(filter(None, [outfile_stem, args.postfix]))
    plot_tools.save_pdf_and_png(outdir, name)
    output_tools.write_logfile(outdir, name, args=args, wd=os.path.dirname(__file__))


def main():
    args = parse_args()
    outdir = output_tools.make_plot_dir(args.outpath or default_outpath(__file__))
    logger.info(f"Writing plots to {outdir}")
    make_plot(outdir, args, read_hists(args), outfile_stem="qcdmc_abcd_closure_pt")


if __name__ == "__main__":
    main()
