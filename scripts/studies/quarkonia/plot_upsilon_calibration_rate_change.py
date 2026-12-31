"""Compare unfolded cross sections before and after the dimuon mass calibration."""

import argparse
import hashlib
import json
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.ticker import MaxNLocator
import mplhep as hep
import numpy as np
from wums import output_tools, plot_tools

from plot_upsilon_unfolding import REPO, source_diff


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("comparison", help="JSON from summarize_upsilon_calibration_fit.py")
    parser.add_argument("outdir")
    args = parser.parse_args()
    comparison = Path(args.comparison).read_bytes()
    payload = json.loads(comparison)
    axes = payload["generator_axes"]
    index = axes["component"].index("sigmaUL_pb")
    pt_edges = axes["pt_edges_GeV"]
    labels = [f"{lo:g}–{hi:g}" if hi is not None else f"≥{lo:g}"
              for lo, hi in zip(pt_edges[:-1], pt_edges[1:])]
    x = np.arange(len(labels))
    rapidity = axes["abs_y_edges"]
    state_labels = {f"Y{n}S": rf"$\Upsilon({n}\mathrm{{S}})\to\mu\mu$" for n in [1, 2, 3]}
    state_labels["DY"] = r"DY $\to\mu\mu$, $8 \leq m_{\mu\mu} < 12$ GeV"
    hep.style.use(hep.style.ROOT)
    plt.rcParams.update({"axes.labelsize": 14, "axes.titlesize": 15, "xtick.labelsize": 10,
                         "ytick.labelsize": 12, "legend.fontsize": 13})
    Path(args.outdir).mkdir(exist_ok=True, parents=True)
    meta = {"comparison_sha256": hashlib.sha256(comparison).hexdigest(),
            "git_diff": source_diff([Path(__file__), Path(__file__).with_name("summarize_upsilon_calibration_fit.py")]),
            "upper_panel": "Bin-integrated sigmaUL in pb, with each fit's marginal one-sigma postfit error.",
            "lower_panel": "Central percentage change only. The two fits use the same data."}

    for state_idx, state in enumerate(axes["state"]):
        baseline, calibrated, baseline_err, calibrated_err = [
            np.asarray(payload[key])[state_idx, :, :, index]
            for key in ["unfolded_baseline", "unfolded_calibrated", "baseline_errors", "calibrated_errors"]
        ]
        shifts = 100 * (calibrated / baseline - 1)
        fig, panels = plt.subplots(2, len(rapidity)-1, figsize=(14.6, 6.6), sharex=True, sharey="row",
                                   gridspec_kw={"height_ratios": [2.25, 1]})
        fig.subplots_adjust(left=.09, right=.985, bottom=.21, top=.81, hspace=.08, wspace=.09)
        for iy, (top, bottom) in enumerate(panels.T):
            for values, errors, offset, symbol, face, color, label in [
                (baseline, baseline_err, -.12, "o", "white", "#36526a", "Original fit"),
                (calibrated, calibrated_err, .12, "s", "#bc4b27", "#bc4b27", "Calibrated fit"),
            ]:
                top.errorbar(x+offset, values[:, iy], yerr=errors[:, iy], marker=symbol,
                             mfc=face, ms=5, color=color, ls="none", capsize=2.5,
                             lw=1.25, label=label)
            top.set_yscale("log")
            top.set_title(rf"${rapidity[iy]:g} \leq |Y| < {rapidity[iy+1]:g}$", pad=8)
            bottom.axhline(0, color="0.55", ls="--", lw=1)
            bottom.plot(x, shifts[:, iy], "s", color="#bc4b27", ms=4.5)
            bottom.yaxis.set_major_locator(MaxNLocator(nbins=4, symmetric=True))
            bottom.set_xticks(x, labels, rotation=45, ha="right", rotation_mode="anchor")
            for ax in [top, bottom]:
                ax.set_xlim(-.5, len(x)-.5)
                ax.tick_params(axis="x", which="minor", bottom=False, top=False)
                ax.grid(axis="y", which="major", color="0.91", lw=.7, zorder=-1)

        shift_limit = 1.22 * max(np.max(np.abs(shifts)), .1)
        panels[1, 0].set_ylim(-shift_limit, shift_limit)
        panels[0, 0].set_ylabel(r"$\sigma_{\rm UL}$ per bin [pb]")
        panels[1, 0].set_ylabel("Change [%]")
        fig.supxlabel(r"Pre-FSR boson $p_{\mathrm{T}}$ bin [GeV]", y=.045, fontsize=16)
        fig.text(.09, .945, state_labels[state], fontsize=20, va="center")
        fig.text(.09, .895, "MuOnia 2016 post-VFP", fontsize=13, va="center")
        handles, legend = panels[0, 0].get_legend_handles_labels()
        fig.legend(handles, legend, loc="upper right", bbox_to_anchor=(.991, .964),
                   ncol=2, frameon=False, handletextpad=.3, columnspacing=1.2)
        stem = f"sigmaUL_{state}"
        plot_tools.save_pdf_and_png(args.outdir, stem, fig)
        output_tools.write_logfile(args.outdir, stem, args=args, wd=str(REPO), meta_info=meta)
        plt.close(fig)


if __name__ == "__main__":
    main()
