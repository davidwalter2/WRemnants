"""Plot the unfiltered pre-FSR Υ moments in one-dimensional correction bins."""
import argparse
import json
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.ticker import MaxNLocator, NullLocator
import mplhep as hep
import numpy as np
from wums import logging, output_tools, plot_tools

from check_upsilon_isotropy import NULL, VAR, load_decays, moments
from plot_upsilon_unfolding import REPO, source_diff

hep.style.use(hep.style.ROOT)
logger = logging.child_logger(__name__)
AXES = {"pt": r"Pre-FSR $p_{\mathrm{T}}$ bin [GeV]", "absY": r"Pre-FSR $|Y|$ bin"}
STATES = (1, 2, 3)


def project(x, edges, values):
    # Combine decays, not unweighted means of the bins on the other axis.
    index = np.searchsorted(edges, x, side="right") - 1
    n = np.bincount(index, minlength=len(edges)-1)
    if len(n) != len(edges)-1 or np.any(n == 0):
        raise ValueError("Incomplete projection or events outside the correction bins")
    mean = np.stack([np.bincount(index, weights=v)/n for v in values.T])
    np.testing.assert_allclose(mean @ n / n.sum(), values.mean(axis=0), atol=1.e-12)
    return n, mean, np.sqrt(VAR[:, None] / n)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("-o", "--outdir", required=True)
    parser.add_argument("--reference", default=".upsilon_mz_reweight/reference")
    parser.add_argument("--payload", default="wremnants-data/data/reweighting/upsilon_prefsr_2016postVFP.json")
    parser.add_argument("--individual", action="store_true", help="Also export each panel separately")
    parser.add_argument("--coefficients", type=int, nargs="+", choices=range(8), default=[0, 1, 2],
                        help="Collins–Soper coefficient indices, one per row")
    args = parser.parse_args()
    rows = args.coefficients
    suffix = "" if rows == [0, 1, 2] else "_" + "_".join(f"A{i}" for i in rows)
    out = Path(args.outdir)
    out.mkdir(parents=True, exist_ok=True)
    style = plot_tools.load_config(str(REPO / "wremnants/utilities/styles/styles.py"))
    plt.rcParams.update({"figure.dpi": 125, "xtick.labelsize": 13, "ytick.labelsize": 13,
                         "axes.labelsize": 17, "axes.linewidth": 1.1})
    bins = json.loads(Path(args.payload).read_text())
    edges = {"pt": [*bins["pt_edges_GeV"][:-1], np.inf], "absY": bins["abs_y_edges"]}
    ref = Path(args.reference)
    results = {}
    for state in STATES:
        data = load_decays(ref, state)
        pt, y, c, phi = data[abs(data[:, 1]) < edges["absY"][-1]].T
        values = moments(c, phi)
        for key, x in (("pt", pt), ("absY", abs(y))):
            results[state, key] = project(x, edges[key], values)
        logger.info(f"Y{state}S, {len(pt)} unfiltered decays")
    sources = [Path(__file__).with_name(name) for name in (
        "plot_upsilon_gen_isotropy.py", "check_upsilon_isotropy.py",
        "export_upsilon_reweighting.py", "generate_upsilon_prefsr.cc", "run_upsilon_source_reference.sh")]
    meta = dict(git_diff=source_diff(sources), generator=json.loads((ref/"provenance.json").read_text()),
                selection="pTHat >= 8 GeV, |Y| < 2.4, before PHOTOS, no muon filter",
                method="Equal weight per decay across hard slices. Error = isotropic projector RMS / sqrt(N).")
    for (state, key), (n, mean, error) in results.items():
        meta[f"Y{state}S_{key}"] = dict(counts=n.tolist(), A=mean.tolist(), errors=error.tolist(),
                                         edges=[v if np.isfinite(v) else None for v in edges[key]])

    def panel(ax, key, i, states, bottom=True):
        ticks = [f"{a:g}–{b:g}" if np.isfinite(b) else rf"$\geq {a:g}$"
                 for a, b in zip(edges[key], edges[key][1:])]
        x = np.arange(len(ticks))
        span = max(np.max(abs(results[s, key][1][i] - NULL[i]) + results[s, key][2][i]) for s in STATES)
        ax.set_ylim(NULL[i] - 1.22*span, NULL[i] + 1.22*span)
        ax.set_xlim(-.5, len(x)-.5)
        ax.set_xticks(x, ticks)
        ax.xaxis.set_minor_locator(NullLocator())
        ax.yaxis.set_major_locator(MaxNLocator(nbins=4, min_n_ticks=3))
        ax.tick_params(axis="x", labelbottom=bottom, pad=7)
        if bottom:
            ax.set_xlabel(AXES[key], loc="center", labelpad=9)
        ax.set_ylabel(f"$A_{i}$", loc="center", labelpad=8)
        for state in states:
            _, mean, error = results[state, key]
            process = f"Upsilon{state}S"
            shift = (state-2)*.18 if len(states) > 1 else 0
            ax.errorbar(x+shift, mean[i], yerr=error[i], fmt="os^"[state-1],
                        color=style.process_colors[process], mec="#123d37", mew=.9,
                        markersize=7.5, elinewidth=2.1, capsize=3, zorder=3,
                        label=style.process_labels[process])
        ax.axhline(NULL[i], color="#555555", ls="--", lw=1.6, label="Isotropic", zorder=1)

    def save(fig, ax, stem, directory, single=False):
        left, right = fig.subplotpars.left, fig.subplotpars.right
        fig.text(left, .945, "CMS", weight="bold", fontsize=22)
        fig.text(left + (.095 if single else .07), .945, "Simulation", style="italic", fontsize=17)
        fig.text(right, .945, "PYTHIA 8.240  (13 TeV)", ha="right", fontsize=16)
        fig.text(left, .889, r"Collins–Soper  ·  No muon filter  ·  $|Y| < 2.4$", fontsize=14)
        handles, labels = ax.get_legend_handles_labels()
        order = sorted(range(len(labels)), key=lambda j: labels[j] == "Isotropic")
        fig.legend([handles[j] for j in order], [labels[j] for j in order], frameon=False,
                   loc="center right", bbox_to_anchor=(right+.01, .898), ncol=len(labels),
                   fontsize=14, handlelength=1.6, columnspacing=1.1, handletextpad=.45)
        plot_tools.save_pdf_and_png(directory, stem, fig)
        plt.close(fig)
        output_tools.write_logfile(directory, stem, args=args, wd=str(REPO), meta_info=meta)

    for states in (STATES, (1,), (2,), (3,)):
        height = max(6.5, 2.25 * (1 + len(rows)))
        fig, axes = plt.subplots(len(rows), 2, figsize=(14.5, height), sharex="col",
                                 width_ratios=[2.1, 1], squeeze=False)
        fig.subplots_adjust(left=.09, right=.98, bottom=1.035/height, top=min(.85, 1-1.22/height),
                            wspace=.24, hspace=.12)
        for row, i in enumerate(rows):
            for ax, key in zip(axes[row], AXES):
                panel(ax, key, i, states, bottom=row == len(rows)-1)
        label = "all" if len(states) > 1 else f"Y{states[0]}S"
        save(fig, axes[0, 0], f"gen_{label}{suffix}", out)
        if args.individual and len(states) == 1:
            directory = out / "individual"
            directory.mkdir(exist_ok=True)
            for key in AXES:
                for i in rows:
                    fig, ax = plot_tools.figure(edges[key], "", None, width_scale=1.6, height=6.5)
                    fig.subplots_adjust(left=.135, right=.975, top=.82, bottom=.16)
                    panel(ax, key, i, states)
                    save(fig, ax, f"gen_{label}_{key}_A{i}", directory, single=True)


if __name__ == "__main__":
    main()
