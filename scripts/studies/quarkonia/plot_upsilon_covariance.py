"""Plot the full observed Rabbit covariance in both Upsilon observable bases."""

import argparse
import csv
import hashlib
from pathlib import Path
import subprocess

import h5py
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.colors import SymLogNorm
import mplhep as hep
import numpy as np
from rabbit.covariance_plot import draw_matrix
from wums import output_tools, plot_tools

from plot_upsilon_unfolding import REPO, source_diff


def plot_covariance(covariance, basis, labels, npt, ncomp, correlation, args, meta):
    fig, ax = plt.subplots(figsize=(12, 11))
    options = {"cbar_kws": {"shrink": 0.84, "pad": 0.025}}
    quantity = "Correlation" if correlation else "Covariance"
    title = "cross sections" if basis == "helicity" else "rate and angular coefficients"
    if correlation:
        color_label = "Postfit correlation"
    else:
        # Show both signs and small entries while keeping covariances in their native units.
        bound = np.max(np.abs(covariance))
        threshold = 10.0 ** np.floor(np.log10(np.min(np.diag(covariance))))
        options["norm"] = SymLogNorm(linthresh=threshold, vmin=-bound, vmax=bound)
        units = "pb²" if basis == "helicity" else "pb² (UL–UL), pb (UL–A), 1 (A–A)"
        color_label = f"Postfit covariance  [{units}]"
    draw_matrix(ax, covariance, correlation=correlation, ticklabels=labels,
                cmap="RdBu_r", linewidths=0, **options)
    ax.collections[0].colorbar.set_label(color_label, fontsize=12)
    ax.collections[0].colorbar.ax.tick_params(labelsize=10, which="both")
    for start in range(ncomp, len(labels), ncomp):
        state_boundary = start % (npt*ncomp) == 0
        style = dict(color="#313637", lw=1.2 if state_boundary else 0.35,
                     alpha=0.95 if state_boundary else 0.7)
        ax.axhline(start, **style)
        ax.axvline(start, **style)
    ax.tick_params(axis="both", which="both", length=0, labelsize=7.5)
    ax.tick_params(axis="x", labelrotation=90)
    ax.tick_params(axis="y", labelrotation=0)
    ax.set_xlabel("Resonance, pre-FSR $p_{T}$ bin [GeV], observable", fontsize=13)
    ax.set_title(f"{quantity} of the unfolded {title}", loc="left", fontsize=17, pad=26)
    selection = r"CMS Work in progress   ·   $|Y|<1.4$"
    if meta.get("phi_binning") == "fixed_abs_phi_over_pi":
        selection += r"   ·   Folded $|\phi^*|$"
        if "n_costheta_bins" in meta:
            selection += f"   ·   {meta['n_costheta_bins']}×{meta['n_phi_bins']} angular bins"
    ax.text(0, 1.008, selection, transform=ax.transAxes,
            va="bottom", fontsize=11)
    ax.text(1, 1.008, r"16.8 fb$^{-1}$ (13 TeV)", ha="right", va="bottom",
            transform=ax.transAxes, fontsize=11)
    stem = f"postfit_{basis}_{quantity.lower()}"
    plot_tools.save_pdf_and_png(str(args.outdir), stem, fig)
    log_args = argparse.Namespace(input=str(args.input), outdir=str(args.outdir))
    output_tools.write_logfile(str(args.outdir), stem, args=log_args, wd=str(REPO), meta_info=meta)
    plt.close(fig)


def ranked_pairs(covariance, corr, bins):
    rows = []
    for i, j in zip(*np.triu_indices(len(bins), 1)):
        state, pt, component = bins[i]
        other_state, other_pt, other_component = bins[j]
        rows.append((state, pt, component, other_state, other_pt, other_component,
                     corr[i, j], covariance[i, j]))
    return sorted(rows, key=lambda row: abs(row[-2]), reverse=True)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("input", type=Path, help="Validated joint Rabbit observables export")
    parser.add_argument("outdir", type=Path)
    args = parser.parse_args()
    args.outdir.mkdir(parents=True, exist_ok=True)
    hep.style.use(hep.style.ROOT)
    helper = "rabbit/covariance_plot.py"
    rabbit_dir = REPO / "rabbit"
    meta = {
        "git_diff": source_diff([Path(__file__)]),
        "Rabbit Git revision": subprocess.check_output(["git", "rev-parse", "HEAD"], cwd=rabbit_dir, text=True).strip(),
        "Rabbit renderer": (rabbit_dir / helper).read_text(),
        "Observable input SHA256": hashlib.sha256(args.input.read_bytes()).hexdigest(),
    }
    with h5py.File(args.input) as src, (args.outdir / "unfolded_values.csv").open("w") as table:
        if "phi_binning" in src.attrs:
            meta["phi_binning"] = src.attrs["phi_binning"]
        for axis_size in ("n_costheta_bins", "n_phi_bins"):
            if axis_size in src.attrs:
                meta[axis_size] = int(src.attrs[axis_size])
        writer = csv.writer(table)
        writer.writerow(["basis", "resonance", "pt_bin_GeV", "observable", "unit",
                         "prefit_model", "postfit_data", "postfit_stddev"])
        states = src["resonances"].asstr()[:]
        edges = src["gen_pt_edges"][:]
        pt_labels = [f"≥{lo:g}" if np.isinf(hi) else f"{lo:g}–{hi:g}"
                     for lo, hi in zip(edges[:-1], edges[1:])]
        for basis in ("coefficients", "helicity"):
            group = src[basis]
            components = group["components"].asstr()[:]
            units = group["units"].asstr()[:]
            prefit, postfit = group["prefit"][:], group["postfit"][:]
            covariance = group["covariance"][:]
            corr = group["correlation"][:]
            bins = [(s, p, c) for s in states for p in pt_labels for c in components]
            labels = [f"{s.removeprefix('Y')}  {p}  {c.replace('sigma', 'σ')}" for s, p, c in bins]
            errors = np.sqrt(np.diag(covariance)).reshape(postfit.shape)
            for i, j, k in np.ndindex(postfit.shape):
                writer.writerow([basis, states[i], pt_labels[j], components[k], units[k],
                                 prefit[i, j, k], postfit[i, j, k], errors[i, j, k]])
            for correlation in (False, True):
                plot_covariance(covariance, basis, labels, len(pt_labels), len(components),
                                correlation, args, meta)
                name = "correlation" if correlation else "covariance"
                with (args.outdir / f"postfit_{basis}_{name}.csv").open("w") as f:
                    matrix_writer = csv.writer(f)
                    matrix_writer.writerow(["bin", *labels])
                    matrix_writer.writerows([label, *row] for label, row in zip(labels, corr if correlation else covariance))
            with (args.outdir / f"ranked_{basis}_pairs.csv").open("w") as f:
                pairs_writer = csv.writer(f)
                pairs_writer.writerow(["resonance_i", "pt_i_GeV", "observable_i", "resonance_j",
                                       "pt_j_GeV", "observable_j", "correlation", "covariance"])
                pairs_writer.writerows(ranked_pairs(covariance, corr, bins))


if __name__ == "__main__":
    main()
