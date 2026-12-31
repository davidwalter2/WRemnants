"""Plot the full observed Rabbit covariance in both Upsilon observable bases."""

import argparse
import csv
import hashlib
import subprocess
from pathlib import Path

import h5py
import matplotlib.pyplot as plt
import mplhep as hep
import numpy as np
from matplotlib.colors import SymLogNorm

from rabbit.covariance_plot import draw_matrix
from scripts.studies.quarkonia.masked_quarkonia import UPSILON_LUMINOSITY_FB
from wums import output_tools, plot_tools

REPO = Path(__file__).resolve().parents[3]


def plot_covariance(
    covariance, basis, pt_ticks, npt, y_labels, components, correlation, args, meta
):
    fig, ax = plt.subplots(figsize=(12, 11))
    options = {"cbar_kws": {"shrink": 0.84, "pad": 0.025}}
    quantity = "Correlation" if correlation else "Covariance"
    title = "cross sections" if basis == "helicity" else "rate and angular coefficients"
    if correlation:
        color_label = "Postfit correlation"
    else:
        # Show signed entries in their native units.
        bound = np.max(np.abs(covariance))
        threshold = 10.0 ** np.floor(np.log10(np.min(np.diag(covariance))))
        options["norm"] = SymLogNorm(linthresh=threshold, vmin=-bound, vmax=bound)
        units = "pb²" if basis == "helicity" else "pb² (UL–UL), pb (UL–A), 1 (A–A)"
        color_label = f"Postfit covariance  [{units}]"
    draw_matrix(
        ax,
        covariance,
        correlation=correlation,
        ticklabels=False,
        rasterized=True,
        cmap="RdBu_r",
        linewidths=0,
        **options,
    )
    ax.collections[0].colorbar.set_label(color_label, fontsize=12)
    ax.collections[0].colorbar.ax.tick_params(labelsize=10, which="both")
    stride = len(components) * len(y_labels)
    centers = (np.arange(len(pt_ticks)) + 0.5) * stride
    ax.set_xticks(centers, labels=pt_ticks)
    ax.set_yticks(centers, labels=pt_ticks)
    for start in range(stride, len(covariance), stride):
        state_boundary = start % (npt * stride) == 0
        style = dict(
            color="#313637",
            lw=1.2 if state_boundary else 0.35,
            alpha=0.95 if state_boundary else 0.7,
        )
        ax.axhline(start, **style)
        ax.axvline(start, **style)
    ax.tick_params(axis="both", which="both", length=0, labelsize=7.5)
    ax.tick_params(axis="x", labelrotation=90)
    ax.tick_params(axis="y", labelrotation=0)
    order = ", ".join(c.replace("sigma", "σ") for c in components)
    if len(y_labels) > 1:
        order = "|Y| (" + ", ".join(y_labels) + "), then " + order
    ax.set_xlabel(
        "Resonance and pre-FSR $p_{T}$ bin [GeV]\nWithin each bin, " + order,
        fontsize=11,
    )
    ax.set_title(f"{quantity} of the unfolded {title}", loc="left", fontsize=17, pad=26)
    selection = f"CMS Work in progress   ·   {meta['rapidity']}"
    if meta.get("phi_binning") in (
        "fixed_abs_phi_over_pi",
        "merged_fixed_abs_phi_over_pi",
    ):
        selection += r"   ·   Folded $|\phi^*|$"
        if meta.get("variable_bins_by_cell"):
            selection += "   ·   Variable angular bins"
        elif "n_costheta_bins" in meta and "n_phi_bins" in meta:
            selection += (
                f"   ·   {meta['n_costheta_bins']}×{meta['n_phi_bins']} angular bins"
            )
    ax.text(0, 1.008, selection, transform=ax.transAxes, va="bottom", fontsize=11)
    ax.text(
        1,
        1.008,
        rf"{meta['luminosity_fb_inverse']:.1f} fb$^{{-1}}$ (13 TeV)",
        ha="right",
        va="bottom",
        transform=ax.transAxes,
        fontsize=11,
    )
    stem = f"postfit_{basis}_{quantity.lower()}"
    plot_tools.save_pdf_and_png(str(args.outdir), stem, fig)
    log_args = argparse.Namespace(input=str(args.input), outdir=str(args.outdir))
    output_tools.write_logfile(
        str(args.outdir), stem, args=log_args, wd=str(REPO), meta_info=meta
    )
    plt.close(fig)


def ranked_pairs(covariance, corr, bins):
    rows = []
    for i, j in zip(*np.triu_indices(len(bins), 1)):
        rows.append((*bins[i], *bins[j], corr[i, j], covariance[i, j]))
    return sorted(rows, key=lambda row: abs(row[-2]), reverse=True)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument(
        "input", type=Path, help="Validated joint Rabbit observables export"
    )
    parser.add_argument("outdir", type=Path)
    args = parser.parse_args()
    args.outdir.mkdir(parents=True, exist_ok=True)
    hep.style.use(hep.style.ROOT)
    rabbit_dir = REPO / "rabbit"
    meta = {
        "Rabbit Git revision": subprocess.check_output(
            ["git", "rev-parse", "HEAD"], cwd=rabbit_dir, text=True
        ).strip(),
        "Observable input SHA256": hashlib.sha256(args.input.read_bytes()).hexdigest(),
    }
    with h5py.File(args.input) as src, (args.outdir / "unfolded_values.csv").open(
        "w"
    ) as table:
        meta["luminosity_fb_inverse"] = (
            float(src.attrs.get("luminosity_pb_inverse", 1000 * UPSILON_LUMINOSITY_FB))
            / 1000
        )
        meta["rapidity"] = src.attrs.get("rapidity", "|Y| < 1.4")
        meta["variable_bins_by_cell"] = bool(
            src.attrs.get("variable_bins_by_cell", False)
        )
        if "phi_binning" in src.attrs:
            meta["phi_binning"] = src.attrs["phi_binning"]
        for axis_size in ("n_costheta_bins", "n_phi_bins"):
            if axis_size in src.attrs:
                meta[axis_size] = int(src.attrs[axis_size])
        writer = csv.writer(table)
        writer.writerow(
            [
                "basis",
                "resonance",
                "pt_bin_GeV",
                "absY_bin",
                "observable",
                "unit",
                "prefit_model",
                "postfit_data",
                "postfit_stddev",
            ]
        )
        states = src["resonances"].asstr()[:]
        edges = src["gen_pt_edges"][:]
        pt_labels = [
            f"≥{lo:g}" if np.isinf(hi) else f"{lo:g}–{hi:g}"
            for lo, hi in zip(edges[:-1], edges[1:])
        ]
        y_labels = [meta["rapidity"]]
        shape = (len(states), len(pt_labels))
        if "gen_absy_edges" in src:
            y_edges = src["gen_absy_edges"][:]
            y_labels = [f"{lo:g}–{hi:g}" for lo, hi in zip(y_edges[:-1], y_edges[1:])]
            shape += (len(y_labels),)
        pt_ticks = [f"{s}  {pt}" for s in states for pt in pt_labels]
        for basis in ("coefficients", "helicity"):
            group = src[basis]
            components = group["components"].asstr()[:]
            units = group["units"].asstr()[:]
            prefit, postfit = group["prefit"][:], group["postfit"][:]
            covariance = group["covariance"][:]
            corr = group["correlation"][:]
            if (
                prefit.shape != shape + (len(components),)
                or postfit.shape != prefit.shape
            ):
                raise ValueError(
                    f"Unexpected {basis} shapes {prefit.shape}, {postfit.shape}"
                )
            if (
                covariance.shape != (postfit.size, postfit.size)
                or corr.shape != covariance.shape
            ):
                raise ValueError(
                    f"Unexpected {basis} matrix shape {covariance.shape}, {corr.shape}"
                )
            bins = [
                (s, p, y, c)
                for s in states
                for p in pt_labels
                for y in y_labels
                for c in components
            ]
            labels = ["  ".join(b) for b in bins]
            if not np.isfinite(covariance).all() or np.any(np.diag(covariance) <= 0):
                raise ValueError(f"Invalid {basis} covariance or nonpositive variances")
            errors = np.sqrt(np.diag(covariance))
            for i, b in enumerate(bins):
                writer.writerow(
                    [
                        basis,
                        *b,
                        units[i % len(components)],
                        prefit.flat[i],
                        postfit.flat[i],
                        errors[i],
                    ]
                )
            for correlation in (False, True):
                plot_covariance(
                    covariance,
                    basis,
                    pt_ticks,
                    len(pt_labels),
                    y_labels,
                    components,
                    correlation,
                    args,
                    meta,
                )
                name = "correlation" if correlation else "covariance"
                with (args.outdir / f"postfit_{basis}_{name}.csv").open("w") as f:
                    matrix_writer = csv.writer(f)
                    matrix_writer.writerow(["bin", *labels])
                    matrix_writer.writerows(
                        [label, *row]
                        for label, row in zip(
                            labels, corr if correlation else covariance
                        )
                    )
            with (args.outdir / f"ranked_{basis}_pairs.csv").open("w") as f:
                pairs_writer = csv.writer(f)
                pairs_writer.writerow(
                    [
                        "resonance_i",
                        "pt_i_GeV",
                        "absY_i",
                        "observable_i",
                        "resonance_j",
                        "pt_j_GeV",
                        "absY_j",
                        "observable_j",
                        "correlation",
                        "covariance",
                    ]
                )
                pairs_writer.writerows(ranked_pairs(covariance, corr, bins))


if __name__ == "__main__":
    main()
