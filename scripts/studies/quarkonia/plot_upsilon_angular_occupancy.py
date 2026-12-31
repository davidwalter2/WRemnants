"""Plot the observed detector angular counts and their shares of each pT–mass cell."""
import argparse
import hashlib
from pathlib import Path
import subprocess

import h5py
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.colors import Normalize
from matplotlib.patches import Rectangle
from matplotlib.ticker import NullLocator
import mplhep as hep
import numpy as np
from wums import output_tools, plot_tools

from plot_upsilon_unfolding import REPO, source_diff


def mass_page(counts, pt, mass, rapidity, phi_edges, max_percent, *, effective=None, y_low=0.0):
    nrows, ncos, nphi = counts.shape
    totals = counts.sum(axis=(1, 2))
    grid = counts.transpose(0, 2, 1).reshape(nrows, nphi * ncos)
    expected = effective is not None
    sparse = (effective.transpose(0, 2, 1).reshape(grid.shape) < 10 if expected else grid < 5)
    sample = "Expected" if expected else "Observed"
    shares = np.divide(100.0 * grid, totals[:, None], where=totals[:, None] > 0,
                       out=np.full(grid.shape, np.nan))
    if np.nanmax(shares) > max_percent:
        raise ValueError(f"Increase --max-percent above {np.nanmax(shares):.2f}")
    cmap = plt.get_cmap("Blues")
    norm = Normalize(0, max_percent)
    fig = plt.figure(figsize=(4.0 + 0.48 * grid.shape[1], 8.4), dpi=125)
    ax = fig.add_axes([0.105, 0.19, 0.80, 0.64])
    ax.imshow(shares, cmap=cmap, norm=norm, interpolation="nearest", aspect="auto")
    ax.xaxis.set_minor_locator(NullLocator())
    ax.yaxis.set_minor_locator(NullLocator())
    ax.set_xticks(np.arange(grid.shape[1]), np.tile(np.arange(1, ncos + 1), nphi))
    pt_labels = [f"{lo:g}–{hi:g}" if np.isfinite(hi) else rf"$\geq {lo:g}$" for lo, hi in pt]
    ax.set_yticks(np.arange(nrows), pt_labels)
    ax.tick_params(axis="both", which="both", length=0, pad=4, labelsize=9.5)
    ax.set_xlabel(r"Signed $\cos\theta^*_{\mathrm{CS}}$ quantile (increases left to right in each band)",
                  fontsize=11, loc="center", labelpad=7)
    ax.set_ylabel(r"Reconstructed $p_{\mathrm{T}}^{\mu\mu}$ [GeV]", fontsize=11, loc="center")
    for phi in range(nphi):
        center = (phi + 0.5) * ncos - 0.5
        ax.text(center, 1.014, f"{phi_edges[phi]:g} – {phi_edges[phi + 1]:g}",
                ha="center", va="bottom", transform=ax.get_xaxis_transform(), fontsize=11)
        if phi:
            ax.axvline(ncos * phi - 0.5, color="#42515c", linewidth=1.05)
    ax.text(0.5, 1.062, r"$|\phi^*_{\mathrm{CS}}|/\pi$", ha="center", va="bottom",
            transform=ax.transAxes, fontsize=12)
    ax.text(1.018, 1.014, "Total", ha="left", va="bottom", transform=ax.transAxes, fontsize=10)

    for irow, total in enumerate(totals):
        ax.text(1.018, irow, f"{total:,.1f}" if expected else f"{total:,d}", transform=ax.get_yaxis_transform(),
                ha="left", va="center", fontsize=9, color="#1d2730")
        for icol, count in enumerate(grid[irow]):
            fraction = shares[irow, icol]
            red, green, blue = cmap(norm(fraction))[:3]
            dark = 0.2126 * red + 0.7152 * green + 0.0722 * blue < 0.51
            label = (f"{count:.1f}" if expected else str(count))
            ax.text(icol, irow, label, ha="center", va="center", fontsize=8.5,
                    color="white" if dark else "#101820")
            if sparse[irow, icol]:
                ax.add_patch(Rectangle((icol - 0.465, irow - 0.44), 0.93, 0.88,
                                       fill=False, edgecolor="#d64216", linewidth=1.65))

    fig.text(0.105, 0.963, f"{sample} angular occupancy", ha="left", va="top",
             fontsize=15, weight="bold")
    lower = rf"{y_low:g}\leq " if y_low else ""
    fig.text(0.905, 0.963, rf"$ {mass[0]:.1f} \leq m_{{\mu\mu}} < {mass[1]:.1f}$ GeV"
             + rf"    ${lower}|Y_{{\mu\mu}}| < {rapidity:g}$", ha="right", va="top", fontsize=12)
    cax = fig.add_axes([0.105, 0.072, 0.33, 0.018])
    cbar = fig.colorbar(matplotlib.cm.ScalarMappable(norm=norm, cmap=cmap), cax=cax,
                        orientation="horizontal", ticks=np.linspace(0, max_percent, 6))
    cbar.ax.tick_params(labelsize=9, length=3)
    cbar.ax.xaxis.set_minor_locator(NullLocator())
    cbar.set_label(sample + r" share of this $p_{\mathrm{T}}$–mass cell [%]", loc="center", fontsize=10)
    fig.text(0.53, 0.077, f"Numbers give {sample.lower()} events", fontsize=10, ha="left", va="center")
    fig.patches.append(Rectangle((0.53, 0.039), 0.015, 0.019, transform=fig.transFigure,
                                 fill=False, edgecolor="#d64216", linewidth=1.65))
    marker_label = "Fewer than 10 effective MC events" if expected else "Fewer than 5 observed events"
    fig.text(0.551, 0.048, marker_label, ha="left", va="center", fontsize=10)
    return fig


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("input", help="Layout directory with the angular map and barrel response")
    parser.add_argument("outdir")
    parser.add_argument("--max-percent", type=float, default=15, help="Common upper edge of the color scale")
    args = parser.parse_args()
    outdir = Path(args.outdir)
    outdir.mkdir(parents=True, exist_ok=True)
    response_path = Path(args.input) / "barrel_response.hdf5"
    map_path = Path(args.input) / "angular_map.hdf5"
    with h5py.File(response_path) as response, h5py.File(map_path) as angular_map:
        cells = response["detector_cells"][:]
        phi_edges = response["abs_phi_edges_over_pi"][:]
        data = response["data"][:].reshape(len(cells), -1, len(phi_edges) - 1)
        mass_edges = angular_map["mass_edges"][:]
    if not np.all(data == data.astype(np.int64)) or data.min() < 0:
        raise ValueError("Observed response counts must be nonnegative integers")
    if not np.all(cells[:, :3] == cells[0, :3]) or cells[0, 1] != -cells[0, 2]:
        raise ValueError("The occupancy atlas requires one central detector rapidity bin and category")
    counts = data.astype(np.int64)
    ncos = counts.shape[1]
    hep.style.use(hep.style.ROOT)
    metadata = dict(git_diff=source_diff([Path(__file__)]),
                    inputs_sha256={str(path): hashlib.sha256(path.read_bytes()).hexdigest()
                                   for path in (map_path, response_path)})
    pdfs = []
    for idx, interval in enumerate(zip(mass_edges[:-1], mass_edges[1:])):
        rows = np.flatnonzero(cells[:, 5] == idx)
        rows = rows[np.argsort(cells[rows, 3])]
        fig = mass_page(counts[rows], cells[rows, 3:5], interval, cells[0, 2], phi_edges,
                        args.max_percent)
        stem = f"occupancy_c{ncos}_mass{idx + 1:02d}"
        plot_tools.save_pdf_and_png(args.outdir, stem, fig)
        plt.close(fig)
        output_tools.write_logfile(args.outdir, stem, args=args, wd=str(REPO),
                                   meta_info={**metadata, "mass_interval_GeV": list(interval)})
        pdfs.append(outdir / f"{stem}.pdf")
    stem = f"occupancy_c{ncos}"
    subprocess.run(["pdfunite", *pdfs, outdir / f"{stem}.pdf"], check=True)
    output_tools.write_logfile(args.outdir, stem, args=args, wd=str(REPO), meta_info=metadata)


if __name__ == "__main__":
    main()
