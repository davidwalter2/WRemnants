"""Show the physical angular boundaries and occupancy of a reconstructed dimuon cell."""

import argparse
import hashlib
from pathlib import Path

import h5py
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.cm import ScalarMappable
from matplotlib.colors import Normalize
from matplotlib.ticker import NullLocator
import mplhep as hep
import numpy as np
from wums import output_tools, plot_tools

from plot_upsilon_unfolding import REPO, source_diff
from wremnants.upsilon_quantiles import AngularMap


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("directory", help="Folded barrel response directory")
    parser.add_argument("--pt", type=float, default=20.25, help="Reco pT in GeV selecting the cell")
    parser.add_argument("--mass", type=float, default=9.46, help="Reco mass in GeV selecting the cell")
    args = parser.parse_args()
    fit = Path(args.directory)
    mapfile = fit / "angular_map.hdf5"
    lookup = AngularMap.load(mapfile)
    i = int(lookup.cell_index(1, args.pt, 0, args.mass))
    if i < 0:
        parser.error("pT or mass is outside the reconstructed barrel grid")
    with h5py.File(fit / "barrel_response.hdf5") as f:
        if f.attrs["phi_binning"] != "fixed_abs_phi_over_pi":
            raise ValueError("Expected fixed folded |phi| bins")
        map_hash = hashlib.sha256(mapfile.read_bytes()).hexdigest()
        if map_hash != f.attrs["map_sha256"]:
            raise ValueError("Response and map differ")
        edges = f["abs_phi_edges_over_pi"][:]
        n_phi = len(edges) - 1
        n = int(f.attrs.get("n_costheta_bins", f.attrs.get("nquantiles")))
        shape = (len(lookup.cells), n, n_phi)
        data = f["data"][:].reshape(shape)[i]
        nominal = f["nominal_pb"][:].sum(axis=0).reshape(shape)[i]
    phi_lo = edges[:-1]
    phi_hi = edges[1:]
    fraction = 100 * nominal / nominal.sum()
    grid = np.linspace(-1, 1, lookup.costheta_cdf.shape[-1])
    thresholds = np.arange(1, n) / n

    hep.style.use(hep.style.ROOT)
    fig, (ax, count_ax) = plt.subplots(1, 2, figsize=(12, 5.8), layout="constrained")
    colors = ScalarMappable(norm=Normalize(0, np.ceil(fraction.max())), cmap="Blues")
    count_ax.pcolormesh(edges, np.arange(n+1) + .5, fraction, cmap=colors.cmap,
                        norm=colors.norm, linewidth=.6, edgecolors="#394656")
    for band, (lo, hi) in enumerate(zip(phi_lo, phi_hi)):
        cdf = lookup.costheta_cdf[i, band]
        right = np.searchsorted(cdf, thresholds, side="left")
        left = right - 1
        cuts = grid[left] + (thresholds-cdf[left]) * (grid[right]-grid[left]) / (cdf[right]-cdf[left])
        c_edges = np.r_[-1, cuts, 1]
        mid = (c_edges[1:] + c_edges[:-1]) / 2
        _, q_cos, q_phi = lookup.indices(1, args.pt, 0, args.mass, mid, np.pi*(lo+hi)/2)
        np.testing.assert_equal(q_cos, np.arange(n))
        np.testing.assert_equal(q_phi, band)
        ax.pcolormesh([lo, hi], c_edges, fraction[:, band, None],
                      cmap=colors.cmap, norm=colors.norm, linewidth=1, edgecolors="#394656")
        for q in range(n):
            rgb = colors.to_rgba(fraction[q, band])[:3]
            ink = "white" if np.dot(rgb, [.21, .72, .07]) < .53 else "#101820"
            count_ax.text((lo+hi)/2, q+1, f"{int(data[q, band]):,}", color=ink,
                          ha="center", va="center", fontsize=11)
    pt_lo, pt_hi = lookup.cells[i, 3:5]
    k = int(lookup.cells[i, 5])
    m_lo, m_hi = lookup.mass_edges[k:k+2]
    fig.suptitle(rf"${pt_lo:g} \leq p_{{T}}^{{\mu\mu}} < {pt_hi:g}$ GeV, "
                 rf"${m_lo:g} \leq m_{{\mu\mu}} < {m_hi:g}$ GeV, $|Y|<1.4$", fontsize=16)
    ax.set_title("Reconstructed Collins–Soper bins", loc="left", fontsize=14)
    count_ax.set_title("Observed MuOnia event counts", loc="left", fontsize=14)
    ax.set_ylabel(r"$\cos\theta^*$", fontsize=16)
    count_ax.set_ylabel(r"Signed $\cos\theta^*$ quantile bin", fontsize=15)
    count_ax.set_yticks(np.arange(1, n+1))
    ax.set_yticks(np.linspace(-1, 1, 5))
    ax.set_ylim(-1, 1)
    for panel in (ax, count_ax):
        panel.set_xlabel(r"$|\phi^*|/\pi$", fontsize=16)
        panel.set_xticks(edges)
        panel.set_xlim(0, 1)
        panel.tick_params(axis="both", labelsize=12)
        panel.xaxis.set_minor_locator(NullLocator())
        panel.yaxis.set_minor_locator(NullLocator())
    fig.colorbar(colors, ax=[ax, count_ax], pad=.02).set_label("Prefit fraction of cell yield [%]",
                                                              loc="center", fontsize=13)
    out = fit / "plots"
    out.mkdir(exist_ok=True)
    stem = "folded_angular_bins"
    plot_tools.save_pdf_and_png(str(out), stem, fig)
    plt.close(fig)
    output_tools.write_logfile(str(out), stem, args=args, wd=str(REPO),
                               meta_info={"git_diff": source_diff([Path(__file__)]), "map_sha256": map_hash})


if __name__ == "__main__":
    main()
