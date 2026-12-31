"""Plot reconstructed mass in the observed joint fit, projecting over pT and angles."""

import argparse
import csv
from pathlib import Path

import h5py
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import mplhep as hep
import numpy as np
from wums import output_tools, plot_tools

from plot_upsilon_unfolding import REPO, source_diff
from wremnants.upsilon_quantiles import MASS_EDGES
from wremnants.upsilon_samples import LUMINOSITY_FB


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("fit", type=Path, help="validated barrel_observed.hdf5")
    parser.add_argument("outdir", type=Path)
    args = parser.parse_args()
    args.outdir.mkdir(parents=True, exist_ok=True)
    with h5py.File(args.fit) as fit:
        cells = fit["detector_cells"][:]
        observed = fit["observed"][:].reshape(len(cells), -1).sum(axis=1)
        predicted = fit["postfit"][:].reshape(len(cells), -1).sum(axis=1)
    n_mass = len(MASS_EDGES) - 1
    mass = cells[:, -1].astype(int)
    np.testing.assert_array_equal(np.unique(mass), np.arange(n_mass))
    centers = (MASS_EDGES[1:] + MASS_EDGES[:-1]) / 2
    hep.style.use(hep.style.ROOT)
    fig, (top, bottom) = plt.subplots(2, 1, sharex=True, figsize=(9, 7.5),
                                     height_ratios=(1.3, 1), layout="constrained")
    observed_mass = np.bincount(mass, weights=observed)
    predicted_mass = np.bincount(mass, weights=predicted)
    top.stairs(predicted_mass / 1000, MASS_EDGES, color="#32587a", lw=2.3, label="Postfit model")
    top.errorbar(centers, observed_mass / 1000, yerr=np.sqrt(observed_mass) / 1000,
                 fmt="o", ms=5, color="black", label="MuOnia data")
    top.set_ylim(bottom=0)
    top.set_ylabel("Events / 0.2 GeV [thousands]", fontsize=15)
    top.legend(fontsize=13, frameon=False)
    hep.cms.label("Work in progress", ax=top, data=True, lumi=round(LUMINOSITY_FB, 1), com=13, fontsize=15)

    stem = "postfit_mass_residuals"
    bottom.axhline(0, lw=1, color="#555555")
    with (args.outdir / f"{stem}.csv").open("w", newline="") as output:
        writer = csv.writer(output)
        writer.writerow(["abs_y_low", "abs_y_high", "mass_low_GeV", "mass_high_GeV", "observed", "postfit"])
        for (low, high), color in zip(np.unique(cells[:, 1:3], axis=0), plt.cm.Dark2.colors):
            select = (cells[:, 1] == low) & (cells[:, 2] == high)
            data = np.bincount(mass[select], weights=observed[select], minlength=n_mass)
            model = np.bincount(mass[select], weights=predicted[select], minlength=n_mass)
            bottom.stairs(100 * (model / data - 1), MASS_EDGES, baseline=None, color=color, lw=2,
                          label=rf"${low:g} \leq |Y| < {high:g}$")
            writer.writerows(zip([low] * n_mass, [high] * n_mass, MASS_EDGES[:-1], MASS_EDGES[1:],
                                 data.astype(int), model))
    bottom.set_ylabel("(Model / data − 1) [%]", fontsize=15)
    bottom.set_xlabel(r"Reconstructed $m_{\mu\mu}$ [GeV]", fontsize=16)
    bottom.set_xlim(MASS_EDGES[0], MASS_EDGES[-1])
    bottom.set_xticks(MASS_EDGES)
    bottom.tick_params(labelsize=12)
    bottom.legend(loc="upper center", bbox_to_anchor=(0.5, -0.35), ncol=3, frameon=False, fontsize=12)
    plot_tools.save_pdf_and_png(str(args.outdir), stem, fig)
    log_args = argparse.Namespace(fit=str(args.fit), outdir=str(args.outdir))
    output_tools.write_logfile(str(args.outdir), stem, args=log_args, wd=str(REPO),
                               meta_info={"git_diff": source_diff([Path(__file__)])})
    plt.close(fig)


if __name__ == "__main__":
    main()
