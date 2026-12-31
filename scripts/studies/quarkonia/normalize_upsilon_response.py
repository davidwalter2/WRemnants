"""Normalize the selected spin response to the independent pre-filter generator yield."""
import argparse
import json
from pathlib import Path

import h5py
import numpy as np

from plot_upsilon_unfolding import source_diff


def build(directory):
    with h5py.File(directory / "generator_templates.hdf5") as source:
        grid = source["truth_cells"][:]
        prior = source["sigma_times_BR_pb"][:]
        covariance = source["mc_covariance_pb2"][:]
    if not np.all(prior > 0):
        raise ValueError("Empty unconditional generator cell")
    with h5py.File(directory / "templates_quantiles.hdf5") as selected:
        np.testing.assert_equal(grid, selected["truth/cells"][:])
        nangular = selected.attrs["nquantiles"] ** 2
        nreco = len(selected["detector/cells"]) * nangular
        design = np.zeros((3 * len(grid), nreco, 4))
        background = np.zeros((3, nreco))
        observed = np.zeros(nreco)
        migration = selected["truth/matched_migration"][:]
        map_hash = selected.attrs["map_sha256"]
        for name, shard in selected["shards"].items():
            reco = shard["reco_index"][:]
            truth = shard["truth_index"][:]
            sums = shard["sumw"][:]
            if name.startswith("data_"):
                np.add.at(observed, reco, sums[:, 0])
            elif name.startswith("dy"):
                index = 0 if name.startswith("dy2to10_") else 1
                np.add.at(background[index], reco, sums[:, 0])
            else:
                active = truth >= 4
                np.add.at(design, (truth[active]-4, reco[active]), sums[active])
                np.add.at(background[2], reco[~active], sums[~active, 0])
    design = design.reshape(3, len(grid), nreco, 4)
    rate = design[:, :, :, 0].sum(axis=2)
    selected_in = migration[:, 1:, :].sum(axis=2)
    selected_reco = migration[:, :, 1:].sum(axis=1)
    diag = np.diagonal(migration[:, 1:, 1:], axis1=1, axis2=2)
    np.testing.assert_allclose(rate, selected_in, rtol=2e-9)
    acceptance = rate / prior
    if not np.all((acceptance > 0) & (acceptance <= 1)):
        raise ValueError("Selected rate outside the physical generator acceptance range")
    response = design / prior[:, :, None, None]
    nominal = design[:, :, :, 0].sum(axis=(0, 1)) + background.sum(axis=0)
    np.testing.assert_allclose(nominal, np.einsum("sg,sgr->r",prior,response[:,:,:,0]) + background.sum(axis=0))
    purity = diag / selected_reco
    stability = diag / selected_in
    relative_mc = np.sqrt(covariance.diagonal()).reshape(prior.shape) / prior
    path = directory / "response_per_pb.hdf5"
    tmp = path.with_suffix(".part.hdf5")
    with h5py.File(tmp, "w") as out:
        out.attrs["map_sha256"] = map_hash
        out.attrs["dimensions"] = "response[state, truth_cell, reco_index, rate/lambda_theta/lambda_phi/lambda_theta_phi]"
        out.attrs["background_order"] = "DY 2-10, DY 10-50, Upsilon feed-in from outside truth domain"
        out["truth_cells"] = grid
        out["reference_sigma_times_BR_pb"] = prior
        out["reference_mc_covariance_pb2"] = covariance
        out["response"] = response
        out["data"] = observed
        out["background_pb"] = background
        out["nominal_reco_pb"] = nominal
        out["efficiency"] = acceptance
        out["purity"] = purity
        out["stability"] = stability
    tmp.replace(path)
    report = {"by_state": []}
    for state in range(3):
        result = {"state": state + 1}
        for name, array in [("efficiency", acceptance), ("purity", purity), ("stability", stability),
                            ("unconditional_prior_relative_mc_error", relative_mc)]:
            result[name + "_range"] = [float(array[state].min()), float(array[state].max())]
        report["by_state"].append(result)
    report["bins_nonpositive_nominal"] = int(np.sum(nominal <= 0))
    (directory / "response_normalization.json").write_text(json.dumps(report,indent=2)+"\n")
    plot(directory, grid, acceptance, stability, purity, map_hash)


def plot(directory, grid, acceptance, stability, purity, map_hash):
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt
    import mplhep as hep
    from wums import plot_tools, output_tools
    hep.style.use(hep.style.ROOT)
    fig, axes = plt.subplots(3, 2, figsize=(13, 9), sharex="col", layout="constrained")
    for col, (yl, yh) in enumerate(np.unique(grid[:, :2], axis=0)):
        group = grid[grid[:, 0] == yl]
        for ax, data, label in zip(axes[:, col], (acceptance, stability, purity),
                                   ("Selected / produced", "Same cell / selected gen", "Same cell / selected reco")):
            for state, color in enumerate(("#18719b", "#c35a0c", "#008365")):
                ax.plot(range(len(group)), data[state, grid[:,0] == yl], marker=("o","s","^")[state], ms=4,
                        lw=1.2, label=rf"$\Upsilon$({state+1}S)", color=color)
            ax.set_ylim(0, 1.04)
            ax.set_ylabel(label, fontsize=14)
            ax.grid(axis="y", alpha=.2)
        axes[0,col].set_title(rf"${yl:g}\leq |Y|<{yh:g}$",fontsize=17)
        labels = [f"{lo:g}–{hi:g}" if np.isfinite(hi) else f"≥{lo:g}" for lo, hi in group[:,2:]]
        axes[-1,col].set_xticks(range(len(group)), labels, rotation=40, ha="right", fontsize=10)
        axes[-1,col].set_xlabel(r"Boson $p_T$ bin [GeV]",fontsize=14)
    axes[0,0].legend(loc="best", ncol=3, fontsize=10)
    fig.suptitle("Upsilon signal acceptance and kinematic migration   ·   2016 post-VFP",fontsize=18)
    out = directory/"plots"
    stem = "response_acceptance"
    plot_tools.save_pdf_and_png(out,stem,fig)
    output_tools.write_logfile(out,stem,args=argparse.Namespace(directory=str(directory)),wd=str(Path(__file__).resolve().parents[3]),
                               meta_info=dict(git_diff=source_diff([Path(__file__)]),map_sha256=map_hash))
    plt.close(fig)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("directory",type=Path)
    build(parser.parse_args().directory)
