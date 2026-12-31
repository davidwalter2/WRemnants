"""Plot Z resolution-weight closure and pixel-hit probability calibration."""
import argparse
import json
import hashlib
from pathlib import Path
import matplotlib.pyplot as plt
import mplhep as hep
import numpy as np
from wums import output_tools, plot_tools


def single_file(args):
    fig, axes = plt.subplots(2, 1, figsize=(13, 8), sharex=True)
    for path, label, color, offset in ((args.flow, "Pilot flow", "#007680", -0.13),
                                       (args.onnx, "Production ONNX", "#a94718", 0.13)):
        report = json.loads(Path(path).read_text())
        mu = report["muon_closure"]["inclusive"]
        modes = np.arange(72) + offset
        axes[0].errorbar(modes, 1e4*np.array(mu["mean_weight_minus_one"]),
                         1e4*np.array(mu["paired_se"]), fmt=".", markersize=6, color=color, label=label)
        rows = report["variations"]
        axes[1].errorbar(modes, [r["flow_minus_brute_projection_MeV"] for r in rows],
                         [r["flow_minus_brute_projection_MeV_se"] for r in rows],
                         fmt=".", markersize=6, color=color)
    for ax in axes:
        ax.axhline(0, color="black", lw=0.8)
        for edge in (23.5, 47.5):
            ax.axvline(edge, color="0.6", lw=0.8, ls=":")
        ax.tick_params(labelsize=13)
    axes[0].legend(ncol=2, fontsize=14)
    axes[0].set_ylabel(r"$10^4\,(\langle w\rangle-1)$", fontsize=17)
    axes[1].set_ylabel("Weight − object\nmass projection [MeV]", fontsize=16)
    axes[1].set(xlim=(-1.5,72), xlabel="Resolution eigenvariation (unit displacement)")
    axes[0].set_title("Held-out Z simulation, one NanoAOD file", loc="left", fontsize=19)
    fig.subplots_adjust(hspace=.12)
    return "z_pilot_closure"


def ensemble(args):
    result = json.loads(Path(args.ensemble).read_text())
    modes = np.arange(24)
    fig, (mass, norm) = plt.subplots(2, 1, figsize=(11, 8), sharex=True)
    for name, label, color, offset in (("flow", "Pilot flow", "#007680", -0.21),
                                       ("onnx", "Production ONNX", "#a94718", 0.21)):
        projection = result["projections"][name]
        mass.errorbar(modes + offset, projection["per_mode_MeV"][:24],
                      projection["per_mode_se_MeV"][:24], fmt="o", ms=5,
                      color=color, elinewidth=1.4, label=label)
        means = result["normalization"]["loose"][name]
        norm.errorbar(modes + offset, 1e5 * np.array(means["per_mode"][:24]),
                      1e5 * np.array(means["per_mode_file_se"][:24]),
                      fmt="o", ms=5, color=color, elinewidth=1.4)
    mass.plot(modes, result["reference_projections"]["brute10"][:24], "k_",
              ms=12, mew=2.5, label="Object reference")
    mass.set_ylabel("Mass projection\n[MeV per nuisance unit]", fontsize=15)
    norm.set_ylabel(r"$10^5\,(\langle w\rangle-1)$", fontsize=18)
    norm.set_xlabel(r"Resolution eigenvariation of the $p_{\mathrm{T}}^2$ term", fontsize=16)
    mass.legend(ncol=3, fontsize=12, loc="lower center", bbox_to_anchor=(.5, 1.01))
    fig.suptitle(f"Held-out Z simulation · {result['n_files']} independent NanoAOD files",
                 fontsize=19, y=0.995)
    norm.set(xlim=(-.6, 23.6), xticks=np.arange(0, 24, 2))
    for ax in (mass, norm):
        ax.axhline(0, color="0.55", lw=.8, zorder=0)
        ax.tick_params(labelsize=13)
    fig.subplots_adjust(top=.87, hspace=.11)
    return "z_flow_ensemble"


def pixel_calibration(args):
    result = json.loads(Path(args.pixel).read_text())
    fig, (curve, residual) = plt.subplots(2, 1, figsize=(8.2, 7), sharex=True,
                                          gridspec_kw={"height_ratios": [2, 1]})
    for name, label, color, symbol in (("raw", "Flow", "#a94718", "o"),
                                        ("calibrated", "Calibrated flow", "#007680", "s")):
        bins = [v for v in result["reliability"][name] if v["n"]]
        prediction = np.array([v["mean_" + name] for v in bins])
        observed = np.array([v["observed_fraction"] for v in bins])
        curve.errorbar(100 * prediction, 100 * observed,
                       [100 * v["empirical_se"] for v in bins],
                       label=label, fmt=symbol, ms=5.5, color=color)
        residual_error = "calibrated_residual_se_with_calibration" if name == "calibrated" else "raw_residual_se"
        residual.errorbar(100 * prediction, 100 * (prediction - observed),
                          [100 * v[residual_error] for v in bins],
                          fmt=symbol, ms=5.5, color=color)
    curve.plot([.03, 100], [.03, 100], ls="--", lw=1, color="0.45")
    curve.legend(loc="upper left", fontsize=13)
    curve.set(yscale="log", ylabel="Observed zero-hit fraction [%]")
    residual.axhline(0, lw=.8, color="0.45")
    residual.set(xscale="log", xlabel="Predicted zero-hit probability [%]",
                 ylabel="Predicted − observed\n[percentage points]", xlim=(.15, 110))
    curve.set_title("Pixel hits in held-out Z simulation", loc="left", fontsize=18)
    for ax in (curve, residual):
        ax.tick_params(labelsize=13)
        ax.yaxis.label.set_size(15)
    residual.xaxis.label.set_size(15)
    fig.subplots_adjust(hspace=.12)
    return "z_flow_pixel_calibration"


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--ensemble", help="multi-file score aggregate")
    parser.add_argument("--pixel", help="held-out zero-hit calibration results")
    parser.add_argument("--flow", help="single-file flow closure")
    parser.add_argument("--onnx", help="single-file ONNX closure")
    parser.add_argument("--outdir", required=True)
    args = parser.parse_args()
    if bool(args.flow) != bool(args.onnx) or sum(map(bool, (args.ensemble, args.pixel, args.flow))) != 1:
        parser.error("Supply --ensemble, --pixel, or the pair --flow and --onnx")
    hep.style.use(hep.style.ROOT)
    if args.pixel:
        name = pixel_calibration(args)
    elif args.ensemble:
        name = ensemble(args)
    else:
        name = single_file(args)
    Path(args.outdir).mkdir(exist_ok=True, parents=True)
    plot_tools.save_pdf_and_png(args.outdir, name)
    script = Path(__file__).resolve()
    output_tools.write_logfile(args.outdir, name, args=args, wd=str(script.parent),
                               meta_info={"plot_script_sha256": hashlib.sha256(script.read_bytes()).hexdigest(),
                                          "git_diff": "Pilot plotting script recorded by SHA-256."})


if __name__ == "__main__":
    main()
