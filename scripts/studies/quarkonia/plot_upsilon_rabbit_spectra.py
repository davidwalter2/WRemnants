"""Plot the masked Upsilon rate and Collins–Soper A_i from a mapped Rabbit fit."""

import argparse
import hashlib
import json
import os
from pathlib import Path
import shlex
import subprocess
import sys

import h5py
import hist
import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.ticker import NullLocator
import numpy as np

REPO = Path(__file__).resolve().parents[3]
sys.path.insert(0, str(REPO / "rabbit" / "bin"))
sys.path.insert(0, str(REPO))

import rabbit_plot_hists
from rabbit import io_tools
from wremnants.upsilon_samples import LUMINOSITY_FB
from wums import output_tools, plot_tools


def display_hist(source):
    """Use equal-width bin slots so the open pT bin has a defined display width."""
    if source.axes.name != ("ptVGen",):
        raise ValueError(f"Expected ptVGen spectrum, found {source.axes.name}")
    ax = hist.axis.Regular(source.axes[0].size, 0, source.axes[0].size, name="ptVGen")
    out = hist.Hist(ax, storage=hist.storage.Weight())
    out.values()[:] = source.values()
    out.variances()[:] = source.variances()
    return out


def plot_rapidity_spectra(spectra, state, args, provenance):
    """Run Rabbit's public CLI and retain the established report filenames."""
    out = Path(args.outdir).resolve()
    fit = str(Path(args.fit).resolve())
    script = args.rabbit_repo / "bin/rabbit_plot_hists.py"
    style = REPO / "wremnants/utilities/styles/styles.py"
    cap = provenance.get("lepton_pt_max_GeV")
    if cap is None and provenance.get("detector_selection") == "2016 post-VFP mz_dilepton isolated single-muon trigger and relaxed probe":
        # The original 60 GeV production predates the explicit cut metadata.
        cap = 60
    if state == "DY":
        lo, hi = provenance["dy_gen_mass_edges_GeV"]
        process = rf"DY (${lo:g}\leq m_{{\mu\mu}}<{hi:g}$ GeV)"
        rate_label = r"$d\sigma_{\rm UL}^{\mu\mu}/dp_{\rm T}$ [pb/GeV]"
    else:
        process = rf"$\Upsilon({state[1:]})$"
        rate_label = r"$\mathcal{B}_{\mu\mu}\,d\sigma_{\rm UL}/dp_{\rm T}$ [pb/GeV]"
    selection = "Work in progress"
    if provenance.get("combination_method"):
        selection += "  Combined"
    elif cap is not None:
        selection += rf"  $p_{{\rm T}}^\mu<{cap:g}$ GeV"

    common = [
        sys.executable, str(script), fit, "-o", str(out), "--config", str(style),
        "-m", "CompositeMapping", "--unfoldedXsec",
        *(["--ratioToData"] if state == "DY" else ["--prefitLabel", "Pythia 8"]),
        "--autoLowerRange", "--noUncertainty", "--chisq", "none",
        "--predName", "Model", "--dataName", "Unfolded data",
        "--title", "CMS", "--subtitle", selection, "--titlePos", "0",
        "--xlabel", process + r" pre-FSR $p_{\rm T}$ [GeV]",
        "--lumi", str(provenance["luminosity_fb_inverse"]), "--scaleTextSize", "0.78",
        "--legCols", "1", "--extraTextLoc", "0.05", "0.98",
    ]
    data, model = (spectra[stage][0] for stage in ("postfit", "prefit"))
    edges = data.axes["ptVGen"].edges
    widths = np.diff(edges)
    finite = np.isfinite(widths)
    tail = ["--openBinSummary"] if np.isposinf(edges[-1]) else []
    if not np.any(finite):
        raise ValueError("A differential distribution needs at least one finite pT interval")
    widths = widths[finite, None]
    model_density = model.values()[finite] / widths
    data_density = data.values()[finite] / widths
    error_density = np.sqrt(data.variances()[finite]) / widths
    lower = min(model_density.min(), (data_density - error_density).min())
    upper = max(model_density.max(), (data_density + error_density).max())
    predictions = {}
    if args.predictions:
        for key, kind in (("sigmaUL", "rates"), ("A0", "angular")):
            path = (args.predictions / f"{state}_{kind}.json").resolve()
            payload = json.loads(path.read_text())
            if payload["state"] != state:
                raise ValueError(f"Incorrect resonance in {path}")
            np.testing.assert_array_equal(payload["absY"], data.axes["absYVGen"].edges)
            predictions[key] = path
            if kind == "rates":
                for series in payload["series"]:
                    for values in series["values"].values():
                        v = np.array(values, dtype=float)[finite] / widths[:, 0]
                        if np.isfinite(v).any():
                            lower = min(lower, np.nanmin(v))
                            upper = max(upper, np.nanmax(v))
    if lower > 0:
        rate_scale = ["--logy", "--ylim", str(lower / 1.6), str(upper * 3.5)]
    else:
        rate_scale = ["--symlogY", "0.005"]
    # Keep the other bins readable when an ill-determined denominator gives a very large Ai.
    angular_scale = []
    if any(np.max(np.abs(h.values()[finite]) + np.sqrt(h.variances()[finite])) > 30 for h in spectra["postfit"][1:]):
        angular_scale = ["--symlogY", "1"]
    pythonpath = os.pathsep.join(filter(None, [str(args.rabbit_repo), os.environ.get("PYTHONPATH")]))
    style_hash = hashlib.sha256(style.read_bytes()).hexdigest()
    n_y = data.axes["absYVGen"].size
    for channel, observables, options in (
        (f"Select helicitySig:0 {state}_masked", ["sigmaUL"],
         ["--selectionAxes", "absYVGen", "--ylabel", rate_label, *(tail + ["pb"] if tail else []), *rate_scale]),
        (f"AngularCoefficients {state}_masked {state}_masked", ["A0", "A1", "A2"],
         ["--selectionAxes", "absYVGen", "ai", "--noBinWidthNorm", *tail, "--ylabel", r"$A_i$",
          "--diff" if state == "DY" else "--diffIfZeroReference", *angular_scale]),
    ):
        command = [*common, "--channels", channel, *options]
        prediction = predictions.get(observables[0])
        if prediction:
            command.extend(["--predictionJson", str(prediction)])
        subprocess.run(command, check=True, env=dict(os.environ, PYTHONPATH=pythonpath))
        native = "postfit_ptVGen_" + channel.replace(" ", "_").replace(":", "") + "_CompositeMapping"
        for iy in range(n_y):
            for i, obs in enumerate(observables):
                suffix = f"_absYVGen_{iy}" + (f"_ai_{i}" if len(observables) > 1 else "")
                stem = f"spectra_{state}_y{iy + 1}_{obs}"
                for extension in (".pdf", ".png", ".log"):
                    (out / (native + suffix + extension)).replace(out / (stem + extension))
                with (out / (stem + ".log")).open("a") as log:
                    log.write(f"\nRabbit CLI (shell-quoted):\nPYTHONPATH={shlex.quote(pythonpath)} {shlex.join(command)}\n"
                              f"Native figure: {native}{suffix}\n"
                              f"Mapped fit SHA-256: {provenance['input_sha256']}\n"
                              f"Rabbit commit: {provenance['rabbit_hash']}\n"
                              f"Rabbit plotting script SHA-256: {provenance['rabbit_renderer_sha256']}\n"
                              f"Style config SHA-256: {style_hash}\n")
                    if prediction:
                        log.write(f"Prediction input:\n{prediction.read_text()}\n")

    return [out / f"spectra_{state}_y{iy+1}_{obs}.pdf"
            for iy in range(n_y) for obs in ("sigmaUL", "A0", "A1", "A2")]


def plot_state(channels, state, args, provenance):
    masked = state + "_masked"
    ul = channels[f"Select helicitySig:0 {masked}"]
    ai = channels[f"AngularCoefficients {masked} {masked}"]
    spectra = {}
    for stage in ("prefit", "postfit"):
        name = f"hist_{stage}_inclusive"
        rates = ul[name].get()
        angles = ai[name].get()
        np.testing.assert_equal(angles.axes["ptVGen"].edges, rates.axes["ptVGen"].edges)
        np.testing.assert_equal(list(angles.axes["ai"]), [0, 1, 2])
        spectra[stage] = [rates] + [angles[{"ai": i}] for i in range(3)]

    if "absYVGen" in spectra["postfit"][0].axes.name:
        return plot_rapidity_spectra(spectra, state, args, provenance)

    # Older single-rapidity studies also publish a four-panel summary.
    rabbit_args = rabbit_plot_hists.make_parser().parse_args([
        args.fit, "--unfoldedXsec", "--noLowerPanel", "--noBinWidthNorm", "--dataName", "Unfolded data",
        *([] if state == "DY" else ["--prefitLabel", "Pythia 8"]),
    ])
    edges = spectra["postfit"][0].axes[0].edges
    np.testing.assert_equal(edges, spectra["prefit"][0].axes[0].edges)
    ticks = [
        f"{lo:g}–{hi:g}" if np.isfinite(hi) else f"≥{lo:g}"
        for lo, hi in zip(edges[:-1], edges[1:])
    ]
    fig, axs = plt.subplots(2, 2, sharex=True, figsize=(10.6, 7.7))
    fig.subplots_adjust(
        left=0.114, right=0.976, top=0.81, bottom=0.105, hspace=0.18, wspace=0.26
    )
    labels = [
        r"$\sigma_{\mathrm{UL}}\,\mathcal{B}_{\mu\mu}$ [pb / bin]",
        r"$A_0$", r"$A_1$", r"$A_2$",
    ]
    values = {}
    for i, (ax, label) in enumerate(zip(axs.flat, labels)):
        prefit = display_hist(spectra["prefit"][i])
        postfit = display_hist(spectra["postfit"][i])
        err = np.sqrt(postfit.variances())
        model, data = prefit.values(), postfit.values()
        if not np.all(np.isfinite([model, data, err])):
            raise ValueError(f"Nonfinite spectrum or uncertainty for {state} {label}")
        rabbit_plot_hists.make_plot(
            h_data=postfit, h_inclusive=prefit, h_stack=[], axes=prefit.axes,
            outdir=None, config=None, colors=[], labels=[], args=rabbit_args,
            binwnorm=None, counts=False, panel_axis=ax,
        )
        upper = max(model.max(), (data + err).max())
        lower = min(model.min(), (data - err).min())
        if i == 0 and lower > 0:
            ax.set_yscale("log")
            ax.set_ylim(lower / 1.55, upper * 1.55)
        else:
            margin = 0.12 * (upper - lower) or 0.1
            ax.set_ylim(lower - margin, upper + margin)
        ax.set_xlim(0, len(ticks))
        ax.set_xticks(np.arange(len(ticks)) + 0.5, labels=ticks)
        ax.xaxis.set_minor_locator(NullLocator())
        ax.tick_params(axis="both", labelsize=14)
        ax.set_ylabel(label, loc="center", fontsize=18)
        ax.set_xlabel(
            r"Pre-FSR $p_{\mathrm{T}}$ bin [GeV]" if i >= 2 else "", fontsize=15
        )
        values[("sigmaUL_pb", "A0", "A1", "A2")[i]] = {
            "prefit": model.tolist(), "postfit": data.tolist(), "postfit_std": err.tolist()
        }

    fig.text(0.115, 0.948, "CMS", fontweight="bold", fontsize=23)
    fig.text(0.201, 0.948, "Work in progress", style="italic", fontsize=17)
    fig.text(
        0.975, 0.948, rf"{provenance['luminosity_fb_inverse']:.1f} fb$^{{-1}}$ (13 TeV)",
        ha="right", fontsize=17,
    )
    selection = rf"$\Upsilon({state[1:]}) \to \mu^+\mu^-$,   $|Y| < 1.4$"
    binning = provenance["detector_angular_binning"]
    if binning.get("phi_binning") == "fixed_abs_phi_over_pi":
        if "n_costheta_bins" in binning:
            selection += rf"   ·   {binning['n_costheta_bins']}×{binning['n_phi_bins']} folded bins"
        else:
            selection += r"   ·   Folded $|\phi^*|$"
    fig.text(0.115, 0.882, selection, fontsize=17)
    handles, names = axs[0, 0].get_legend_handles_labels()
    fig.legend(handles, names, loc="center right", bbox_to_anchor=(0.983, 0.89),
               ncol=2, frameon=False, fontsize=14, handlelength=1.8)
    stem = "spectra_" + state
    plot_tools.save_pdf_and_png(args.outdir, stem, fig)
    plt.close(fig)
    output_tools.write_logfile(args.outdir, stem, args=args, wd=str(REPO), meta_info={
        **provenance, "resonance": state,
        "pt_bins_GeV": ticks, "reference": "prefit isotropic Collins–Soper model",
        "uncertainties": "one standard deviation from the observed postfit covariance",
        "rate_definition": "pre-FSR cross section times dimuon branching fraction, integrated in each pT bin, |Y| < 1.4",
        "angular_definition": "Ai = H_i / H_UL within each pT bin",
        "spectra": values,
    })


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("fit", help="Observed Rabbit fit result with the UL and angular coefficient mappings")
    parser.add_argument("-o", "--outdir", required=True)
    parser.add_argument("--predictions", type=Path, help="Overlay Y{n}S_{rates,angular}.json inputs for the three Upsilon states only")
    parser.add_argument("--rabbit-repo", type=Path, default=REPO / "rabbit",
                        help="Rabbit checkout providing the differential plotting command")
    args = parser.parse_args()
    args.rabbit_repo = args.rabbit_repo.resolve()
    Path(args.outdir).mkdir(parents=True, exist_ok=True)
    input_hash = hashlib.sha256()
    with open(args.fit, "rb") as src:
        for chunk in iter(lambda: src.read(1 << 20), b""):
            input_hash.update(chunk)
    # The WRemnants worktree can contain unrelated ongoing studies. Record the
    # plot source and only the Rabbit renderer changes needed to reproduce it.
    rabbit_repo = args.rabbit_repo
    renderer = rabbit_repo / "bin/rabbit_plot_hists.py"
    provenance = {
        "input_sha256": input_hash.hexdigest(),
        "plot_source": Path(__file__).read_text(),
        "rabbit_hash": subprocess.check_output(
            ["git", "rev-parse", "HEAD"], cwd=rabbit_repo, text=True
        ).strip(),
        "git_diff": subprocess.check_output(
            ["git", "diff", "HEAD", "--", str(renderer.relative_to(rabbit_repo))],
            cwd=rabbit_repo, text=True,
        ),
        "rabbit_renderer_sha256": hashlib.sha256(renderer.read_bytes()).hexdigest(),
    }
    with h5py.File(args.fit) as f:
        if "results" not in f:
            raise ValueError("An observed data fit is required")
        result, metadata = io_tools.get_fitresult(f, meta=True)
        metadata_input = metadata["meta_info_input"]["meta_info"]
        provenance["luminosity_fb_inverse"] = metadata_input.get("luminosity_pb_inverse", 1000 * LUMINOSITY_FB) / 1000
        if "detector_selection" in metadata_input:
            provenance["detector_selection"] = metadata_input["detector_selection"]
        if "lepton_pt_max_GeV" in metadata_input:
            provenance["lepton_pt_max_GeV"] = metadata_input["lepton_pt_max_GeV"]
        provenance["detector_angular_binning"] = metadata_input.get("detector_angular_binning", {})
        if "dy_gen_mass_edges_GeV" in metadata_input:
            provenance["dy_gen_mass_edges_GeV"] = metadata_input["dy_gen_mass_edges_GeV"]
        if "combination_method" in metadata_input:
            provenance["combination_method"] = metadata_input["combination_method"]
        channels = result["mappings"]["CompositeMapping"]["channels"]
        pages = []
        for state in metadata_input.get("unfolded_states", ("Y1S", "Y2S", "Y3S")):
            if args.predictions and state == "DY":
                continue
            pages.extend(plot_state(channels, state, args, provenance) or [])
        if pages:
            from report_upsilon_joint_fit import assemble
            assemble(pages, Path(args.outdir) / "spectra.pdf")


if __name__ == "__main__":
    main()
