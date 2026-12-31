"""Plot the masked Upsilon rate and Collins–Soper A_i from a mapped Rabbit fit."""

import argparse
import hashlib
import subprocess
import sys
from pathlib import Path

import h5py
import hist
import matplotlib.pyplot as plt
import numpy as np
from matplotlib.ticker import NullLocator

from rabbit import io_tools
from scripts.studies.quarkonia.masked_quarkonia import UPSILON_LUMINOSITY_FB
from wums import output_tools, plot_tools

REPO = Path(__file__).resolve().parents[3]
RABBIT = REPO / "rabbit"


def display_hist(source):
    """Use equal-width bin slots so the open pT bin has a defined display width."""
    if source.axes.name != ("ptVGen",):
        raise ValueError(f"Expected ptVGen spectrum, found {source.axes.name}")
    if source.storage_type != hist.storage.Weight:
        raise ValueError(
            "Run rabbit_fit with --computeHistErrors to get spectrum errors"
        )
    ax = hist.axis.Regular(source.axes[0].size, 0, source.axes[0].size, name="ptVGen")
    out = hist.Hist(ax, storage=hist.storage.Weight())
    out.values()[:] = source.values()
    out.variances()[:] = source.variances()
    return out


def plot_state(channels, state, args, provenance):
    masked = state + "_masked"
    ul = channels[f"Select helicitySig:0 {masked}"]
    ai = channels[f"AngularCoefficients {masked} {masked}"]
    spectra = {}
    for stage in ("prefit", "postfit"):
        name = f"hist_{stage}_inclusive"
        rates = ul[name].get()
        angles = ai[name].get()
        if rates.axes.name not in (
            ("ptVGen",),
            ("ptVGen", "absYVGen"),
        ) or angles.axes.name != rates.axes.name + ("ai",):
            raise ValueError(
                f"Unexpected {state} axes {rates.axes.name}, {angles.axes.name}"
            )
        np.testing.assert_array_equal(list(angles.axes["ai"]), [0, 1, 2])
        for axis in rates.axes:
            np.testing.assert_array_equal(axis.edges, angles.axes[axis.name].edges)
        spectra[stage] = [rates] + [angles[{"ai": i}] for i in range(3)]

    rates = spectra["postfit"][0]
    if rates.axes != spectra["prefit"][0].axes:
        raise ValueError(f"Prefit and postfit binning differ for {state}")
    resolved = "absYVGen" in rates.axes.name
    # Legacy one-bin barrel fits have neither an explicit rapidity axis nor metadata.
    edges = rates.axes["absYVGen"].edges if resolved else [0.0, 1.4]
    y_edges = provenance.get("gen_absy_edges", edges)
    if resolved:
        np.testing.assert_array_equal(edges, y_edges)
    elif len(y_edges) != 2:
        raise ValueError("Multiple rapidity bins without an absYVGen axis")
    for iy, (lo, hi) in enumerate(zip(y_edges[:-1], y_edges[1:])):
        sliced = (
            {stage: [h[{"absYVGen": iy}] for h in hs] for stage, hs in spectra.items()}
            if resolved
            else spectra
        )
        stem = f"spectra_{state}" + (f"_y{iy + 1}" if resolved else "")
        plot_slice(sliced, state, args, provenance, lo, hi, stem)


def plot_slice(spectra, state, args, provenance, lo, hi, stem):
    import rabbit_plot_hists

    rabbit_args = rabbit_plot_hists.make_parser().parse_args(
        [
            args.fit,
            "--unfoldedXsec",
            "--noLowerPanel",
            "--noBinWidthNorm",
            "--dataName",
            "Unfolded data",
        ]
    )
    edges = spectra["postfit"][0].axes[0].edges
    ticks = [
        f"{lo:g}–{hi:g}" if np.isfinite(hi) else f"≥{lo:g}"
        for lo, hi in zip(edges[:-1], edges[1:])
    ]
    fig, axs = plt.subplots(2, 2, sharex=True, figsize=(12, 8))
    fig.subplots_adjust(
        left=0.114, right=0.976, top=0.80, bottom=0.15, hspace=0.18, wspace=0.26
    )
    labels = [
        (
            r"$\sigma_{\mathrm{UL}}^{\mu\mu}$ [pb / bin]"
            if state == "DY"
            else r"$\sigma_{\mathrm{UL}}\,\mathcal{B}_{\mu\mu}$ [pb / bin]"
        ),
        r"$A_0$",
        r"$A_1$",
        r"$A_2$",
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
            h_data=postfit,
            h_inclusive=prefit,
            h_stack=[],
            axes=prefit.axes,
            outdir=None,
            config=None,
            colors=[],
            labels=[],
            args=rabbit_args,
            binwnorm=None,
            counts=False,
            panel_axis=ax,
        )
        upper = max(model.max(), (data + err).max())
        lower = min(model.min(), (data - err).min())
        if i == 0 and lower > 0:
            ax.set_yscale("log")
            ax.set_ylim(lower / 1.55, upper * 1.55)
        elif i == 0 or max(abs(lower), abs(upper)) > 30:
            ax.set_yscale("symlog", linthresh=0.005 if i == 0 else 1)
            ax.margins(y=0.1)
        else:
            margin = 0.12 * (upper - lower) or 0.1
            ax.set_ylim(lower - margin, upper + margin)
        ax.set_xlim(0, len(ticks))
        ax.set_xticks(np.arange(len(ticks)) + 0.5, labels=ticks)
        ax.xaxis.set_minor_locator(NullLocator())
        ax.tick_params(axis="x", labelsize=12, labelrotation=45)
        ax.tick_params(axis="y", labelsize=13)
        ax.set_ylabel(label, loc="center", fontsize=18)
        ax.set_xlabel(
            r"Pre-FSR $p_{\mathrm{T}}$ bin [GeV]" if i >= 2 else "", fontsize=15
        )
        values[("sigmaUL_pb", "A0", "A1", "A2")[i]] = {
            "prefit": model.tolist(),
            "postfit": data.tolist(),
            "postfit_std": err.tolist(),
        }

    fig.text(0.115, 0.948, "CMS", fontweight="bold", fontsize=23)
    fig.text(0.201, 0.948, "Work in progress", style="italic", fontsize=17)
    fig.text(
        0.975,
        0.948,
        rf"{provenance['luminosity_fb_inverse']:.1f} fb$^{{-1}}$ (13 TeV)",
        ha="right",
        fontsize=17,
    )
    if state == "DY":
        process = "DY"
        if "dy_gen_mass_edges_GeV" in provenance:
            ml, mh = provenance["dy_gen_mass_edges_GeV"]
            process += rf" ($ {ml:g}\leq m_{{\mu\mu}}<{mh:g}$ GeV)"
    else:
        process = rf"$\Upsilon({state[1:]}) \to \mu^+\mu^-$"
    selection = process + rf",   $ {lo:g} \leq |Y| < {hi:g}$"
    if provenance.get("combination_method"):
        selection += "   ·   Combined"
    elif "lepton_pt_max_GeV" in provenance:
        selection += (
            rf"   ·   $p_{{\rm T}}^\mu<{provenance['lepton_pt_max_GeV']:g}$ GeV"
        )
    fig.text(0.115, 0.872, selection, fontsize=14)
    handles, names = axs[0, 0].get_legend_handles_labels()
    fig.legend(
        handles,
        names,
        loc="center right",
        bbox_to_anchor=(0.983, 0.88),
        ncol=2,
        frameon=False,
        fontsize=14,
        handlelength=1.8,
    )
    plot_tools.save_pdf_and_png(args.outdir, stem, fig)
    plt.close(fig)
    output_tools.write_logfile(
        args.outdir,
        stem,
        args=args,
        wd=str(REPO),
        meta_info={
            **provenance,
            "resonance": state,
            "pt_bins_GeV": ticks,
            "absY_bin": [lo, hi],
            "uncertainties": "one observed postfit standard deviation",
            "rate_definition": "pre-FSR dimuon cross section per pT and |Y| bin",
            "angular_definition": "Ai = H_i / H_UL within each pT bin",
            "spectra": values,
        },
    )


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument(
        "fit",
        help="Observed Rabbit fit result with the UL and angular coefficient mappings",
    )
    parser.add_argument("-o", "--outdir", required=True)
    parser.add_argument("--predictions", help=argparse.SUPPRESS)
    parser.add_argument(
        "--rabbit-repo", default=str(RABBIT), help="Path to the pinned Rabbit checkout"
    )
    args = parser.parse_args()
    if args.predictions:
        parser.error("The pinned Rabbit plotter does not support --predictions")
    if Path(args.rabbit_repo).resolve() != RABBIT.resolve():
        parser.error(f"Use the pinned Rabbit checkout at {RABBIT}")
    sys.path.insert(0, str(RABBIT / "bin"))
    Path(args.outdir).mkdir(parents=True, exist_ok=True)
    input_hash = hashlib.sha256()
    with open(args.fit, "rb") as src:
        for chunk in iter(lambda: src.read(1 << 20), b""):
            input_hash.update(chunk)
    renderer = RABBIT / "bin/rabbit_plot_hists.py"
    provenance = {
        "input_sha256": input_hash.hexdigest(),
        "rabbit_hash": subprocess.check_output(
            ["git", "rev-parse", "HEAD"], cwd=RABBIT, text=True
        ).strip(),
        "rabbit_renderer_sha256": hashlib.sha256(renderer.read_bytes()).hexdigest(),
    }
    with h5py.File(args.fit) as f:
        if "results" not in f:
            raise ValueError("An observed data fit is required")
        result, metadata = io_tools.get_fitresult(f, meta=True)
        metadata_input = metadata["meta_info_input"]["meta_info"]
        provenance["luminosity_fb_inverse"] = (
            metadata_input.get("luminosity_pb_inverse", 1000 * UPSILON_LUMINOSITY_FB)
            / 1000
        )
        for key in (
            "detector_selection",
            "lepton_pt_max_GeV",
            "detector_angular_binning",
            "dy_gen_mass_edges_GeV",
            "combination_method",
            "gen_absy_edges",
            "reference",
        ):
            if key in metadata_input:
                provenance[key] = metadata_input[key]
        channels = result["mappings"]["CompositeMapping"]["channels"]
        for state in metadata_input.get("unfolded_states", ("Y1S", "Y2S", "Y3S")):
            plot_state(channels, state, args, provenance)


if __name__ == "__main__":
    main()
