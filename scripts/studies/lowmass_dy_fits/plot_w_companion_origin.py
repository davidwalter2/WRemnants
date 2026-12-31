"""Plot W companion origins and compare reconstructed W, DY and Υ shapes.

Run with the CMS plotting environment and the repository on PYTHONPATH:
  python scripts/studies/lowmass_dy_fits/plot_w_companion_origin.py \
    --input spectra.csv --outdir plots

Each stage gets one W stack per observable. The legend reports yield fractions
over the whole histogram. The loose and rejected stages also get unit-area
overlays (*_compare). The last bin includes overflow except for eta.
"""

import argparse
import csv
import hashlib
from collections import defaultdict
from pathlib import Path

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt
import mplhep as hep
import numpy as np
from wums import logging, output_tools, plot_tools
from wremnants.utilities.styles.styles import process_colors

hep.style.use(hep.style.ROOT)
logger = logging.child_logger(__name__)
HERE = Path(__file__).resolve()
ROOT = HERE.parents[3]

STAGES = {
    "outside": r"Low-mass veto, $0.4\leq\Delta R<1$",
    "inside": r"Low-mass veto, $\Delta R<0.4$",
    "noDz": r"OS, $m_{\mu\mu}<12$ GeV, $\Delta R<1$, before $d_z$ cut",
    "standard": "Standard second-muon veto, either sign",
    "loose": r"After standard veto, loose OS companion, $p_T>3$ GeV",
    "rejected": "After standard veto, rejected by low-mass veto",
}
VARIABLES = {
    "mass": (r"$m_{\mu\mu}$ [GeV]", "GeV"),
    "dr": (r"$\Delta R(\mu_{\rm tag},\mu_{\rm comp})$", ""),
    "dz": (r"$|d_z^{\rm comp}-d_z^{\rm tag}|$ [cm]", "cm"),
    "pt": (r"Companion $p_T$ [GeV]", "GeV"),
    "eta": (r"Companion $\eta$", ""),
    "iso": ("Companion relative isolation", ""),
    "dxy": (r"Companion $|d_{xy}^{\rm BS}|$ [cm]", "cm"),
    "dzsig": (r"$|\Delta d_z|/\sqrt{\sigma^2_{\rm tag}+\sigma^2_{\rm comp}}$", ""),
}
ORIGINS = {
    "unmatched": ("No gen match", "#9C9CA1"),
    "b": ("Bottom", process_colors["QCD"]),
    "c": ("Charm", process_colors["Rare"]),
    "light": (r"$\pi$ or K", process_colors["NonpromptTop"]),
    "secondary": ("Other secondary", "#C2AD91"),
    "gamma": (r"$\gamma$ parent", process_colors["PhotonInduced"]),
    "onium": ("Quarkonium", process_colors["Quarkonia"]),
    "tau": (r"Prompt $\tau$ decay", process_colors["Wtaunu"]),
    "pair": ("Extra prompt pair", "#297491"),
    "prompt": ("Other prompt", process_colors["Prompt"]),
    "Z": ("Z parent", process_colors["Z"]),
}
PROCESSES = {
    "W": (r"W incl. $\tau$", process_colors["W"], "-"),
    "DY": (r"DY $m_{\mu\mu}<10$ GeV", process_colors["ZmumuLowMass"], "--"),
    "Y": (r"$\Upsilon$(1S, 2S, 3S)", process_colors["Quarkonia"], "-."),
}


def read_spectra(path):
    """Retain signed yields and their variances, including any folded overflow."""
    spectra = defaultdict(lambda: defaultdict(dict))
    with path.open() as stream:
        for r in csv.DictReader(stream):
            stage, var = r["stage"], r["variable"]
            sample, origin = r["sample"], r["origin"]
            key = (sample, origin)
            if stage not in STAGES or var not in VARIABLES or sample not in PROCESSES:
                raise ValueError(f"Unknown input category {r}")
            if origin not in (ORIGINS if sample == "W" else {"all"}):
                raise ValueError(f"Unknown origin {r}")
            lo, hi, y, v = (float(r[k]) for k in ("low", "high", "yield", "variance"))
            bins = spectra[stage, var][key]
            if not np.isfinite([lo, hi, y, v]).all() or hi <= lo or v < 0 or (lo, hi) in bins:
                raise ValueError(f"Invalid or duplicate input bin {r}")
            bins[lo, hi] = y, v
    if not spectra:
        raise ValueError(f"No histograms in {path}")
    for (stage, var), series in spectra.items():
        bins = sorted(set().union(*series.values()))
        edges = np.array([b[0] for b in bins] + [bins[-1][1]])
        if not np.allclose(edges[1:], [b[1] for b in bins]):
            raise ValueError(f"Inconsistent bin edges for {stage}, {var}")
        arrays = {k: np.array([values.get(b, (0., 0.)) for b in bins]).T
                  for k, values in series.items()}
        yield stage, var, edges, arrays


def draw(args, stage, var, edges, spectra, compare, digest):
    widths = np.diff(edges)
    centers = edges[:-1] + widths / 2
    components = {o: spectra["W", o] for o in ORIGINS if ("W", o) in spectra}
    w, variance = np.sum(list(components.values()), axis=0)
    if w.sum() <= 0:
        raise ValueError(f"Nonpositive W yield in {stage}/{var}")

    fig, ax = plt.subplots(figsize=(10.9, 6.0))
    fig.subplots_adjust(left=.11, right=.72, bottom=.17, top=.86)
    hep.cms.label("", data=False, ax=ax, loc=0, fontsize=15,
                  rlabel=r"16.8 fb$^{-1}$ (13 TeV)")
    ax.tick_params(labelsize=13)
    ax.grid(axis="y", alpha=.22)
    ax.set_axisbelow(True)
    xlabel, unit = VARIABLES[var]
    ax.set_xlabel(xlabel, fontsize=16)
    ax.set_xlim(edges[0], edges[-1])
    # Keep the first bins visible alongside the long positive tails. Retain
    # the exact zero boundary and normalize to the original physical widths.
    wide = {
        "dz": (.2, [0, .05, .1, .15, .2, .5, 1, 2, 5, 10]),
        "dxy": (.02, [0, .005, .01, .015, .02, .05, .1, .2, .5]),
        "iso": (1, [0, .25, .5, .75, 1, 2, 5, 10, 15]),
        "dzsig": (5, [0, 1, 2, 3, 4, 5, 10, 20, 50, 100]),
    }
    if var in wide and edges[-1] > wide[var][0]:
        threshold, ticks = wide[var]
        ax.set_xscale("symlog", linthresh=threshold)
        ticks = [t for t in ticks if edges[0] <= t <= edges[-1]]
        ax.set_xticks(ticks, [f"{v:g}" for v in ticks])
    ax.text(.03, .955, STAGES[stage], transform=ax.transAxes, fontsize=13, va="top")
    if compare:
        densities = []
        for sample, (label, color, ls) in PROCESSES.items():
            y = w if sample == "W" else spectra[sample, "all"][0]
            if y.sum() <= 0:
                raise ValueError(f"Nonpositive total in {stage}/{var}/{sample}")
            density = y / (y.sum() * widths)
            densities.append(density)
            ax.stairs(density, edges, baseline=None, color=color, lw=2.5, ls=ls, label=label)
        ylabel = "Probability density" + (f" [1/{unit}]" if unit else "")
        title = "Unit area"
        envelope = np.array(densities)
    else:
        cumulative = np.zeros_like(w)
        # Largest contributions at the base of the stack. Keep the same order
        # in the legend so that the first listed origin starts from zero.
        for origin, (y, v) in sorted(components.items(), key=lambda t: -t[1][0].sum()):
            if not np.any(v) and not np.any(y):
                continue
            label, color = ORIGINS[origin]
            fraction = 100 * y.sum() / w.sum()
            number = "<0.1" if 0 < fraction < .1 else f"{fraction:.1f}"
            ax.stairs((cumulative+y)/widths, edges, baseline=cumulative/widths,
                      fill=True, facecolor=color, edgecolor="#333333", lw=.45,
                      label=f"{label}  {number}%")
            cumulative += y
        populated = variance > 0
        ax.errorbar(centers[populated], (w/widths)[populated],
                    yerr=(np.sqrt(variance)/widths)[populated], fmt="k.",
                    markersize=3.5, lw=1, capsize=1.5, label="Total W, MC stat.")
        ylabel = "Events / " + (unit or "unit")
        title = r"W incl. $\tau$ · companion origin"
        envelope = np.array([w / widths, (w + np.sqrt(variance)) / widths])
    ax.set_ylabel(ylabel, fontsize=16)
    ax.legend(loc="upper left", bbox_to_anchor=(1.015, 1.02), fontsize=12,
              title=title, title_fontsize=13, frameon=False, handlelength=1.65,
              handletextpad=.5, labelspacing=.55, borderaxespad=0, alignment="left")
    peak = envelope.max()
    positive = envelope[envelope > 0]
    # Resolve narrow impact-parameter peaks and long tails on a log scale.
    if stage in ("inside", "outside") and np.min(envelope) >= 0:
        ax.set_yscale("log")
        ax.set_ylim(*( (1e-6, 100.) if compare else (1., 5e5) ))
        if stage == "outside":
            ax.axvline(2., color="#354a54", lw=1.2, ls=":")
            ax.text(2.1, .81, "I = 2", transform=ax.get_xaxis_transform(), fontsize=12)
    elif np.min(envelope) >= 0 and peak > 40 * np.median(positive):
        ax.set_yscale("log")
        ax.set_ylim(positive.min() * .55, peak * (peak / positive.min())**.18)
    else:
        ax.set_ylim(min(0., envelope.min() * 1.2), peak * 1.21)
    if var != "eta":
        ax.text(1.02, .02, "Last bin includes overflow", va="bottom",
                transform=ax.transAxes, fontsize=11, color=".32")

    directory = Path(args.outdir) / stage
    directory.mkdir(parents=True, exist_ok=True)
    name = var + ("_compare" if compare else "")
    plot_tools.save_pdf_and_png(str(directory), name, fig=fig)
    output_tools.write_logfile(str(directory), name, args=args, wd=str(ROOT),
        meta_info={"spectra_sha256": digest, "stage": stage, "variable": var,
                   "plot_script": HERE.read_text()})
    plt.close(fig)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--input", required=True, help="Weighted spectra.csv")
    parser.add_argument("--outdir", required=True, help="Base plot directory")
    args = parser.parse_args()
    path = Path(args.input)
    digest = hashlib.sha256(path.read_bytes()).hexdigest()
    for stage, var, edges, spectra in read_spectra(path):
        logger.info(f"Plotting {stage}/{var}")
        draw(args, stage, var, edges, spectra, False, digest)
        if stage != "standard":
            draw(args, stage, var, edges, spectra, True, digest)


if __name__ == "__main__":
    main()
