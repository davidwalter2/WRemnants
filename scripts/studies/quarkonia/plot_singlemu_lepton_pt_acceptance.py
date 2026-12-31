"""Plot the observed dimuons gained by raising the lepton pT cap."""

import argparse
import csv
import hashlib
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import mplhep as hep
import numpy as np
from wums import output_tools, plot_tools


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("counts", type=Path, help="Validated cumulative cut-comparison CSV")
    parser.add_argument("outdir", type=Path)
    args = parser.parse_args()
    with args.counts.open() as src:
        data = [row for row in csv.DictReader(src) if row["process"] == "data"]
    edges = np.array([float(row["reco_pt_at_least_GeV"]) for row in data])
    if edges.size < 2 or edges[0] != 0 or not np.all(np.diff(edges) > 0):
        raise ValueError("Expected increasing cumulative thresholds starting at zero")

    def disjoint(column):
        cumulative = np.array([float(row[column]) for row in data])
        counts = -np.diff(cumulative, append=0)
        if np.any(counts < 0) or not np.all(counts == counts.astype(int)):
            raise ValueError(f"Invalid observed counts in {column}")
        return counts

    old = disjoint("original_60")
    np.testing.assert_array_equal(old, disjoint("both_below60_in_wide"))
    wide = disjoint("full_200")
    gained = disjoint("newly_accepted")
    np.testing.assert_array_equal(old + gained, wide)
    populated = wide > 0
    frac = gained[populated] / wide[populated]
    ticks = [f"{lo:g}–{hi:g}" for lo, hi in zip(edges[:-1], edges[1:])] + [f"≥{edges[-1]:g}"]
    x = np.arange(len(edges))

    hep.style.use("CMS")
    fig, (upper, lower) = plt.subplots(2, 1, figsize=(9.2, 7.2), sharex=True,
                                        gridspec_kw={"height_ratios": (3, 1), "hspace": .07})
    fig.subplots_adjust(left=.13, right=.98, top=.87, bottom=.14)
    upper.bar(x, old, width=.75, color="#6489aa", label=r"Both muons $p_{\mathrm{T}} < 60$ GeV")
    upper.bar(x, gained, width=.75, bottom=old, color="#dc7d30", label=r"Added with $p_{\mathrm{T}} < 200$ GeV")
    upper.set_yscale("log")
    upper.set_ylim(max(.5, min(1., wide[populated].min()/2)), wide.max()*3.)
    upper.set_ylabel("Observed dimuons / bin", fontsize=15)
    upper.legend(loc="upper right", title="2016 SingleMuon", fontsize=11, title_fontsize=11)
    lower.plot(x[populated], frac, "o", ms=6, color="#943f08")
    lower.set_ylim(-.08, 1.10)
    lower.set_yticks([0, .5, 1], labels=["0", "50", "100"])
    lower.set_ylabel("Added [%]", fontsize=13)
    lower.set_xticks(x, labels=ticks)
    lower.set_xlabel(r"Reconstructed dimuon $p_{\mathrm{T}}$ bin [GeV]", fontsize=15)
    for ax in (upper, lower):
        ax.tick_params(axis="both", labelsize=12)
    fig.text(.13, .915, "CMS", fontsize=21, fontweight="bold")
    fig.text(.249, .915, "Work in progress", fontsize=14, style="italic")
    fig.text(.98, .915, r"16.8 fb$^{-1}$ (13 TeV)", fontsize=14, ha="right")
    fig.text(.13, .878, r"$8.8 \leq m_{\mu\mu} < 10.8$ GeV,   $|Y| < 2.4$", fontsize=12)

    args.outdir.mkdir(parents=True, exist_ok=True)
    stem = "lepton_cap_observed_yields"
    plot_tools.save_pdf_and_png(str(args.outdir), stem, fig)
    plt.close(fig)
    output_tools.write_logfile(str(args.outdir), stem, args=argparse.Namespace(
        counts=str(args.counts), outdir=str(args.outdir)), wd=str(Path(__file__).resolve().parents[3]),
        meta_info={"source": Path(__file__).read_text(), "input_sha256": hashlib.sha256(args.counts.read_bytes()).hexdigest(),
                   "pT_bins_GeV": ticks, "observed_60": old.tolist(), "observed_200": wide.tolist()})


if __name__ == "__main__":
    main()
