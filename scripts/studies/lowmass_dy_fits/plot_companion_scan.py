#!/usr/bin/env python3
"""Plot the weighted signal-region companion veto scan from the summary CSV."""
import argparse
import csv
import hashlib
import math
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.ticker import FuncFormatter
import mplhep as hep
from wums import output_tools, plot_tools

SIGNAL = "W+Z"
BACKGROUND = "DY<10 + quarkonia"
NAME = "companion_scan_sr"


def read_scan(path):
    points = {}
    chosen = set()
    with path.open(newline="") as src:
        for row in csv.DictReader(src):
            name = row["process"]
            if row["region"] != "D" or name not in (SIGNAL, BACKGROUND):
                continue
            key = (float(row["dr"]), float(row["mass"]))
            proc = points.setdefault(key, {})
            if name in proc:
                raise ValueError(f"Duplicate {name} for {key} in {path}")
            proc[name] = tuple(100 * float(row[c])
                               for c in ("rejected_fraction", "fraction_error"))
            if int(row["chosen"]):
                chosen.add(key)
    if len(chosen) != 1:
        raise ValueError(f"Expected a single recommended cut, found {chosen}")
    if any(set(proc) != {SIGNAL, BACKGROUND} for proc in points.values()):
        raise ValueError("Unpaired scan entries in the signal region")
    return points, chosen.pop()


def plot(points, chosen, args):
    hep.style.use(hep.style.ROOT)
    fig, ax = plt.subplots(figsize=(8.3, 6.0))
    x = [proc[SIGNAL][0] for proc in points.values()]
    y = [proc[BACKGROUND][0] for proc in points.values()]
    ax.scatter(x, y, s=21, c="0.73", alpha=.75, linewidth=0, label="All scanned cuts")
    for dr, color in ((.15, "#009E73"), (.3, "#0072B2"), (.6, "#CC79A7")):
        curve = [points[key] for key in sorted(points) if key[0] == dr]
        if curve:
            ax.plot([proc[SIGNAL][0] for proc in curve],
                    [proc[BACKGROUND][0] for proc in curve], color=color, lw=1.3,
                    marker="o", ms=3, alpha=.9, label=rf"$\Delta R < {dr:g}$")

    def highlight(key, label, color, marker, markersize, fill):
        signal, background = points[key][SIGNAL], points[key][BACKGROUND]
        ax.errorbar(signal[0], background[0], xerr=signal[1], yerr=background[1],
                    color=color, marker=marker, linestyle="none", ms=markersize,
                    mec=color, mfc=fill, mew=1.5, elinewidth=1.1,
                    capsize=2.5, zorder=5, label=label)

    mass_only = (math.inf, 12.)
    highlight(mass_only, r"Mass only, $m_{\mu\mu}<12$ GeV", "#D55E00", "s", 10, "none")
    dr, mass = chosen
    cone = "no cone" if math.isinf(dr) else rf"$\Delta R<{dr:g}$"
    mcut = "no mass cut" if math.isinf(mass) else rf"$m_{{\mu\mu}}<{mass:g}$ GeV"
    highlight(chosen, f"Selected, {cone}, {mcut}", "black", "*", 12, "black")

    ax.set_xlabel(r"$W+Z$ signal rejected [%]", fontsize=16)
    ax.set_ylabel(r"DY ($m<10$ GeV) + quarkonia rejected [%]", fontsize=16)
    if max(x) > 0.8:
        # The loose reference cuts can dominate a linear scale. Keep a linear
        # interval around 0 to show zero-count points and tiny efficiencies.
        ax.set_xscale("symlog", linthresh=.1)
        ticks = [t for t in (0, .05, .1, .2, .5, 1, 2, 5, 10, 20, 50) if t <= 1.08*max(x)]
        ax.set_xticks(ticks)
        ax.xaxis.set_major_formatter(FuncFormatter(lambda x, pos: f"{x:g}"))
        ax.tick_params(axis="x", which="minor", bottom=False, top=False)
    ax.set_xlim(left=min(0., min(x) * 1.04))
    ax.set_ylim(bottom=min(0., min(y) * 1.04), top=min(107., max(10., 1.12*max(y))))
    ax.tick_params(labelsize=13)
    ax.grid(axis="y", alpha=.2)
    ax.legend(fontsize=11, ncols=2, frameon=False, loc="upper left",
              bbox_to_anchor=(-.015, -.16), columnspacing=1.8)
    hep.cms.label("", data=False, loc=0, ax=ax,
                  rlabel=r"2016 postVFP (13 TeV)", fontsize=14)
    ax.text(.99, .035, r"$m_{\mathrm{T}}\geq 40$ GeV, relIso $<0.15$",
            fontsize=12, ha="right", va="bottom", transform=ax.transAxes)
    Path(args.outdir).mkdir(parents=True, exist_ok=True)
    plot_tools.save_pdf_and_png(args.outdir, NAME, fig=fig)
    plt.close(fig)
    output_tools.write_logfile(args.outdir, NAME, args=args,
                               wd=str(Path(__file__).resolve().parents[3]),
                               meta_info={"scan_csv_sha256": hashlib.sha256(
                                   Path(args.input).read_bytes()).hexdigest()})


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--input", required=True, help="Scan summary CSV")
    parser.add_argument("--outdir", required=True)
    args = parser.parse_args()
    plot(*read_scan(Path(args.input)), args)
