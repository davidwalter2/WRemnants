"""Render the unweighted QCD study through scripts/plotting/fakes/closure.py."""

import csv
import hashlib
import json
from pathlib import Path
import subprocess

import matplotlib.pyplot as plt
import matplotlib.ticker as ticker
import mplhep as hep
import numpy as np
from wums import output_tools, plot_tools
from wremnants.utilities.styles import styles

from .measure import measure, PT

hep.style.use(hep.style.ROOT)
DXY = "dxy_500_1000_1500"
MT = r"$m_{\mathrm{T}}$"
DX = r"$|d_{xy}^{\mathrm{BS}}|$"
PT_LABEL = styles.axis_labels["pt"]["label"] + " (GeV)"
ETA = styles.axis_labels["absEta"]
S, E = "simple", "extended1D"
HERE = Path(__file__).resolve().parent
REPO = HERE.parents[2]
COLORS = plt.get_cmap("tab10")


def plot_writer(args, out, meta):
    provenance = {k: v for k, v in meta.items() if k != "files"}
    provenance.update(
        nfiles=len(meta["files"]),
        manifest_sha256=hashlib.sha256(
            Path(args.infile).with_suffix(".json").read_bytes()
        ).hexdigest(),
    )
    provenance["sources"] = {
        p.name: hashlib.sha256(p.read_bytes()).hexdigest()
        for p in [
            *sorted(HERE.glob("*.py")),
            *sorted(HERE.glob("*.sh")),
            REPO / "scripts/plotting/fakes/closure.py",
            REPO / "scripts/plotting/roc_curve.py",
        ]
    }
    provenance["data_revision"] = subprocess.check_output(
        ["git", "rev-parse", "HEAD"], cwd=REPO / "wremnants-data", text=True
    ).strip()
    (out / "provenance.json").write_text(json.dumps(provenance, indent=2))
    diff = subprocess.check_output(
        [
            "git",
            "diff",
            "--",
            "scripts/plotting/fakes/closure.py",
            "scripts/plotting/roc_curve.py",
            "wremnants/production/muon_selections.py",
            "wremnants/production/muon_calibration.py",
            "wremnants/production/recoil_tools.py",
            "wremnants/production/include/utils.hpp",
            "wremnants/postprocessing/histselections.py",
        ],
        cwd=REPO,
        text=True,
    )

    def save(fig, name):
        plot_tools.save_pdf_and_png(str(out), name, fig=fig)
        output_tools.write_logfile(
            str(out),
            name,
            args=args,
            wd=REPO,
            meta_info=dict(git_diff=diff, production=provenance),
        )
        plt.close(fig)

    return save, provenance


def run(args, outdir):
    out = Path(outdir)
    rows, projections, shifts, smoothed, sources, meta = measure(args.infile, out)
    save, provenance = plot_writer(args, out, meta)

    def graph(ylabel, ylim, xlabel, xvals, title):
        fig, ax = plt.subplots(figsize=(10, 7.6))
        ax.set_ylabel(ylabel, fontsize=21)
        ax.set_ylim(*ylim)
        ax.set_xlabel(xlabel, fontsize=21)
        ax.set_xticks(range(len(xvals)), xvals)
        ax.set_xlim(-0.5, len(xvals) - 0.5)
        ax.xaxis.set_minor_locator(ticker.NullLocator())
        ax.tick_params(axis="both", labelsize=17)
        ax.grid(axis="y", alpha=0.15)
        ax.set_axisbelow(True)
        plot_tools.add_decor(
            ax, "CMS", args.cmsDecor, data=False, lumi=None, loc=0, text_size=19
        )
        ax.text(
            0.03,
            0.955,
            styles.process_labels["QCD"] + "  ·  " + title,
            va="top",
            ha="left",
            fontsize=17,
            transform=ax.transAxes,
        )
        return fig, ax

    def series(ax, rs, shift, label, color, symbol, scale=None, open_marker=False):
        k = np.array([r["K"] for r in rs])
        err = np.array([r["err"] for r in rs])
        val = k if scale is None else 100 * (scale / k - 1)
        sd = err if scale is None else 100 * scale * err / k**2
        ax.errorbar(
            np.arange(len(k)) + shift,
            val,
            yerr=sd,
            fmt=symbol,
            color=color,
            mfc="white" if open_marker else color,
            mew=1.8,
            ms=8,
            capsize=3,
            lw=1.8,
            label=label,
        )

    def project(axis, method, nbins, which, stage="final"):
        return [
            r
            for r in projections
            if (r["stage"], r["axis"], r["method"], r["neta"], r["project"])
            == (stage, axis, method, nbins, which)
        ]

    def get(axis, method, bins=2, stage="final"):
        return next(
            r
            for r in rows
            if (r["axis"], r["method"], r["neta"], r["stage"])
            == (axis, method, bins, stage)
        )

    pt_labels = [f"{a}–{b}" for a, b in zip(PT, PT[1:])]
    fig, ax = graph(
        "Truth / prediction",
        (0.69, 1.13),
        PT_LABEL,
        pt_labels,
        MT + " sidebands, 24 " + ETA + " bins",
    )
    ax.axhline(1, color="black", lw=1.2)
    ax.axhline(0.85, color="gray", ls="--", lw=1.4)
    for j, mode in enumerate((S, E)):
        for i, stage in enumerate(("raw", "final")):
            series(
                ax,
                project("mt", mode, 24, "pt", stage),
                -0.24 + j * 0.32 + i * 0.14,
                ["Simple", "Extended 1D"][j] + [" · inclusive", " · cleaned"][i],
                COLORS(j + 1),
                ["o", "s"][j],
                open_marker=(i == 0),
            )
    ax.legend(
        loc="upper left",
        bbox_to_anchor=(0.01, 0.90),
        ncols=2,
        fontsize=15,
        frameon=False,
    )
    save(fig, "mt_before_after")

    with (out / "cells.csv").open() as f:
        bins = [
            x
            for x in csv.DictReader(f)
            if x["stage"] == "final" and x["axis"] == DXY and x["neta"] == "2"
        ]
    fig, ax = graph(
        "Prediction / truth − 1  (%)",
        (-70, 125),
        PT_LABEL,
        pt_labels,
        DX + " sidebands, cleaned sample",
    )
    ax.axhline(0, color="black", lw=1.2)
    for j, m in enumerate((S, E)):
        for i, region in enumerate((r"$|\eta|<1.2$", r"$1.2\leq|\eta|<2.4$")):
            b = [x for x in bins if x["method"] == m and int(x["eta_bin"]) == i]
            d, p, sd = [
                np.array([float(x[key]) for x in b])
                for key in ("D", "prediction", "prediction_sd")
            ]
            k = d / p
            rs = [
                dict(K=a, err=e) for a, e in zip(k, k * np.sqrt(1 / d + (sd / p) ** 2))
            ]
            series(
                ax,
                rs,
                -0.27 + 0.18 * (2 * i + j),
                ["Simple · ", "Extended · "][j] + region,
                [COLORS(0), styles.process_colors["QCD"]][j],
                ["D", "^"][j],
                scale=1,
                open_marker=(i == 1),
            )
    ax.legend(
        loc="upper left",
        bbox_to_anchor=(0.01, 0.91),
        ncols=2,
        fontsize=15,
        frameon=False,
    )
    save(fig, "dxy_central_forward")

    for var, nbins, labels, xlabel, ylim in [
        ("eta", 3, ["0–0.8", "0.8–1.6", "1.6–2.4"], ETA, (-63, 73)),
        ("pt", 2, pt_labels, PT_LABEL, (-55, 85)),
    ]:
        fig, ax = graph(
            "Prediction / truth − 1  (%)", ylim, xlabel, labels, "cleaned sample"
        )
        ax.axhline(0, color="black", lw=1.2)
        for i, (axis, m, scale, label, color) in enumerate(
            [
                ("mt", S, 1, MT + " · simple", COLORS(1)),
                ("mt", E, 0.85, MT + " · extended × 0.85", COLORS(2)),
                (DXY, S, 1, DX + " · simple", COLORS(0)),
                (DXY, E, 1, DX + " · extended", styles.process_colors["QCD"]),
            ]
        ):
            series(
                ax,
                project(axis, m, nbins, var),
                -0.27 + 0.18 * i,
                label,
                color,
                ["o", "s", "D", "^"][i],
                scale=scale,
            )
        ax.legend(
            loc="upper left",
            bbox_to_anchor=(0.005, 0.90),
            fontsize=15,
            ncols=2,
            frameon=False,
        )
        save(fig, "sidebands_" + var)

    fig, ax = graph(
        "Prediction / truth − 1  (%)",
        (-13, 16),
        PT_LABEL,
        pt_labels,
        "extended 1D × 0.85, " + MT + " sidebands",
    )
    ax.axhline(0, color="black", lw=1.2)
    for i, stage in enumerate(["current", "final"]):
        series(
            ax,
            project("mt", E, 24, "pt", stage),
            -0.085 + 0.17 * i,
            ["Current selection", "After generator exclusions"][i],
            [COLORS(7), COLORS(2)][i],
            ["o", "s"][i],
            scale=0.85,
            open_marker=(i == 0),
        )
    ax.legend(loc="upper right", bbox_to_anchor=(1, 0.89), fontsize=16, frameon=False)
    save(fig, "corrected_pt")

    variants = [
        "500_650_800",
        "500_750_1000",
        "500_750_1500",
        "500_1000_1500",
        "500_1000_2000",
        "500_1000_3000",
    ]
    labels = [
        " / ".join(f"{int(x)/1000:g}" for x in spec.split("_")[1:]) for spec in variants
    ]
    fig, ax = graph(
        "Truth / prediction",
        (0.84, 1.48),
        "Boundary between bands / outer edge (mm)",
        labels,
        DX + " sidebands, target below 0.5 mm",
    )
    ax.axhline(1, color="black", lw=1.2)
    ax.axvspan(2.5, 3.5, alpha=0.07, color="black")
    ax.tick_params(axis="x", labelsize=14)
    for i, m in enumerate([S, E]):
        series(
            ax,
            [get("dxy_" + v, m) for v in variants],
            -0.08 + 0.16 * i,
            ["Simple", "Extended 1D"][i],
            [COLORS(0), styles.process_colors["QCD"]][i],
            ["D", "^"][i],
        )
    ax.legend(
        loc="upper left",
        bbox_to_anchor=(0.01, 0.90),
        ncols=2,
        fontsize=16,
        frameon=False,
    )
    save(fig, "dxy_boundaries")

    from .web import write_report

    write_report(out, provenance, get, project, smoothed, shifts, sources)
