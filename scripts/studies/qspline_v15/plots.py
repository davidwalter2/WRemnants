"""Diagnostic plots for v15 response fits, using WRemnants plot conventions."""

import argparse, json, hashlib
from pathlib import Path
import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt
import mplhep as hep
import numpy as np
from wums import logging, output_tools, plot_tools

hep.style.use(hep.style.ROOT)
logger = logging.child_logger(__name__)
parser = argparse.ArgumentParser(description=__doc__)
parser.add_argument(
    "--input",
    type=Path,
    default=Path("/ceph/submit/data/user/d/david_w/ZMass/qspline_261218/ideal/extension"),
)
parser.add_argument(
    "--outpath", type=Path, default=Path.home() / "public_html/CMS/ZMass/261218_response_followup"
)
parser.add_argument("--only", choices=["guns", "muons", "fits", "all"], default="all")
args = parser.parse_args()
logging.setup_logger(__file__, 3, False)
d = args.input
args.outpath.mkdir(exist_ok=True, parents=True)
blue, red, teal = "#165889", "#be4934", "#008473"
species = [("K", red, r"$K^\pm$"), ("Pi", blue, r"$\pi^\pm$")]


def canvas():
    fig, axs = plt.subplots(1, 2, figsize=(14, 6))
    fig.subplots_adjust(wspace=0.3, top=0.85)
    fig.text(0.126, 0.95, "CMS", fontsize=23, fontweight="bold")
    fig.text(0.207, 0.95, "Simulation Preliminary", fontsize=17, fontstyle="italic")
    fig.text(0.9, 0.95, "2016 postVFP  (13 TeV)", ha="right", fontsize=16)
    for a in axs:
        a.tick_params(labelsize=14)
        a.grid(axis="y", alpha=0.18)
        a.xaxis.label.set_size(16)
        a.yaxis.label.set_size(16)
    return fig, axs


def save(fig, name, files):
    plot_tools.save_pdf_and_png(str(args.outpath), name, fig)
    output_tools.write_logfile(
        str(args.outpath),
        name,
        args=argparse.Namespace(**{k: str(v) for k, v in vars(args).items()}),
        wd=str(Path(__file__).parent),
        meta_info={
            "SHA256": {
                str(f): hashlib.sha256(Path(f).read_bytes()).hexdigest() for f in [__file__, *files]
            }
        },
    )
    plt.close(fig)


def legend(a, **kwargs):
    a.legend(fontsize=13, frameon=False, **kwargs)


if args.only in ["guns", "all"]:
    g = np.load(d / "guns.npz")
    for j in [0, 2, 4]:
        lo, hi = g["groups"][j]
        fig, axs = canvas()
        for a in axs:
            for k, color, label in species:
                stride = 1 if a is axs[0] else 10
                a.stairs(
                    g[k + str(j)][0].reshape(-1, stride).mean(axis=1),
                    g["bins"][::stride],
                    color=color,
                    lw=2,
                    label=label,
                )
            a.set_xlabel(r"$(q/p)_{\rm reco}/(q/p)_{\rm gen}$")
            a.set_ylabel("Probability density")
            a.set_title(f"{lo}–{hi} GeV generated " + r"$p_T$", fontsize=16)
            legend(a, loc="upper right")
        axs[0].set_xlim((0.93, 1.07) if j < 4 else (0.8, 1.2))
        axs[1].set_xlim(0.55, 1.85)
        axs[1].set_yscale("log")
        axs[1].set_ylim(0.001, 100)
        save(fig, f"gun_response_{lo}_{hi}", [d / "guns.npz"])
    fig, axs = canvas()
    for k, c, lab in species:
        y = np.array([g[f"summary{k}{j}"] for j in range(5)])
        for i, ls, tag in [(2, "-", "all"), (3, "--", "quality")]:
            axs[0].plot(
                range(5), 100 * y[:, i], marker="o", ls=ls, color=c, label=lab + " " + tag, lw=2
            )
        axs[1].plot(range(5), 100 * y[:, 1], marker="o", color=c, label=lab, lw=2)
    for a, l in zip(axs, [r"$|q-1|>0.10$  [%]", "Matched tracks retained [%]"]):
        a.set_xticks(range(5), [f"{a}–{b}" for a, b in g["groups"]], rotation=20)
        a.set_xlabel(r"Generated $p_T$ [GeV]")
        a.set_ylabel(l)
        legend(a)
    axs[0].set_ylim(bottom=0)
    axs[1].set_ylim(top=101)
    save(fig, "gun_selection", [d / "guns.npz"])
if args.only in ["muons", "all"]:
    inputs = [d / f"origin{i}.json" for i in [0, 1]]
    rows = sum((json.loads(f.read_text()) for f in inputs), [])

    def points(ax, rs, opts):
        for i, (key, label, col) in enumerate(opts):
            ys = [v[key] or [np.nan, np.nan] for v in rs]
            ax.errorbar(
                np.arange(len(rs)) + (i - (len(opts) - 1) / 2) * 0.095,
                [v[0] for v in ys],
                yerr=[v[1] for v in ys],
                fmt="o",
                ms=6,
                color=col,
                label=label,
                capsize=3,
                lw=1.6,
            )
        ax.axhline(0, color="black", lw=1)
        ax.set_xticks(range(len(rs)), [f"{v['lo']}–{v['hi']}" for v in rs], rotation=32)
        ax.set_ylabel(r"Median $J/\psi - \Upsilon$ [ppm]")
        ax.set_xlabel(r"Generated muon $p_T$ [GeV]")
        ax.margins(y=0.35)
        legend(ax, loc="upper right", ncol=2 if len(opts) == 2 else 1)

    fig, axs = canvas()
    points(
        axs[0],
        rows[:5],
        [("base", "Original skims", blue), ("threshold", r"Both reco $p_T>3$ GeV", red)],
    )
    points(
        axs[1],
        rows[4:],
        [("base", "Original skims", blue), ("partner", r"Partner $p_T>3.25$ GeV", red)],
    )
    save(fig, "quarkonium_threshold", inputs)
    fig, axs = canvas()
    points(
        axs[0],
        rows[4:],
        [
            ("base", "Baseline", blue),
            ("pu", "Match pileup", red),
            ("hits", "Match hit count", teal),
        ],
    )
    points(
        axs[1],
        rows[4:],
        [
            ("base", "CVH", blue),
            ("raw", "Input track", red),
            ("clean", "Tight match and quality", teal),
        ],
    )
    save(fig, "quarkonium_controls", inputs)
    fig, axs = canvas()
    points(
        axs[0],
        rows[4:],
        [("central", r"$|\eta|<1.2$", blue), ("forward", r"$1.2\leq |\eta|<2.4$", red)],
    )
    points(axs[1], rows[4:], [("minus", r"$\mu^-$", blue), ("plus", r"$\mu^+$", red)])
    save(fig, "quarkonium_eta_charge", inputs)
if args.only in ["fits", "all"]:
    files = [
        d / (k + ".test.npy") for k in ["K150", "Kquality", "Pi150", "Piquality", "muon200"]
    ]

    def rate(a, lo, hi):
        n = a.sum(axis=1)
        f = a[:, lo:hi].sum(axis=1) / np.maximum(n, 1)
        return 100 * f, 100 * np.sqrt(f * (1 - f) / np.maximum(n, 1))

    edges = np.load(d / "muon200.npz")["test_edges"]
    fig, axs = canvas()
    for i, (_, c, lab) in enumerate(species):
        for j in [0, 1]:
            h = np.load(files[i * 2 + j])[:15].sum(axis=1)
            groups = [(0, 3), (3, 5), (5, 7), (7, 10), (10, 12), (12, 15)]
            y, err = rate(np.array([h[a:b].sum(axis=0) for a, b in groups]), 1, 5)
            axs[i].errorbar(
                np.arange(6) + (j - 0.5) * 0.12,
                y,
                yerr=err,
                fmt="o",
                color=c if j == 0 else teal,
                capsize=3,
                label=["Inclusive fit", "Quality refit"][j],
            )
        axs[i].set_title(lab, fontsize=18)
        axs[i].axhline(95.45, color="black", ls="--", lw=1.4, label="Target 95.45%")
        axs[i].set_xticks(range(6), [f"{edges[a]}–{edges[b]}" for a, b in groups], rotation=25)
        axs[i].set_ylabel("Central interval coverage [%]")
        axs[i].set_xlabel(r"Generated $p_T$ [GeV]")
        axs[i].margins(y=0.5)
        legend(axs[i], loc="lower right")
    save(fig, "gun_tail_coverage", files)
    fig, axs = canvas()
    h = np.load(files[-1])[:, 1]
    x = (edges[:-1] + edges[1:]) / 2
    for ax, (l, r, goal) in zip(axs, [(0, 3, 50.0), (1, 5, 95.45)]):
        y, err = rate(h, l, r)
        ax.errorbar(x, y, xerr=np.diff(edges) / 2, yerr=err, fmt="o", color=blue, ms=5, lw=1.5)
        ax.axhline(goal, ls="--", color="k")
        ax.set_xlabel(r"Generated muon $p_T$ [GeV]")
        ax.set_ylabel("Below median [%]" if l == 0 else "Central interval coverage [%]")
        ax.set_title("Combined fit, pixel hits required", fontsize=16)
    save(fig, "muon_highpt", files[-1:])
