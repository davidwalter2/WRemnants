"""Illustration of the InSituEfficiencyBound penalty of the in-situ efficiency fit: the term on the fail factor,
the term on the scale factor (pass factor), and their sum vs the scale factor for a few MC efficiencies."""

import argparse
import os
from types import SimpleNamespace

import matplotlib.pyplot as plt
import mplhep as hep
import numpy as np
import tensorflow as tf
from rabbit.regularization.insitu import AUX_NAME, InSituEfficiencyBound
from wums import logging, output_tools, plot_tools

hep.style.use(hep.style.ROOT)
EFFS = {0.80: "#5790fc", 0.90: "#f89c20", 0.95: "#964a8b", 0.99: "#7a21dd"}
OK, BAD = "#d9ead3", "#f4cccc"


def hinge(x, s):
    x = np.maximum(x, 0)
    return x**3 / (x + s) if s > 0 else x**2


def f_fail(e, sf):
    return (1 - e * sf) / (1 - e)


def rabbit_penalty(e, sf, opts):
    """penalty of the rabbit class for one efficiency cell with SF = 1 + n"""
    aux = dict(effmc=np.array([e]), basis=np.ones((1, 1)), coeff_index=np.zeros((1, 1), dtype=int), coeff_scale=np.array([1.0]), labels=["a"])
    reg = InSituEfficiencyBound(None, tf.float64, indata=SimpleNamespace(auxiliary={AUX_NAME: aux}), **opts)
    reg.set_expectations(None, None, parms=np.array(["a"]))
    return np.array([float(reg.compute_nll_penalty(tf.constant([s - 1.0], tf.float64))) for s in sf])


def term(ax, opts, which):
    floor, width = opts[f"{which}Floor"], opts[f"{which}Width"]
    lo, hi = (-0.03, 0.12) if which == "fail" else (0.15, 0.85)
    v = np.linspace(lo, hi, 600)
    y = hinge((floor - v) / width, opts["smooth"])
    ax.axvspan(floor, hi, color=OK, lw=0)
    if which == "fail":
        ax.axvspan(lo, 0, color=BAD, lw=0)
        ax.text(-0.015, 3.6, r"$\varepsilon_{data}>1$", ha="center", fontsize=20)
    ax.text((floor + hi) / 2, 3.6, "allowed\n(no penalty)", ha="center", va="center", fontsize=20)
    ax.plot(v, hinge((floor - v) / width, 0), color="grey", ls="--", lw=2, label=r"$x^2$ (sharp turn-on)")
    ax.plot(v, y, color="black", lw=3, label=r"used: $x^3/(x+1)$")
    ax.axvline(floor, color="black", ls=":", lw=2)
    ax.plot(floor - width, hinge(1.0, opts["smooth"]), "o", color="#e42536", ms=11, zorder=5, label=f"one width past the bound: {hinge(1.0, opts['smooth']):.1f}")
    ax.set_xlim(lo, hi)
    sym = r"$f^{fail}=(1-e\,SF)/(1-e)$" if which == "fail" else r"$SF=f^{pass}$"
    ax.set_xlabel(sym)
    ax.set_title(("Fail factor" if which == "fail" else "Scale factor") + f": bound {floor:g}, width {width:g}", fontsize=24)
    ax.legend(loc="upper right", fontsize=17, frameon=True, framealpha=0.9)


def well(ax, opts):
    sf = np.linspace(0.3, 1.32, 4000)
    for e, c in EFFS.items():
        p = lambda s: hinge((opts["failFloor"] - f_fail(e, s)) / opts["failWidth"], opts["smooth"]) + hinge((opts["passFloor"] - s) / opts["passWidth"], opts["smooth"])
        test = np.linspace(0.3, 1.32, 41)
        assert np.allclose(p(test), rabbit_penalty(e, test, opts), rtol=1e-9, atol=1e-12)
        top = (1 - opts["failFloor"] * (1 - e)) / e
        ax.plot(sf, p(sf), color=c, lw=3, label=f"$e={e:.2f}$: $SF<{top:.3f}$")
        ax.axvline(1 / e, color=c, ls=":", lw=1.5)
        logger.info(f"e={e}: SF bound {top:.4f}, eff(data) bound {e * top:.4f}, penalty at eff(data)=1: {p(1 / e):.2f}")
    ax.axvspan(0.3, opts["passFloor"], color=BAD, alpha=0.5, lw=0)
    ax.axvline(1, color="grey", lw=1)
    ax.text(0.4, 3.6, r"$SF<0.5$" + "\nall $e$", ha="center", va="center", fontsize=20)
    ax.set_xlim(0.3, 1.32)
    ax.set_xlabel("Scale factor SF")
    ax.set_title("Both terms, for different MC efficiencies", fontsize=24)
    ax.legend(loc="upper center", bbox_to_anchor=(0.45, 1.0), fontsize=17, frameon=True, framealpha=0.9, title=r"dotted: $\varepsilon_{data}=e\,SF=1$", title_fontsize=17)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--failFloor", type=float, default=0.05)
    parser.add_argument("--failWidth", type=float, default=0.02)
    parser.add_argument("--passFloor", type=float, default=0.5)
    parser.add_argument("--passWidth", type=float, default=0.1)
    parser.add_argument("--smooth", type=float, default=1.0)
    parser.add_argument("-o", "--outpath", required=True)
    args = parser.parse_args()
    logger = logging.setup_logger(__file__, 3)
    outdir = output_tools.make_plot_dir(args.outpath)
    opts = {k: getattr(args, k) for k in ("failFloor", "failWidth", "passFloor", "passWidth", "smooth")}
    panels = {"fail": lambda a: term(a, opts, "fail"), "pass": lambda a: term(a, opts, "pass"), "both": lambda a: well(a, opts)}
    for name, keys in (("insitu_bound", list(panels)), ("insitu_bound_terms", ["fail", "pass"]), ("insitu_bound_vs_SF", ["both"])):
        fig, axs = plt.subplots(1, len(keys), figsize=(10 * len(keys), 8.5), squeeze=False, gridspec_kw=dict(wspace=0.14))
        for ax, k in zip(axs[0], keys):
            panels[k](ax)
            ax.set_ylim(0, 5.5)
        axs[0, 0].set_ylabel(r"Penalty added to $-\ln L$ (per point)")
        plot_tools.save_pdf_and_png(outdir, name)
        output_tools.write_logfile(outdir, name, args=args, wd=os.path.dirname(__file__))
        plt.close(fig)
