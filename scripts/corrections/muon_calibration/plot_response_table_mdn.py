#!/usr/bin/env python3
"""Response tables (v2) against the response histogram of the analysis Z MC, in a few cells.

One file per (class, eta bin, charge, generated-pT bin): the normalised histogram, the bin
probabilities of each table (read as the WRemnants helper does: linear in pT, nearest eta bin,
averaged over the pT bin), and the ratio to the histogram underneath.

Run (needs h5py, uproot, wums; e.g. the mfs venv):
  python plot_response_table_mdn.py --tables mdn.npz cf.npz --labels MDN CF --outpath <dir>
"""

import argparse
import datetime
import importlib.util
import os

import matplotlib.pyplot as plt
import mplhep as hep
import numpy as np

from wums import logging, output_tools, plot_tools

hep.style.use(hep.style.ROOT)
logger = logging.child_logger(__name__)

CHECK = "/work/submit/david_w/ZMass/calibration_studies/resolution/cf_response_table_check.py"


def parse_args():
    p = argparse.ArgumentParser(
        description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter
    )
    p.add_argument("--tables", nargs="+", required=True)
    p.add_argument("--labels", nargs="+", required=True)
    p.add_argument(
        "--check",
        default=CHECK,
        help="cf_response_table_check.py (table reader and analysis histogram)",
    )
    p.add_argument("--proc", default="Zmumu_2016PostVFP")
    p.add_argument(
        "--cells",
        nargs="+",
        default=[
            "pix:0.05:+1:40",
            "pix:1.25:-1:40",
            "pix:2.15:+1:40",
            "nopix:0.55:-1:40",
            "nopix:1.75:+1:40",
        ],
        help="class:eta:charge:genpt",
    )
    p.add_argument(
        "--window",
        type=float,
        default=5.0,
        help="x range in units of the 68 %% half-width",
    )
    p.add_argument(
        "--outpath",
        default=os.path.expanduser(
            f"~/public_html/CMS/ZMass/{datetime.date.today().strftime('%y%m%d')}_responseMDN"
        ),
    )
    p.add_argument("-v", "--verbose", type=int, default=3)
    return p.parse_args()


def main():
    args = parse_args()
    logging.setup_logger(__file__, args.verbose, False)
    spec = importlib.util.spec_from_file_location("cf_response_table_check", args.check)
    chk = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(chk)
    tabs = [chk.Table(t) for t in args.tables]
    val, var, edges = chk.cva.load_analysis(chk.cva.ANALYSIS, args.proc)
    eta_a, pt_a, q_e = edges["eta"], edges["genPt"], edges["qopr"]
    cen = 0.5 * (q_e[1:] + q_e[:-1])
    os.makedirs(args.outpath, exist_ok=True)
    for cell in args.cells:
        cls, eta, ch, pt = cell.split(":")
        ipix = 1 if cls == "pix" else 0
        ie = int(np.searchsorted(eta_a, float(eta)) - 1)
        iq = 1 if int(ch) > 0 else 0
        ipt = int(np.searchsorted(pt_a, float(pt), side="right") - 1)
        nh, vh = val[ie, ipt, iq, :, ipix], var[ie, ipt, iq, :, ipix]
        N = nh.sum()
        cs = np.cumsum(nh) / N
        sig = 0.5 * (np.interp(0.84, cs, q_e[1:]) - np.interp(0.16, cs, q_e[1:]))
        med = np.interp(0.5, cs, q_e[1:])
        inw = np.flatnonzero(np.abs(cen - med) < args.window * sig)
        b0, b1 = inw[0], inw[-1] + 1
        qe, nw, vw = q_e[b0 : b1 + 1], nh[b0:b1], vh[b0:b1]
        fig, (ax, rx) = plt.subplots(
            2,
            1,
            figsize=(8, 8),
            sharex=True,
            gridspec_kw=dict(height_ratios=[3, 1], hspace=0.05),
        )
        c = 0.5 * (qe[1:] + qe[:-1])
        ax.errorbar(
            c,
            nw / N,
            yerr=np.sqrt(vw) / N,
            fmt="ko",
            ms=3,
            label="Z MC (analysis histogram)",
        )
        rx.axhline(1.0, color="k", lw=1)
        pts = pt_a[ipt] + (np.arange(5) + 0.5) / 5 * (pt_a[ipt + 1] - pt_a[ipt])
        for T, lab in zip(tabs, args.labels):
            icls = T.cls.index(cls)
            je = int(
                np.clip(
                    np.searchsorted(T.eta, float(eta), side="right") - 1,
                    0,
                    len(T.eta) - 2,
                )
            )
            col = np.mean([T.columns(icls, p, je, iq) for p in pts], axis=0)
            P = np.diff(np.interp(qe, T.q, col[:, 0]))
            P = P / P.sum() * (nw.sum() / N)
            ax.stairs(P, qe, label=lab, lw=1.5)
            ok = nw > 0
            rx.errorbar(
                c[ok],
                (nw / N)[ok] / P[ok],
                yerr=(np.sqrt(vw) / N)[ok] / P[ok],
                fmt="o",
                ms=2,
                label=lab,
            )
        ax.set_yscale("log")
        ax.set_ylabel("fraction per bin")
        ax.legend(
            fontsize=14,
            title=f"{cls}, $\\eta$ bin {eta_a[ie]:.1f}..{eta_a[ie + 1]:.1f}, q={int(ch):+d}, gen $p_T$ {pt_a[ipt]:g}-{pt_a[ipt + 1]:g} GeV",
            title_fontsize=13,
        )
        rx.set_ylim(0.8, 1.2)
        rx.set_ylabel("MC / table")
        rx.set_xlabel("$q = (q/p)_{reco}/(q/p)_{gen}$")
        name = f"response_{cls}_eta{eta_a[ie]:+.1f}_q{int(ch):+d}_pt{pt_a[ipt]:g}"
        plot_tools.save_pdf_and_png(args.outpath, name)
        output_tools.write_logfile(
            args.outpath, name, args=args, wd=os.path.dirname(os.path.abspath(__file__))
        )
        plt.close(fig)
        logger.info(f"wrote {args.outpath}/{name}")


if __name__ == "__main__":
    main()
