#!/usr/bin/env python3
"""Compare Same-Sign (SS) low-mass dimuon Data vs MC, measure the MC OS/SS ratio
for QCD (and prompt processes), and construct a data-driven SS fake estimate:
    Fake_SS = max(0, Data_SS - PromptMC_SS) * os_ss_scale
injected into the QCD slot of an OS validation HDF5 for makeDataMCStackPlot.py.
"""

import argparse

import h5py
import numpy as np

from wremnants.postprocessing.datagroups.datagroups import Datagroups
from wums import ioutils

PROMPT_GROUPS = [
    "ZmumuLowMass",
    "Zmumu",
    "Wmunu",
    "Top",
    "Wtaunu",
    "Ztautau",
    "Diboson",
    "PhotonInducedGG",
    "PhotonInducedQG",
    "Upsilon1S",
    "Upsilon2S",
    "Upsilon3S",
    "JPsi",
    "Psi2S",
]


def load_hists(infile, histname):
    dg = Datagroups(infile, splitGroups=True)
    dg.setNominalName(histname)
    avail = [p for p in dg.groups.keys() if p != "Fake"]
    dg.loadHistsForDatagroups(
        histname, syst="", procsToRead=avail, applySelection=False
    )
    return {
        p: dg.groups[p].hists[histname] for p in avail if histname in dg.groups[p].hists
    }


def summarize_ss_vs_os(os_hists, ss_hists, m_lo=8.0, m_hi=12.0, title="8-12 GeV"):
    print(f"\n==================== {title} ====================")
    sl_m = slice(complex(0, m_lo), complex(0, m_hi))
    for mt_idx, mt_lbl in [
        (0, "mT 0-20"),
        (1, "mT 20-40"),
        (2, "mT > 40"),
        (slice(None), "All mT"),
    ]:
        print(f"\n--- {mt_lbl} ---")
        for iso_idx, iso_lbl in [(0, "passIso"), (1, "failIso")]:
            ss_data = float(ss_hists["Data"][sl_m, mt_idx, iso_idx].sum().value)
            ss_qcd = (
                float(ss_hists["QCD"][sl_m, mt_idx, iso_idx].sum().value)
                if "QCD" in ss_hists
                else 0.0
            )
            ss_w = (
                float(ss_hists["Wmunu"][sl_m, mt_idx, iso_idx].sum().value)
                if "Wmunu" in ss_hists
                else 0.0
            )
            ss_top = (
                float(ss_hists["Top"][sl_m, mt_idx, iso_idx].sum().value)
                if "Top" in ss_hists
                else 0.0
            )
            ss_dy = sum(
                float(ss_hists[p][sl_m, mt_idx, iso_idx].sum().value)
                for p in ["ZmumuLowMass", "Zmumu"]
                if p in ss_hists
            )
            ss_prompt = sum(
                float(ss_hists[p][sl_m, mt_idx, iso_idx].sum().value)
                for p in PROMPT_GROUPS
                if p in ss_hists
            )
            ss_mc_tot = ss_prompt + ss_qcd
            ss_fake_dd = ss_data - ss_prompt

            os_qcd = (
                float(os_hists["QCD"][sl_m, mt_idx, iso_idx].sum().value)
                if "QCD" in os_hists
                else 0.0
            )
            os_w = (
                float(os_hists["Wmunu"][sl_m, mt_idx, iso_idx].sum().value)
                if "Wmunu" in os_hists
                else 0.0
            )
            os_top = (
                float(os_hists["Top"][sl_m, mt_idx, iso_idx].sum().value)
                if "Top" in os_hists
                else 0.0
            )
            r_qcd = os_qcd / ss_qcd if ss_qcd > 0 else np.nan
            r_w = os_w / ss_w if ss_w > 0 else np.nan
            r_top = os_top / ss_top if ss_top > 0 else np.nan

            print(
                f"  {iso_lbl:7s} | SS Data={ss_data:7.0f} | SS MC: QCD={ss_qcd:7.1f} W={ss_w:6.1f} "
                f"Top={ss_top:5.1f} DY={ss_dy:5.1f} (Tot={ss_mc_tot:7.1f}, Da/MC={ss_data/ss_mc_tot if ss_mc_tot>0 else 0:.3f}) "
                f"| Fake_SS={ss_fake_dd:7.1f} | OS/SS: QCD={r_qcd:.3f} W={r_w:.3f} Top={r_top:.3f}"
            )


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument(
        "--osFile", required=True, help="OS all-process HDF5 (with Upsilon iso SF)"
    )
    parser.add_argument("--ssFile", required=True, help="Merged SS all-process HDF5")
    parser.add_argument(
        "--osSsScale",
        type=float,
        default=1.0,
        help="Optional OS/SS transfer scale applied to (Data_SS - PromptMC_SS); use <=0 to take MC QCD OS/SS per (mt, relIso) bin",
    )
    parser.add_argument(
        "-o",
        "--output",
        required=True,
        help="Output OS HDF5 with SS data-driven Fake in QCD slot",
    )
    args = parser.parse_args()

    os_mll = load_hists(args.osFile, "lowMassDimuonMll")
    ss_mll = load_hists(args.ssFile, "lowMassDimuonMll")

    summarize_ss_vs_os(os_mll, ss_mll, 0.0, 12.0, "Full 0-12 GeV")
    summarize_ss_vs_os(os_mll, ss_mll, 8.0, 12.0, "Upsilon window 8-12 GeV")

    # Also check OS sidebands [8.0, 8.9] + [10.8, 12.0] closure with Fake_SS!
    h_ss_data = ss_mll["Data"].copy()
    h_ss_prompt = None
    for p in PROMPT_GROUPS:
        if p in ss_mll:
            h_ss_prompt = (
                ss_mll[p].copy() if h_ss_prompt is None else (h_ss_prompt + ss_mll[p])
            )

    h_fake_ss = h_ss_data.copy()
    v_f = h_fake_ss.view(flow=False)
    v_p = h_ss_prompt.view(flow=False)
    v_f.value[:] = np.maximum(v_f.value - v_p.value, 0.0)
    v_f.variance[:] = v_f.variance + v_p.variance

    if args.osSsScale > 0:
        scale_arr = np.full(
            (h_fake_ss.axes[1].size, h_fake_ss.axes[2].size), args.osSsScale
        )
        print(f"\nApplying uniform OS/SS scale = {args.osSsScale:.3f} to Fake_SS")
    else:
        # Compute QCD MC OS/SS strictly from the non-peaking sidebands [8.0, 8.9] + [10.8, 12.0]
        # (excluding [9.0, 10.8] where QCDmuEnrichPt15 contains Upsilon->mumu decays).
        def _sb_sum(h, sl_mt=slice(None), sl_iso=slice(None)):
            return float(
                h[complex(0, 8.0) : complex(0, 8.9), sl_mt, sl_iso].sum().value
                + h[complex(0, 10.8) : complex(0, 12.0), sl_mt, sl_iso].sum().value
            )

        os_sb_tot = _sb_sum(os_mll["QCD"])
        ss_sb_tot = _sb_sum(ss_mll["QCD"])
        r_sb_global = os_sb_tot / ss_sb_tot if ss_sb_tot > 0 else 1.0
        scale_arr = np.full(
            (h_fake_ss.axes[1].size, h_fake_ss.axes[2].size), r_sb_global
        )
        print(
            f"\nApplying global sideband QCD-MC OS/SS transfer factor = {r_sb_global:.4f} "
            f"(OS_sb={os_sb_tot:.1f} / SS_sb={ss_sb_tot:.1f})"
        )

    for imt in range(h_fake_ss.axes[1].size):
        for iiso in range(h_fake_ss.axes[2].size):
            s = scale_arr[imt, iiso]
            v_f.value[:, imt, iiso] *= s
            v_f.variance[:, imt, iiso] *= s**2

    # Print sideband closure with Fake_SS added to OS Prompt!
    print("\n=== OS Sideband [8.0,8.9]+[10.8,12.0] Closure WITH Fake_SS ===")
    for mt_idx, mt_lbl in [
        (0, "mT 0-20"),
        (1, "mT 20-40"),
        (2, "mT > 40"),
        (slice(None), "All mT"),
    ]:
        for iso_idx, iso_lbl in [(0, "passIso"), (1, "failIso")]:

            def _sb(h):
                return float(
                    h[complex(0, 8.0) : complex(0, 8.9), mt_idx, iso_idx].sum().value
                ) + float(
                    h[complex(0, 10.8) : complex(0, 12.0), mt_idx, iso_idx].sum().value
                )

            d_val = _sb(os_mll["Data"])
            pr_val = sum(_sb(os_mll[p]) for p in PROMPT_GROUPS if p in os_mll)
            fk_val = _sb(h_fake_ss)
            print(
                f"  {mt_lbl:8s} {iso_lbl:7s}: Data={d_val:7.0f} | Prompt={pr_val:7.1f} + Fake_SS={fk_val:7.1f} = {pr_val+fk_val:7.1f} "
                f"| Data/Prompt={d_val/pr_val:.3f} -> Data/(Prompt+Fake_SS)={d_val/(pr_val+fk_val):.3f}"
            )

    # Inject h_fake_ss into QCDmuEnrichPt15_2016PostVFP slot of args.osFile
    with h5py.File(args.osFile, "r") as fin:
        qcd_key = "QCDmuEnrichPt15_2016PostVFP"
        val_qcd = ioutils.pickle_load_h5py(fin[qcd_key])
        out_qcd = val_qcd["output"]
        out_qcd["lowMassDimuonMll"] = ioutils.H5PickleProxy(h_fake_ss)
        for hk, hv in list(out_qcd.items()):
            if isinstance(hv, ioutils.H5PickleProxy) and hv.obj is None:
                out_qcd[hk] = ioutils.H5PickleProxy(hv.get())
        with h5py.File(args.output, "w") as fout:
            for k in fin.keys():
                if k == qcd_key:
                    ioutils.pickle_dump_h5py(k, val_qcd, fout)
                else:
                    fin.copy(k, fout)
    print(f"\nWrote OS HDF5 with SS data-driven Fake -> {args.output}")


if __name__ == "__main__":
    main()
