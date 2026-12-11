#!/usr/bin/env python3
"""Build an OS 8-12 GeV IVCR HDF5 with SS data-driven nonprompt background
injected into the QCD process slot for setupRabbit.py and Rabbit fits.

    Fake_SS = max(0, Data_SS - PromptMC_SS) * (OS/SS)_sideband_QCD

Preserves all systematic histograms on prompt processes via zero-copy HDF5
copy, and writes Weight()-storage histograms with exact propagated SS data
+ prompt MC variance into the QCDmuEnrichPt15_2016PostVFP entry.
"""

import argparse

import h5py
import hist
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


def load_group_hists(infile, histname):
    dg = Datagroups(infile, splitGroups=True)
    dg.setNominalName(histname)
    avail = [p for p in dg.groups.keys() if p != "Fake"]
    dg.loadHistsForDatagroups(
        histname, syst="", procsToRead=avail, applySelection=False
    )
    return {
        p: dg.groups[p].hists[histname] for p in avail if histname in dg.groups[p].hists
    }


def extract_val_var(h):
    v = h.view(flow=False)
    if hasattr(v, "value"):
        return np.asarray(v.value, dtype=float), np.asarray(v.variance, dtype=float)
    arr = np.asarray(v, dtype=float)
    # Unweighted data: Poisson variance = count
    return arr, np.maximum(arr, 0.0)


def build_fake_ss_hist(ss_hists, scale, clamp=False):
    h_data = ss_hists["Data"]
    val_d, var_d = extract_val_var(h_data)
    val_p = np.zeros_like(val_d)
    var_p = np.zeros_like(var_d)
    for p in PROMPT_GROUPS:
        if p in ss_hists:
            vp, vrp = extract_val_var(ss_hists[p])
            val_p += vp
            var_p += vrp

    diff = val_d - val_p
    raw_sum = float(diff.sum()) * scale
    if clamp:
        fake_val = np.maximum(diff, 0.0) * scale
        fake_var = np.where(fake_val > 0.0, (var_d + var_p) * (scale**2), 0.0)
        if diff.ndim >= 2:
            n_mt, n_iso = diff.shape[-2], diff.shape[-1]
            for imt in range(n_mt):
                for iiso in range(n_iso):
                    unbiased = max(float(diff[..., imt, iiso].sum()) * scale, 0.0)
                    clamped = float(fake_val[..., imt, iiso].sum())
                    if clamped > 0.0:
                        corr = unbiased / clamped
                        fake_val[..., imt, iiso] *= corr
                        fake_var[..., imt, iiso] *= corr**2
    else:
        # Store unbiased subtraction so setupRabbit projections/rebinnings sum bins
        # first before TensorWriter clips any rare negative projected bins.
        fake_val = diff * scale
        fake_var = (var_d + var_p) * (scale**2)

    h_out = hist.Hist(*h_data.axes, storage=hist.storage.Weight())
    h_out.view(flow=False).value[:] = fake_val
    h_out.view(flow=False).variance[:] = fake_var
    return (
        h_out,
        float(val_d.sum()),
        float(val_p.sum()),
        float(fake_val.sum()),
        raw_sum,
    )


def compute_sideband_os_ss(os_mll, ss_mll):
    def _sb(h):
        return float(
            h[complex(0, 8.0) : complex(0, 8.9), :, :].sum().value
            + h[complex(0, 10.8) : complex(0, 12.0), :, :].sum().value
        )

    os_sb = _sb(os_mll["QCD"])
    ss_sb = _sb(ss_mll["QCD"])
    ratio = os_sb / ss_sb if ss_sb > 0 else 1.0
    return ratio, os_sb, ss_sb


def print_bin_stats(h_data):
    val, _ = extract_val_var(h_data)
    ax_names = [a.name for a in h_data.axes]
    print(f"\n=== OS 8-12 GeV Data Bin Statistics ({ax_names}, shape={val.shape}) ===")
    print(
        f"  Full 5D ({val.size} bins): total={val.sum():.0f}, min={val.min():.0f}, "
        f"p10={np.percentile(val, 10):.1f}, median={np.median(val):.1f}, "
        f"frac==0={(val == 0).mean():.3f}, frac<5={(val < 5).mean():.3f}"
    )
    # Check 2x2 rebinned eta(24) x pt(15) x charge(2) x mt(3) x relIso(2)
    if val.shape[:2] == (48, 30):
        v22 = val.reshape(24, 2, 15, 2, *val.shape[2:]).sum(axis=(1, 3))
        print(
            f"  Rebin eta2x pt2x ({v22.size} bins): min={v22.min():.0f}, "
            f"p10={np.percentile(v22, 10):.1f}, median={np.median(v22):.1f}, "
            f"frac<5={(v22 < 5).mean():.3f}"
        )
        v43 = val.reshape(12, 4, 10, 3, *val.shape[2:]).sum(axis=(1, 3))
        print(
            f"  Rebin eta4x pt3x ({v43.size} bins): min={v43.min():.0f}, "
            f"p10={np.percentile(v43, 10):.1f}, median={np.median(v43):.1f}, "
            f"frac<5={(v43 < 5).mean():.3f}"
        )
    # 4D projections: pt-charge-mt-relIso and eta-charge-mt-relIso
    v_pt = val.sum(axis=0)
    v_eta = val.sum(axis=1)
    print(
        f"  4D pt-charge-mt-relIso ({v_pt.size} bins): min={v_pt.min():.0f}, "
        f"p10={np.percentile(v_pt, 10):.1f}, median={np.median(v_pt):.1f}"
    )
    print(
        f"  4D eta-charge-mt-relIso ({v_eta.size} bins): min={v_eta.min():.0f}, "
        f"p10={np.percentile(v_eta, 10):.1f}, median={np.median(v_eta):.1f}"
    )


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--osFile", required=True, help="OS 8-12 GeV IVCR HDF5")
    parser.add_argument("--ssFile", required=True, help="SS 8-12 GeV IVCR HDF5")
    parser.add_argument(
        "--osSsScale",
        type=float,
        default=0.0,
        help="Fixed OS/SS transfer factor; if <=0, compute from sideband QCD MC [8.0,8.9]+[10.8,12.0]",
    )
    parser.add_argument("-o", "--output", required=True, help="Output HDF5")
    args = parser.parse_args()

    os_mll = load_group_hists(args.osFile, "lowMassDimuonMll")
    ss_mll = load_group_hists(args.ssFile, "lowMassDimuonMll")
    os_nom = load_group_hists(args.osFile, "nominal")
    ss_nom = load_group_hists(args.ssFile, "nominal")

    if args.osSsScale > 0.0:
        scale = float(args.osSsScale)
        print(f"Using fixed OS/SS transfer factor = {scale:.4f}")
    else:
        scale, os_sb, ss_sb = compute_sideband_os_ss(os_mll, ss_mll)
        print(
            f"Measured sideband QCD-MC OS/SS transfer factor = {scale:.4f} "
            f"(OS_sb={os_sb:.1f} / SS_sb={ss_sb:.1f})"
        )

    h_fake_nom, d_ss, p_ss, f_nom, f_nom_raw = build_fake_ss_hist(
        ss_nom, scale, clamp=False
    )
    h_fake_mll, _, _, f_mll, f_mll_raw = build_fake_ss_hist(ss_mll, scale, clamp=True)
    print(
        f"nominal Fake_SS: SS_Data={d_ss:.0f}, SS_PromptMC={p_ss:.1f}, "
        f"unbiased={f_nom_raw:.1f}, Fake_SS(scaled)={f_nom:.1f} "
        f"(mll unbiased={f_mll_raw:.1f}, sum={f_mll:.1f})"
    )

    # Check total OS Data vs Prompt + Fake_SS per (mt, relIso)
    print("\n=== OS 8-12 GeV Prefit Closure Summary (nominal) ===")
    mt_labels = ["mT 0-20", "mT 20-40", "mT >= 40"]
    iso_labels = ["passIso", "failIso"]
    os_d, _ = extract_val_var(os_nom["Data"])
    os_p_tot = sum(extract_val_var(os_nom[p])[0] for p in PROMPT_GROUPS if p in os_nom)
    os_u_tot = sum(
        extract_val_var(os_nom[p])[0]
        for p in ("Upsilon1S", "Upsilon2S", "Upsilon3S")
        if p in os_nom
    )
    fk_v, _ = extract_val_var(h_fake_nom)
    for imt, ml in enumerate(mt_labels):
        for iiso, il in enumerate(iso_labels):
            dv = os_d[:, :, :, imt, iiso].sum()
            pv = os_p_tot[:, :, :, imt, iiso].sum()
            uv = os_u_tot[:, :, :, imt, iiso].sum()
            fv = fk_v[:, :, :, imt, iiso].sum()
            print(
                f"  {ml:8s} {il:7s}: Data={dv:7.0f} | Ups={uv:7.1f} Prompt={pv:7.1f} "
                f"+ Fake_SS={fv:7.1f} = {pv+fv:7.1f} | Data/Pred={dv/(pv+fv):.4f}"
            )
    dv_all = os_d.sum()
    pv_all = os_p_tot.sum()
    fv_all = fk_v.sum()
    print(
        f"  {'TOTAL':16s}: Data={dv_all:7.0f} | Prompt={pv_all:7.1f} + Fake_SS={fv_all:7.1f} "
        f"= {pv_all+fv_all:7.1f} | Data/Pred={dv_all/(pv_all+fv_all):.4f}"
    )

    print_bin_stats(os_nom["Data"])

    qcd_key = "QCDmuEnrichPt15_2016PostVFP"
    with h5py.File(args.osFile, "r") as fin:
        val_qcd = ioutils.pickle_load_h5py(fin[qcd_key])
        out_qcd = val_qcd["output"]
        out_qcd["nominal"] = ioutils.H5PickleProxy(h_fake_nom)
        out_qcd["lowMassDimuonMll"] = ioutils.H5PickleProxy(h_fake_mll)
        for hk, hv in list(out_qcd.items()):
            if isinstance(hv, ioutils.H5PickleProxy) and hv.obj is None:
                out_qcd[hk] = ioutils.H5PickleProxy(hv.get())
        with h5py.File(args.output, "w") as fout:
            for k in fin.keys():
                if k == qcd_key:
                    ioutils.pickle_dump_h5py(k, val_qcd, fout)
                else:
                    fin.copy(k, fout)

    print(f"\nWrote OS IVCR HDF5 with SS data-driven Fake -> {args.output}")


if __name__ == "__main__":
    main()
