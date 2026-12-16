#!/usr/bin/env python3
"""Apply a measured prompt-Upsilon isolation SF(|eta|, pT, dR) bundle
(from fit_upsilon_iso_efficiency.py) onto a histmaker HDF5 file so that
scripts/plotting/makeDataMCStackPlot.py can validate closure across all
relIso x mT regions and kinematic projections (mll, eta, pt, dR).

For Upsilon{1,2,3}SToMuMu_2016PostVFP:
  - Starts from lowMassDimuonIso_noIsoSF (which carries reco+tracking+idip+trigger
    SF and unfolded Upsilon helicity weights, without the Z-pole iso/antiiso SF).
  - Applies SF_pass(|eta|, pT, dR) to relIso bin 0 (I_rel < 0.15) and
    SF_fail(|eta|, pT, dR) to relIso bins >= 1 (I_rel >= 0.15).
  - Stores the result as `lowMassDimuonIso` (and keeps the original Z-pole-SF
    nominal as `lowMassDimuonIso_zPoleSF`).
"""

import argparse
import pickle

import h5py
import lz4.frame
import numpy as np

from scripts.studies.quarkonia.fit_upsilon_iso_efficiency import (
    UPSILON_PROCS,
    cheb_eval,
    eval_eff_factors,
)
from wums import ioutils

DATASET_TO_STATE = {
    "Upsilon1SToMuMu_2016PostVFP": 0,
    "Upsilon2SToMuMu_2016PostVFP": 1,
    "Upsilon3SToMuMu_2016PostVFP": 2,
}


def eval_sf_for_bin(bundle, state_idx, eta_val, pt_val, dr_val, e_mc):
    """Evaluate (sf_pass, sf_fail) for a given (eta, pT, dR) bin from a fitted bundle."""
    summary = bundle["summary"]
    mode = summary["mode"]
    kin_axes = bundle["kin_axes"]
    theta = np.asarray(bundle["theta"], dtype=float)
    param_names = summary["param_names"]

    # Map values to fit axes
    ax_map = {ax.name: ax for ax in kin_axes}
    eta_ax_name = "eta" if "eta" in ax_map else "abseta"
    eta_coord_val = eta_val if eta_ax_name == "eta" else abs(eta_val)
    if mode == "binned":
        # Direct cell lookup
        coords = []
        for ax in kin_axes:
            v = {"eta": eta_val, "abseta": abs(eta_val), "pt": pt_val, "dR": dr_val}[
                ax.name
            ]
            idx = int(np.clip(ax.index(v), 0, ax.size - 1))
            coords.append(idx)
        coord_t = tuple(coords)
        cell_coords = bundle["cell_coords"]
        if coord_t in cell_coords:
            ic = cell_coords.index(coord_t)
            P_val = float(bundle["B_state"][state_idx][ic] @ theta)
        else:
            # Fallback to nearest active cell in (eta, pt, dR)
            best_ic = min(
                range(len(cell_coords)),
                key=lambda k: sum(
                    (cell_coords[k][j] - coords[j]) ** 2 for j in range(len(coords))
                ),
            )
            P_val = float(bundle["B_state"][state_idx][best_ic] @ theta)
    else:
        # Smooth Chebyshev evaluation at arbitrary (eta/|eta|, pT[, dR])
        eta_ax = ax_map[eta_ax_name]
        pt_ax = ax_map["pt"]
        ie = int(np.clip(eta_ax.index(eta_coord_val), 0, eta_ax.size - 1))
        pt_lo, pt_hi = float(pt_ax.edges[0]), float(pt_ax.edges[-1])
        x_pt = 2.0 * (np.clip(pt_val, pt_lo, pt_hi) - pt_lo) / (pt_hi - pt_lo) - 1.0
        has_dr = "dR" in ax_map
        if has_dr:
            dr_ax = ax_map["dR"]
            idr_fit = int(np.clip(dr_ax.index(dr_val), 0, dr_ax.size - 1))
            dr_lo, dr_hi = float(dr_ax.edges[0]), float(dr_ax.edges[-1])
            split_cone = summary.get("splitConeDR", False) and (dr_lo < 0.40 - 1e-6)
            if split_cone:
                x_dr = 2.0 * (np.clip(dr_val, 0.40, 1.00) - 0.40) / (1.00 - 0.40) - 1.0
            else:
                x_dr = (
                    2.0 * (np.clip(dr_val, dr_lo, dr_hi) - dr_lo) / (dr_hi - dr_lo)
                    - 1.0
                )
        else:
            idr_fit = -1
            x_dr = 0.0

        P_val = 0.0
        for pname, tval in zip(param_names, theta):
            if pname == f"effIso_{eta_ax_name}{ie}_c0":
                P_val += tval
            elif pname.startswith("effIso_pt_c"):
                k = int(pname.split("_c")[1])
                P_val += tval * float(cheb_eval(k, x_pt))
            elif has_dr and pname.startswith("effIso_dR_c"):
                m = int(pname.split("_c")[1])
                P_val += tval * float(cheb_eval(m, x_dr))
            elif has_dr and pname == "effIso_pt1_dR1":
                P_val += tval * float(cheb_eval(1, x_pt) * cheb_eval(1, x_dr))
            elif (
                pname.startswith(f"effIso_{eta_ax_name}{ie}_pt") and "_dR" not in pname
            ):
                k = int(pname.split("_pt")[1])
                P_val += tval * float(cheb_eval(k, x_pt))
            elif has_dr and pname.startswith(f"effIso_{eta_ax_name}{ie}_dR"):
                m = int(pname.split("_dR")[1])
                P_val += tval * float(cheb_eval(m, x_dr))
            elif has_dr and pname == f"effIso_{eta_ax_name}{ie}_pt1_dR1":
                P_val += tval * float(cheb_eval(1, x_pt) * cheb_eval(1, x_dr))
            elif has_dr and pname == f"effIso_inCone_dR{idr_fit}":
                P_val += tval
            elif pname == f"effIso_delta_{UPSILON_PROCS[state_idx]}":
                P_val += tval

    w_p, w_f, _, _, _ = eval_eff_factors(mode, np.array([e_mc]), np.array([P_val]))
    return float(w_p[0]), float(w_f[0])


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument(
        "infile", help="Input histmaker HDF5 file (with lowMassDimuonIso)"
    )
    parser.add_argument("--sf", required=True, help="Fitted SF .pkl.lz4 bundle")
    parser.add_argument(
        "-o", "--output", required=True, help="Output reweighted HDF5 file"
    )
    parser.add_argument(
        "--allProcsMll",
        default=None,
        help="Optional full all-process HDF5 file (with lowMassDimuonMll) whose 8-12 GeV "
        "Upsilon1S/2S/3S slice will be replaced by the exact 3D-reweighted projection",
    )
    parser.add_argument(
        "--allProcsOut",
        default=None,
        help="Output path for reweighted all-process HDF5 file",
    )
    args = parser.parse_args()

    with lz4.frame.open(args.sf, "rb") as f:
        bundle = pickle.load(f)

    proj_mll_new = {}
    with h5py.File(args.infile, "r") as fin:
        results = {}
        for k in fin.keys():
            if k != "meta_info":
                results[k] = ioutils.pickle_load_h5py(fin[k])

        for dname, s_idx in DATASET_TO_STATE.items():
            if dname not in results:
                continue
            out = results[dname]["output"]
            if "lowMassDimuonIso_noIsoSF" not in out:
                raise KeyError(f"{dname} missing lowMassDimuonIso_noIsoSF")

            h_zpole = out["lowMassDimuonIso"].get().copy()
            h_noiso = out["lowMassDimuonIso_noIsoSF"].get()
            h_new = h_noiso.copy()

            # Axes: [mll, eta, pt, dR, mt, relIso]
            assert h_new.axes.name == ("mll", "eta", "pt", "dR", "mt", "relIso")
            eta_c = h_new.axes[1].centers
            pt_c = h_new.axes[2].centers
            dr_c = h_new.axes[3].centers

            v_in = h_noiso.view(flow=False)
            v_out = h_new.view(flow=False)

            n_eta = len(eta_c)
            signed_eta_bundle = any(ax.name == "eta" for ax in bundle["kin_axes"])
            if signed_eta_bundle:
                for ie, eta_val in enumerate(eta_c):
                    for ip, pt_val in enumerate(pt_c):
                        for idr, dr_val in enumerate(dr_c):
                            p_sum = float(v_in.value[:, ie, ip, idr, :, 0].sum())
                            f_sum = float(v_in.value[:, ie, ip, idr, :, 1:].sum())
                            e_mc = (
                                p_sum / (p_sum + f_sum) if (p_sum + f_sum) > 0 else 0.90
                            )
                            sf_p, sf_f = eval_sf_for_bin(
                                bundle,
                                s_idx,
                                float(eta_val),
                                float(pt_val),
                                float(dr_val),
                                e_mc,
                            )
                            v_out.value[:, ie, ip, idr, :, 0] *= sf_p
                            v_out.variance[:, ie, ip, idr, :, 0] *= sf_p**2
                            v_out.value[:, ie, ip, idr, :, 1:] *= sf_f
                            v_out.variance[:, ie, ip, idr, :, 1:] *= sf_f**2
            else:
                half = n_eta // 2
                for ie_pos in range(half):
                    ie_neg = half - 1 - ie_pos
                    ie_hi = half + ie_pos
                    abseta_val = abs(float(eta_c[ie_hi]))
                    for ip, pt_val in enumerate(pt_c):
                        for idr, dr_val in enumerate(dr_c):
                            p_sum = float(
                                v_in.value[:, ie_neg, ip, idr, :, 0].sum()
                                + v_in.value[:, ie_hi, ip, idr, :, 0].sum()
                            )
                            f_sum = float(
                                v_in.value[:, ie_neg, ip, idr, :, 1:].sum()
                                + v_in.value[:, ie_hi, ip, idr, :, 1:].sum()
                            )
                            e_mc = (
                                p_sum / (p_sum + f_sum) if (p_sum + f_sum) > 0 else 0.90
                            )
                            sf_p, sf_f = eval_sf_for_bin(
                                bundle,
                                s_idx,
                                abseta_val,
                                float(pt_val),
                                float(dr_val),
                                e_mc,
                            )
                            for ie in (ie_neg, ie_hi):
                                v_out.value[:, ie, ip, idr, :, 0] *= sf_p
                                v_out.variance[:, ie, ip, idr, :, 0] *= sf_p**2
                                v_out.value[:, ie, ip, idr, :, 1:] *= sf_f
                                v_out.variance[:, ie, ip, idr, :, 1:] *= sf_f**2

            out["lowMassDimuonIso_zPoleSF"] = ioutils.H5PickleProxy(h_zpole)
            out["lowMassDimuonIso"] = ioutils.H5PickleProxy(h_new)
            # Materialize all other proxies in this modified dataset before dumping
            for hk, hv in list(out.items()):
                if isinstance(hv, ioutils.H5PickleProxy) and hv.obj is None:
                    out[hk] = ioutils.H5PickleProxy(hv.get())
            proj_mll_new[dname] = h_new.project("mll", "mt", "relIso")
            p_old = float(h_zpole.view(flow=False).value[..., 0].sum())
            f_old = float(h_zpole.view(flow=False).value[..., 1:].sum())
            p_new = float(h_new.view(flow=False).value[..., 0].sum())
            f_new = float(h_new.view(flow=False).value[..., 1:].sum())
            print(
                f"{dname}: passIso {p_old:.1f} -> {p_new:.1f} ({p_new/p_old:.4f}), "
                f"failIso {f_old:.1f} -> {f_new:.1f} ({f_new/f_old:.4f})"
            )

        with h5py.File(args.output, "w") as fout:
            for k in fin.keys():
                if k in DATASET_TO_STATE and k in results:
                    ioutils.pickle_dump_h5py(k, results[k], fout)
                else:
                    fin.copy(k, fout)
    print(f"Wrote reweighted HDF5 -> {args.output}")

    if args.allProcsMll and args.allProcsOut:
        with h5py.File(args.allProcsMll, "r") as fall:
            wrapped = list(fall.keys()) == ["results"]
            if wrapped:
                all_res = ioutils.pickle_load_h5py(fall["results"])
                modified_count = 0
                for dname, h_proj in proj_mll_new.items():
                    if dname not in all_res:
                        continue
                    out = all_res[dname]["output"]
                    if "lowMassDimuonMll" not in out:
                        continue
                    h_mll_orig = out["lowMassDimuonMll"].get().copy()
                    h_mll_new = h_mll_orig.copy()
                    assert np.allclose(
                        h_mll_new.axes[0].edges[160:], h_proj.axes[0].edges
                    )
                    v_mll = h_mll_new.view(flow=False)
                    v_proj = h_proj.view(flow=False)
                    v_mll.value[160:240, :, :] = v_proj.value
                    v_mll.variance[160:240, :, :] = v_proj.variance
                    out["lowMassDimuonMll"] = ioutils.H5PickleProxy(h_mll_new)
                    modified_count += 1
                assert modified_count == len(
                    proj_mll_new
                ), f"Expected to update {len(proj_mll_new)} Upsilon datasets, updated {modified_count}"
                # Materialize all proxies so pickle_dump_h5py writes every dataset cleanly
                for dval in all_res.values():
                    if isinstance(dval, dict) and "output" in dval:
                        for hk, hv in list(dval["output"].items()):
                            if isinstance(hv, ioutils.H5PickleProxy) and hv.obj is None:
                                dval["output"][hk] = ioutils.H5PickleProxy(hv.get())
                with h5py.File(args.allProcsOut, "w") as fout:
                    for k, v in all_res.items():
                        ioutils.pickle_dump_h5py(k, v, fout)
            else:
                modified_all = {}
                for dname, h_proj in proj_mll_new.items():
                    if dname not in fall:
                        continue
                    val = ioutils.pickle_load_h5py(fall[dname])
                    out = val["output"]
                    if "lowMassDimuonMll" not in out:
                        continue
                    h_mll_orig = out["lowMassDimuonMll"].get().copy()
                    h_mll_new = h_mll_orig.copy()
                    assert np.allclose(
                        h_mll_new.axes[0].edges[160:], h_proj.axes[0].edges
                    )
                    v_mll = h_mll_new.view(flow=False)
                    v_proj = h_proj.view(flow=False)
                    v_mll.value[160:240, :, :] = v_proj.value
                    v_mll.variance[160:240, :, :] = v_proj.variance
                    out["lowMassDimuonMll"] = ioutils.H5PickleProxy(h_mll_new)
                    for hk, hv in list(out.items()):
                        if isinstance(hv, ioutils.H5PickleProxy) and hv.obj is None:
                            out[hk] = ioutils.H5PickleProxy(hv.get())
                    modified_all[dname] = val
                assert len(modified_all) == len(
                    proj_mll_new
                ), f"Expected to update {len(proj_mll_new)} Upsilon datasets, updated {len(modified_all)}"
                with h5py.File(args.allProcsOut, "w") as fout:
                    for k in fall.keys():
                        if k in modified_all:
                            ioutils.pickle_dump_h5py(k, modified_all[k], fout)
                        else:
                            fall.copy(k, fout)
        print(f"Wrote all-process 6-region validation HDF5 -> {args.allProcsOut}")


if __name__ == "__main__":
    main()
