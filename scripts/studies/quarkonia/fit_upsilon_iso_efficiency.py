#!/usr/bin/env python3
"""Measure prompt Upsilon(1S,2S,3S) conditional isolation efficiency
eps_iso|HLT = P(I_rel < 0.15 | HLT_Iso(Tk)Mu24, ID) and Data/MC scale factor
SF_iso(|eta|, pT, dR) in the 8 < m(mumu) < 12 GeV inverted-veto control sample
using Rabbit (TensorWriter + rabbit_fit.py).

Supports:
  - Model-independent binned fits (1D projections or 3D cells)
  - PR #709 linear Chebyshev parameterization:
      f_pass = 1 + P(theta),  f_fail = (1 - e_MC*(1 + P(theta))) / (1 - e_MC)
  - Bounded logit-Chebyshev parameterization:
      logit(eps_data) = logit(e_MC) + P(theta)
iterated in Rabbit to the exact nonlinear fixed point, with full-Hessian EDM
and covariance propagation.
"""

import argparse
import json
import os
import pickle
import subprocess

import hist
import lz4.frame
import numpy as np
from scipy.ndimage import gaussian_filter1d
from scipy.special import expit, logit

import rabbit.io_tools
from rabbit.tensorwriter import TensorWriter
from wremnants.postprocessing.datagroups.datagroups import Datagroups

UPSILON_PROCS = ["Upsilon1S", "Upsilon2S", "Upsilon3S"]
SIDEBAND_MASK_LO = 8.95
SIDEBAND_MASK_HI = 10.75


def cheb_eval(order, x):
    """Chebyshev polynomial T_order(x) on [-1, 1]."""
    if order == 0:
        return np.ones_like(x, dtype=float)
    if order == 1:
        return np.asarray(x, dtype=float)
    if order == 2:
        x = np.asarray(x, dtype=float)
        return 2.0 * x * x - 1.0
    if order == 3:
        x = np.asarray(x, dtype=float)
        return 4.0 * x * x * x - 3.0 * x
    raise ValueError(f"Unsupported Chebyshev order {order}")


def shift_mll_template(vals, edges, frac_shift):
    """Conserve-integral mass scale shift m -> m * (1 + frac_shift) via CDF interpolation."""
    cdf = np.concatenate(([0.0], np.cumsum(vals)))
    total = cdf[-1]
    if total <= 0:
        return vals.copy()
    # Evaluate original CDF at edges / (1 + frac_shift)
    src_edges = edges / (1.0 + frac_shift)
    shifted_cdf = np.interp(src_edges, edges, cdf, left=0.0, right=total)
    out = np.diff(shifted_cdf)
    # Guard against tiny numerical negatives
    out = np.maximum(out, 0.0)
    if out.sum() > 0:
        out *= total / out.sum()
    return out


def smear_mll_template(vals, edges, sigma_gev):
    """Conserve-integral Gaussian smearing along mll axis."""
    total = vals.sum()
    if total <= 0 or sigma_gev <= 0:
        return vals.copy()
    binw = float(edges[1] - edges[0])
    sigma_bins = sigma_gev / binw
    out = gaussian_filter1d(vals, sigma=sigma_bins, mode="nearest")
    out = np.maximum(out, 0.0)
    if out.sum() > 0:
        out *= total / out.sum()
    return out


def fold_abseta(h):
    """Fold symmetric signed eta axis [-2.4, ..., 0, ..., 2.4] into abseta [0, ..., 2.4]."""
    ax_idx = h.axes.name.index("eta")
    edges = h.axes[ax_idx].edges
    n = len(edges) - 1
    assert n % 2 == 0 and np.allclose(
        edges[: n // 2], -edges[n // 2 + 1 :][::-1]
    ), f"Expected symmetric eta axis, got {edges}"
    pos_edges = edges[n // 2 :]
    new_axes = list(h.axes)
    new_axes[ax_idx] = hist.axis.Variable(
        pos_edges, name="abseta", underflow=False, overflow=False
    )
    hout = hist.Hist(*new_axes, storage=h.storage_type())
    v = h.view(flow=False)
    v_neg = np.take(v, np.arange(n // 2 - 1, -1, -1), axis=ax_idx)
    v_pos = np.take(v, np.arange(n // 2, n), axis=ax_idx)
    if hasattr(v, "value"):
        hout.view(flow=False).value[:] = v_neg.value + v_pos.value
        hout.view(flow=False).variance[:] = v_neg.variance + v_pos.variance
    else:
        hout.view(flow=False)[:] = v_neg + v_pos
    return hout


def rebin_variable_axis(h, axis_name, new_edges):
    """Merge contiguous bins of a Variable/Regular axis onto subset new_edges."""
    ax_idx = h.axes.name.index(axis_name)
    old_edges = h.axes[ax_idx].edges
    indices = []
    for e in new_edges:
        matches = np.where(np.isclose(old_edges, e, atol=1e-6))[0]
        if len(matches) == 0:
            raise ValueError(
                f"Edge {e} not found in axis '{axis_name}' edges {old_edges}"
            )
        indices.append(int(matches[0]))
    new_axes = list(h.axes)
    new_axes[ax_idx] = hist.axis.Variable(
        new_edges, name=axis_name, underflow=False, overflow=False
    )
    hout = hist.Hist(*new_axes, storage=h.storage_type())
    v_in = h.view(flow=False)
    v_out = hout.view(flow=False)
    for j in range(len(indices) - 1):
        sl_in = [slice(None)] * v_in.ndim
        sl_out = [slice(None)] * v_out.ndim
        sl_in[ax_idx] = slice(indices[j], indices[j + 1])
        sl_out[ax_idx] = j
        if hasattr(v_in, "value"):
            v_out.value[tuple(sl_out)] = v_in.value[tuple(sl_in)].sum(axis=ax_idx)
            v_out.variance[tuple(sl_out)] = v_in.variance[tuple(sl_in)].sum(axis=ax_idx)
        else:
            v_out[tuple(sl_out)] = v_in[tuple(sl_in)].sum(axis=ax_idx)
    return hout


def collapse_mt_and_iso(h, mt_region="all"):
    """Select/sum mT region (edges [0, 20, 40, inf]) and collapse relIso into [passIso, failIso]."""
    mt_idx = h.axes.name.index("mt")
    mt_edges = h.axes[mt_idx].edges
    if mt_region == "all":
        h = h[{mt_idx: sum}]
    elif mt_region == "low":
        # mT < 40 GeV (bins 0..cut_idx-1 summed)
        cut_idx = int(np.argmin(np.abs(mt_edges - 40.0)))
        h = h[{mt_idx: slice(0, cut_idx, sum)}]
    elif mt_region == "high":
        # mT >= 40 GeV (bins cut_idx..end summed)
        cut_idx = int(np.argmin(np.abs(mt_edges - 40.0)))
        h = h[{mt_idx: slice(cut_idx, None, sum)}]
    else:
        raise ValueError(f"Unknown mt_region={mt_region}")

    iso_idx = h.axes.name.index("relIso")
    new_axes = list(h.axes)
    new_axes[iso_idx] = hist.axis.StrCategory(["passIso", "failIso"], name="isoCat")
    hout = hist.Hist(*new_axes, storage=h.storage_type())
    v_in = h.view(flow=False)
    v_out = hout.view(flow=False)

    sl_pass_in = [slice(None)] * v_in.ndim
    sl_pass_in[iso_idx] = 0
    sl_fail_in = [slice(None)] * v_in.ndim
    sl_fail_in[iso_idx] = slice(1, None)

    sl_pass_out = [slice(None)] * v_out.ndim
    sl_pass_out[iso_idx] = 0
    sl_fail_out = [slice(None)] * v_out.ndim
    sl_fail_out[iso_idx] = 1

    if hasattr(v_in, "value"):
        v_out.value[tuple(sl_pass_out)] = v_in.value[tuple(sl_pass_in)]
        v_out.variance[tuple(sl_pass_out)] = v_in.variance[tuple(sl_pass_in)]
        v_out.value[tuple(sl_fail_out)] = v_in.value[tuple(sl_fail_in)].sum(
            axis=iso_idx
        )
        v_out.variance[tuple(sl_fail_out)] = v_in.variance[tuple(sl_fail_in)].sum(
            axis=iso_idx
        )
    else:
        v_out[tuple(sl_pass_out)] = v_in[tuple(sl_pass_in)]
        v_out[tuple(sl_fail_out)] = v_in[tuple(sl_fail_in)].sum(axis=iso_idx)
    return hout


def load_prepared_hists(
    infile,
    project_axis="none",
    mt_region="all",
    rebin_mll=1,
    dr_edges=None,
    pt_edges=None,
    signed_eta=False,
):
    """Load Data and Upsilon1S/2S/3S (noIsoSF and nominal) histograms."""
    base_name = "lowMassDimuonComp" if project_axis == "compPt" else "lowMassDimuonIso"
    dg = Datagroups(infile, splitGroups=True)
    dg.setNominalName(base_name)
    avail = list(dg.groups.keys())
    procs_nom = [p for p in ["Data", *UPSILON_PROCS] if p in avail]
    dg.loadHistsForDatagroups(
        base_name, syst="", procsToRead=procs_nom, applySelection=False
    )
    dg.loadHistsForDatagroups(
        base_name, syst="noIsoSF", procsToRead=UPSILON_PROCS, applySelection=False
    )

    def _prep(h):
        if project_axis not in ("compPt", "eta_pt", "eta") and not signed_eta:
            h = fold_abseta(h)
        h = collapse_mt_and_iso(h, mt_region=mt_region)
        if rebin_mll > 1:
            h = h[{"mll": hist.rebin(rebin_mll)}]
        return h

    data_fine = _prep(dg.groups["Data"].hists[base_name])
    ups_noiso_fine = {p: _prep(dg.groups[p].hists["noIsoSF"]) for p in UPSILON_PROCS}
    ups_nom_fine = {p: _prep(dg.groups[p].hists[base_name]) for p in UPSILON_PROCS}

    # Compute signal-weighted mean coordinate per merged bin for dR / pt before rebinning
    tot_sig_fine = sum(ups_noiso_fine[p].values(flow=False) for p in UPSILON_PROCS)
    sig_means = {}
    for ax_name, new_edges in [("dR", dr_edges), ("pt", pt_edges)]:
        if new_edges is not None and ax_name in data_fine.axes.name:
            ax_idx = data_fine.axes.name.index(ax_name)
            old_edges = data_fine.axes[ax_idx].edges
            old_centers = 0.5 * (old_edges[:-1] + old_edges[1:])
            w_1d = tot_sig_fine.sum(
                axis=tuple(i for i in range(tot_sig_fine.ndim) if i != ax_idx)
            )
            means = []
            for j in range(len(new_edges) - 1):
                mask = (old_centers >= new_edges[j]) & (old_centers <= new_edges[j + 1])
                wm = w_1d[mask]
                if wm.sum() > 0:
                    means.append(float(np.sum(wm * old_centers[mask]) / wm.sum()))
                else:
                    means.append(0.5 * (new_edges[j] + new_edges[j + 1]))
            sig_means[ax_name] = means

    def _finish(h):
        if dr_edges is not None and "dR" in h.axes.name:
            h = rebin_variable_axis(h, "dR", dr_edges)
        if pt_edges is not None and "pt" in h.axes.name:
            h = rebin_variable_axis(h, "pt", pt_edges)
        if project_axis == "none":
            return h
        if project_axis == "eta_pt":
            keep = ["mll", "eta", "pt", "isoCat"]
            return h.project(*keep)
        if project_axis == "abseta_pt":
            keep = ["mll", "abseta", "pt", "isoCat"]
            return h.project(*keep)
        keep = ["mll", project_axis, "isoCat"]
        return h.project(*keep)

    data_h = _finish(data_fine)
    ups_noiso = {p: _finish(ups_noiso_fine[p]) for p in UPSILON_PROCS}
    ups_nom = {p: _finish(ups_nom_fine[p]) for p in UPSILON_PROCS}
    return data_h, ups_noiso, ups_nom, sig_means


def build_basis_matrix(
    cell_coords,
    cell_meta,
    mode,
    eta_mode="additive",
    pt_order=1,
    dr_order=1,
    pt_dr_cross=False,
    per_state_sf=False,
    split_cone_dr=True,
):
    """Return (param_names, B_state) where B_state[state_idx] has shape (n_cells, n_params).

    For mode == 'binned', one parameter per active cell.
    For mode in ('cheb_linear', 'cheb_logit'), Chebyshev basis in (abseta, pt, dR)
    or 1D projection variable. When split_cone_dr=True and dR spans across 0.40,
    the Chebyshev polynomial in dR is defined on [0.40, 1.00] and each dR bin
    with upper edge <= 0.40 receives an independent cone-interior step offset so
    the sharp PF cone edge at dR=0.40 never introduces polynomial ringing.
    """
    n_cells = len(cell_coords)
    n_states = len(UPSILON_PROCS)

    if mode == "binned":
        names = [f"effIso_{m['label']}" for m in cell_meta]
        B_base = np.eye(n_cells, dtype=float)
    else:
        axis_names = cell_meta[0]["axis_names"]
        if len(axis_names) == 1:
            ax = axis_names[0]
            x_vals = np.array([m["xtilde"][ax] for m in cell_meta], dtype=float)
            deg = pt_order if ax == "pt" else dr_order
            names = [f"effIso_{ax}_c{k}" for k in range(deg + 1)]
            B_base = np.column_stack([cheb_eval(k, x_vals) for k in range(deg + 1)])
        else:
            # Multi-dimensional (abseta/eta, pt[, dR])
            eta_ax = "abseta" if "abseta" in axis_names else "eta"
            eta_ids = sorted(set(c[0] for c in cell_coords))
            x_pt = np.array([m["xtilde"]["pt"] for m in cell_meta], dtype=float)
            has_dr = "dR" in axis_names
            if has_dr:
                dr_centers = np.array(
                    [m["centers"]["dR"] for m in cell_meta], dtype=float
                )
                dr_hi_edges = np.array(
                    [m["bounds"]["dR"][1] for m in cell_meta], dtype=float
                )
                if split_cone_dr and np.any(dr_hi_edges <= 0.40 + 1e-6):
                    # Map dR >= 0.40 onto [-1, 1] on [0.40, 1.00]; clamp inside-cone to -1
                    x_dr = (
                        2.0 * (np.clip(dr_centers, 0.40, 1.00) - 0.40) / (1.00 - 0.40)
                        - 1.0
                    )
                    in_cone_dr_ids = sorted(
                        set(
                            c[2]
                            for c, hi in zip(cell_coords, dr_hi_edges)
                            if hi <= 0.40 + 1e-6
                        )
                    )
                else:
                    x_dr = np.array([m["xtilde"]["dR"] for m in cell_meta], dtype=float)
                    in_cone_dr_ids = []
            else:
                x_dr = None
                in_cone_dr_ids = []

            cols = []
            names = []
            if eta_mode == "additive":
                # One intercept per eta bin + shared pt Chebyshev (k>=1) + optional dR Chebyshev (m>=1)
                for ie in eta_ids:
                    mask = np.array([1.0 if c[0] == ie else 0.0 for c in cell_coords])
                    cols.append(mask)
                    names.append(f"effIso_{eta_ax}{ie}_c0")
                for k in range(1, pt_order + 1):
                    cols.append(cheb_eval(k, x_pt))
                    names.append(f"effIso_pt_c{k}")
                if has_dr:
                    for m in range(1, dr_order + 1):
                        cols.append(cheb_eval(m, x_dr))
                        names.append(f"effIso_dR_c{m}")
                    if pt_dr_cross and pt_order >= 1 and dr_order >= 1:
                        cols.append(cheb_eval(1, x_pt) * cheb_eval(1, x_dr))
                        names.append("effIso_pt1_dR1")
            elif eta_mode == "decorr":
                for ie in eta_ids:
                    mask = np.array([1.0 if c[0] == ie else 0.0 for c in cell_coords])
                    cols.append(mask)
                    names.append(f"effIso_{eta_ax}{ie}_c0")
                    for k in range(1, pt_order + 1):
                        cols.append(mask * cheb_eval(k, x_pt))
                        names.append(f"effIso_{eta_ax}{ie}_pt{k}")
                    if has_dr:
                        for m in range(1, dr_order + 1):
                            cols.append(mask * cheb_eval(m, x_dr))
                            names.append(f"effIso_{eta_ax}{ie}_dR{m}")
                        if pt_dr_cross and pt_order >= 1 and dr_order >= 1:
                            cols.append(mask * cheb_eval(1, x_pt) * cheb_eval(1, x_dr))
                            names.append(f"effIso_{eta_ax}{ie}_pt1_dR1")
            else:
                raise ValueError(f"Unknown eta_mode={eta_mode}")

            # Independent step offset for each inside-cone dR bin (dR <= 0.40)
            for idr in in_cone_dr_ids:
                mask = np.array([1.0 if c[2] == idr else 0.0 for c in cell_coords])
                cols.append(mask)
                names.append(f"effIso_inCone_dR{idr}")
            B_base = np.column_stack(cols)

    B_state = [B_base.copy() for _ in range(n_states)]
    if per_state_sf:
        # Add global offsets for Upsilon2S and Upsilon3S relative to Upsilon1S
        for s_idx, s_name in enumerate(UPSILON_PROCS[1:], start=1):
            names.append(f"effIso_delta_{s_name}")
            for j in range(n_states):
                extra = np.ones((n_cells, 1)) if j == s_idx else np.zeros((n_cells, 1))
                B_state[j] = np.hstack([B_state[j], extra])
    return names, B_state


def eval_eff_factors(mode, e_mc, P_val):
    """Return (w_pass, w_fail, dln_wpass_dP, dln_wfail_dP, eps_data)."""
    e_mc = np.clip(e_mc, 1e-4, 0.9995)
    if mode == "cheb_linear":
        f_pass = 1.0 + P_val
        eps_data = np.clip(e_mc * f_pass, 1e-4, 0.9995)
        f_pass = eps_data / e_mc
        f_fail = (1.0 - eps_data) / (1.0 - e_mc)
        dln_pass = 1.0 / f_pass
        dln_fail = -e_mc / (1.0 - eps_data)
        return f_pass, f_fail, dln_pass, dln_fail, eps_data
    elif mode in ("cheb_logit", "binned"):
        eps_data = expit(logit(e_mc) + P_val)
        eps_data = np.clip(eps_data, 1e-4, 0.9995)
        w_pass = eps_data / e_mc
        w_fail = (1.0 - eps_data) / (1.0 - e_mc)
        dln_pass = 1.0 - eps_data
        dln_fail = -eps_data
        return w_pass, w_fail, dln_pass, dln_fail, eps_data
    else:
        raise ValueError(f"Unknown mode={mode}")


def make_smooth_bkg_baseline(data_mll, mll_centers):
    """Fit a positive log-linear baseline to the sidebands of data_mll."""
    sb = (mll_centers < SIDEBAND_MASK_LO) | (mll_centers > SIDEBAND_MASK_HI)
    sb_y = np.maximum(data_mll[sb], 0.0)
    mean_sb = float(np.mean(sb_y))
    if mean_sb <= 0.1:
        mean_sb = max(float(np.mean(data_mll)), 0.1)
        return np.full_like(mll_centers, mean_sb, dtype=float)
    x_sb = (mll_centers[sb] - 10.0) / 2.0
    # Weighted linear fit in log space on positive sideband bins
    pos = sb_y > 0.5
    if np.count_nonzero(pos) >= 4:
        slope, intercept = np.polyfit(
            x_sb[pos], np.log(sb_y[pos]), deg=1, w=np.sqrt(sb_y[pos])
        )
        slope = float(np.clip(slope, -1.5, 1.5))
        x_all = (mll_centers - 10.0) / 2.0
        base = np.exp(intercept + slope * x_all)
        # Re-normalize strictly to sideband sum
        if base[sb].sum() > 0:
            base *= sb_y.sum() / base[sb].sum()
        return np.maximum(base, 1e-3)
    return np.full_like(mll_centers, mean_sb, dtype=float)


def write_rabbit_card(
    out_hdf5,
    data_arr,
    ups_vals,
    ups_vars,
    e_mc_state,
    mll_axis,
    cell_coords,
    cell_meta,
    param_names,
    B_state,
    theta,
    mode,
    delta=0.05,
    bkg_order=1,
    mass_scale_res=True,
    float_state_ratios=True,
    inject_shift=None,
    pseudodata_arr=None,
):
    """Build a Rabbit TensorWriter HDF5 for one linearization point theta."""
    n_cells = len(cell_coords)
    n_mll = mll_axis.size
    mll_edges = mll_axis.edges
    mll_centers = mll_axis.centers
    x_mll = (mll_centers - 10.0) / 2.0
    T1_mll = cheb_eval(1, x_mll)
    T2_mll = cheb_eval(2, x_mll)

    writer = TensorWriter(
        sparse=False,
        systematic_type="log_normal",
        allow_negative_expectation=False,
    )

    # Single combined channel with numeric axes [cell, passIso, mll] so
    # TensorWriter and rabbit_plot_hists.py work seamlessly (passIso: 0=pass, 1=fail)
    axis_cell = hist.axis.Integer(
        0, n_cells, name="cell", underflow=False, overflow=False
    )
    axis_iso = hist.axis.Integer(0, 2, name="isoCat", underflow=False, overflow=False)
    writer.add_channel([axis_cell, axis_iso, mll_axis], name="ch0")

    def _to_hist(arr, var=None):
        if var is None:
            h = hist.Hist(axis_cell, axis_iso, mll_axis, storage=hist.storage.Double())
            h.view(flow=False)[:] = arr
        else:
            h = hist.Hist(axis_cell, axis_iso, mll_axis, storage=hist.storage.Weight())
            h.view(flow=False).value[:] = arr
            h.view(flow=False).variance[:] = var
        return h

    # Data (or injected pseudodata)
    obs = pseudodata_arr if pseudodata_arr is not None else data_arr
    writer.add_data(_to_hist(obs), channel="ch0")

    # Compute current central reweights and derivatives per state & cell
    n_states = len(UPSILON_PROCS)
    n_params = len(param_names)
    ups_reweighted_val = np.zeros_like(ups_vals)
    ups_reweighted_var = np.zeros_like(ups_vars)
    dln_pass_all = np.zeros((n_states, n_cells), dtype=float)
    dln_fail_all = np.zeros((n_states, n_cells), dtype=float)

    for s in range(n_states):
        P_s = B_state[s] @ theta
        w_p, w_f, dln_p, dln_f, _ = eval_eff_factors(mode, e_mc_state[s], P_s)
        dln_pass_all[s] = dln_p
        dln_fail_all[s] = dln_f
        ups_reweighted_val[s, :, 0, :] = ups_vals[s, :, 0, :] * w_p[:, None]
        ups_reweighted_val[s, :, 1, :] = ups_vals[s, :, 1, :] * w_f[:, None]
        ups_reweighted_var[s, :, 0, :] = ups_vars[s, :, 0, :] * (w_p[:, None] ** 2)
        ups_reweighted_var[s, :, 1, :] = ups_vars[s, :, 1, :] * (w_f[:, None] ** 2)

    # Guard tiny zero bins in signal templates
    ups_reweighted_val = np.maximum(ups_reweighted_val, 0.0)
    ups_reweighted_var = np.maximum(ups_reweighted_var, 0.0)

    for s, pname in enumerate(UPSILON_PROCS):
        writer.add_process(
            _to_hist(ups_reweighted_val[s], ups_reweighted_var[s]),
            name=pname,
            channel="ch0",
            signal=False,
        )

    # Smooth analytic continuum background baseline (zero MC-stat variance)
    bkg_base = np.zeros((n_cells, 2, n_mll), dtype=float)
    for ic in range(n_cells):
        for iiso in range(2):
            bkg_base[ic, iiso, :] = make_smooth_bkg_baseline(
                obs[ic, iiso, :], mll_centers
            )
    writer.add_process(
        _to_hist(bkg_base, np.zeros_like(bkg_base)),
        name="Continuum",
        channel="ch0",
        signal=False,
    )

    # 1. Efficiency parameters (unconstrained NOIs, exact analytic first-order logk)
    for ip, pname in enumerate(param_names):
        for s, proc in enumerate(UPSILON_PROCS):
            bcol = B_state[s][:, ip]
            if not np.any(bcol != 0.0):
                continue
            mult = np.ones((n_cells, 2, n_mll), dtype=float)
            logk_p = np.clip(delta * dln_pass_all[s] * bcol, -1.5, 1.5)
            logk_f = np.clip(delta * dln_fail_all[s] * bcol, -1.5, 1.5)
            mult[:, 0, :] = np.exp(logk_p)[:, None]
            mult[:, 1, :] = np.exp(logk_f)[:, None]
            h_var = _to_hist(ups_reweighted_val[s] * mult)
            writer.add_systematic(
                h_var,
                name=pname,
                process=proc,
                channel="ch0",
                mirror=True,
                constrained=False,
                noi=True,
                groups=["effIso"],
            )

    # 2. Free per-cell Upsilon normalization (shared between passIso and failIso and 1S/2S/3S)
    norm_step = 0.2
    for ic in range(n_cells):
        lbl = cell_meta[ic]["label"]
        sname = f"upsilonNorm_{lbl}"
        for s, proc in enumerate(UPSILON_PROCS):
            var_arr = ups_reweighted_val[s].copy()
            var_arr[ic, :, :] *= np.exp(norm_step)
            writer.add_systematic(
                _to_hist(var_arr),
                name=sname,
                process=proc,
                channel="ch0",
                mirror=True,
                constrained=False,
                groups=["upsilonNorm"],
            )

    # 3. Optional global 2S/1S and 3S/1S relative normalization nuisances
    if float_state_ratios:
        for s, proc in enumerate(UPSILON_PROCS[1:], start=1):
            var_arr = ups_reweighted_val[s] * np.exp(0.1)
            writer.add_systematic(
                _to_hist(var_arr),
                name=f"ratio_{proc}",
                process=proc,
                channel="ch0",
                mirror=True,
                constrained=False,
                groups=["upsilonRatio"],
            )

    # 4. Mass scale and resolution morphing per |eta| bin (shared across passIso & failIso & 1S/2S/3S)
    if mass_scale_res:
        axis_names = cell_meta[0]["axis_names"]
        has_eta = ("abseta" in axis_names) or ("eta" in axis_names)
        eta_groups = sorted(set(c[0] for c in cell_coords)) if has_eta else [0]
        for ie in eta_groups:
            cell_idxs = (
                [ic for ic, c in enumerate(cell_coords) if c[0] == ie]
                if has_eta
                else list(range(n_cells))
            )
            for s, proc in enumerate(UPSILON_PROCS):
                arr_up = ups_reweighted_val[s].copy()
                arr_dn = ups_reweighted_val[s].copy()
                arr_sm = ups_reweighted_val[s].copy()
                for ic in cell_idxs:
                    for iiso in range(2):
                        v0 = ups_reweighted_val[s, ic, iiso, :]
                        arr_up[ic, iiso, :] = shift_mll_template(v0, mll_edges, +0.002)
                        arr_dn[ic, iiso, :] = shift_mll_template(v0, mll_edges, -0.002)
                        arr_sm[ic, iiso, :] = smear_mll_template(v0, mll_edges, 0.025)
                writer.add_systematic(
                    [_to_hist(arr_up), _to_hist(arr_dn)],
                    name=f"massScale_eta{ie}",
                    process=proc,
                    channel="ch0",
                    mirror=False,
                    symmetrize="average",
                    constrained=True,
                    groups=["massScaleRes"],
                )
                writer.add_systematic(
                    _to_hist(arr_sm),
                    name=f"massRes_eta{ie}",
                    process=proc,
                    channel="ch0",
                    mirror=True,
                    constrained=True,
                    groups=["massScaleRes"],
                )

    # 5. Continuum background norm + exponential slope (+ optional curvature) per (cell, isoCat)
    bkg_step = 0.2
    for ic in range(n_cells):
        lbl = cell_meta[ic]["label"]
        for iiso, iso_lbl in enumerate(["pass", "fail"]):
            # Norm
            arr_n = bkg_base.copy()
            arr_n[ic, iiso, :] *= np.exp(bkg_step)
            writer.add_systematic(
                _to_hist(arr_n),
                name=f"bkgNorm_{lbl}_{iso_lbl}",
                process="Continuum",
                channel="ch0",
                mirror=True,
                constrained=False,
                groups=["continuumBkg"],
            )
            # Slope T1
            arr_s = bkg_base.copy()
            arr_s[ic, iiso, :] *= np.exp(bkg_step * T1_mll)
            writer.add_systematic(
                _to_hist(arr_s),
                name=f"bkgSlope_{lbl}_{iso_lbl}",
                process="Continuum",
                channel="ch0",
                mirror=True,
                constrained=False,
                groups=["continuumBkg"],
            )
            if bkg_order >= 2:
                # Weak Gaussian prior (1 sigma = exp(+-0.5 * T2), i.e. 2.7x center-to-edge)
                # leaves populated cells virtually unconstrained while keeping sparse failIso
                # corner cells well-conditioned for fast Hessian convergence.
                arr_c = bkg_base.copy()
                arr_c[ic, iiso, :] *= np.exp(0.5 * T2_mll)
                writer.add_systematic(
                    _to_hist(arr_c),
                    name=f"bkgCurv_{lbl}_{iso_lbl}",
                    process="Continuum",
                    channel="ch0",
                    mirror=True,
                    constrained=True,
                    groups=["continuumBkg"],
                )

    out_dir = os.path.dirname(os.path.abspath(out_hdf5))
    os.makedirs(out_dir, exist_ok=True)
    writer.write(
        outfolder=out_dir,
        outfilename=os.path.basename(out_hdf5),
        meta_data_dict={"mode": mode, "delta": delta},
    )


def run_rabbit_fit(
    card_hdf5,
    fit_out_dir,
    fit_out_name,
    asimov=False,
    save_hists=False,
    compute_hist_errors=False,
    extra_mappings=None,
):
    """Invoke rabbit_fit.py and parse convergence, parms, and covariance."""
    cmd = [
        "rabbit_fit.py",
        card_hdf5,
        "-o",
        fit_out_dir,
        "--outname",
        fit_out_name,
    ]
    if asimov:
        cmd += ["-t", "-1"]
    else:
        cmd += ["-t", "0", "--unblind"]
    if save_hists:
        cmd += [
            "--doImpacts",
            "--globalImpacts",
            "--computeVariations",
            "--saveHists",
            "--saveHistsPerProcess",
            "--computeHistErrors",
        ]
    elif compute_hist_errors:
        cmd += ["--computeHistErrors"]
    if extra_mappings:
        for m in extra_mappings:
            cmd += ["-m", *m]

    res = subprocess.run(cmd, capture_output=True, text=True)
    if res.returncode != 0:
        print("rabbit_fit.py STDOUT:\n", res.stdout[-3000:])
        print("rabbit_fit.py STDERR:\n", res.stderr[-3000:])
        raise RuntimeError(f"rabbit_fit.py failed with code {res.returncode}")

    fit_path = os.path.join(fit_out_dir, fit_out_name)
    fitres, meta = rabbit.io_tools.get_fitresult(
        fit_path, result="asimov" if asimov else None, meta=True
    )
    return fit_path, fitres, meta, res.stdout


def extract_fit_summary(fitres, param_names, delta):
    """Return (delta_theta, cov_theta, edmval, nll_sat, ndof)."""
    h_parms = fitres["parms"].get()
    p_labels = list(h_parms.axes["parms"])
    p_vals = h_parms.values()
    p_vars = h_parms.variances()

    h_cov = fitres["cov"].get()
    cov_full = h_cov.values()
    cov_labels = list(h_cov.axes[0])

    idxs_p = [p_labels.index(name) for name in param_names]
    idxs_c = [cov_labels.index(name) for name in param_names]

    n_hat = np.array([p_vals[i] for i in idxs_p], dtype=float)
    dtheta = delta * n_hat
    cov_theta = (delta**2) * cov_full[np.ix_(idxs_c, idxs_c)]

    edmval = float(fitres.get("edmval", np.nan))
    if np.isnan(edmval) and "diagnostics" in fitres:
        edmval = float(fitres["diagnostics"].get("edmval", np.nan))

    # Saturated goodness-of-fit
    chi2_sat = (
        2.0 * float(fitres["nllvalreduced"]) if "nllvalreduced" in fitres else np.nan
    )
    ndof = float(fitres["ndfsat"]) if "ndfsat" in fitres else np.nan

    return dtheta, cov_theta, edmval, chi2_sat, ndof


def build_cell_grid(data_h, ups_noiso, min_sig_mc=20.0, sig_means=None):
    """Extract active kinematic cells and normalized Chebyshev coordinates."""
    sig_means = sig_means or {}
    axes = data_h.axes
    # Axes are [mll, *kin_axes, isoCat]
    assert axes[0].name == "mll" and axes[-1].name == "isoCat"
    mll_axis = axes[0]
    kin_axes = list(axes[1:-1])
    kin_names = [a.name for a in kin_axes]
    kin_shapes = [a.size for a in kin_axes]

    data_v = data_h.values(flow=False)
    # Move mll to last: [*kin_shapes, 2, n_mll]
    data_v = np.moveaxis(data_v, 0, -1)

    ups_v_list = []
    ups_var_list = []
    for p in UPSILON_PROCS:
        h = ups_noiso[p]
        ups_v_list.append(np.moveaxis(h.values(flow=False), 0, -1))
        ups_var_list.append(np.moveaxis(h.variances(flow=False), 0, -1))

    # Build list of active cells (those with >= min_sig_mc total Upsilon MC)
    cell_coords = []
    cell_meta = []
    data_cells = []
    ups_cells_val = [[] for _ in UPSILON_PROCS]
    ups_cells_var = [[] for _ in UPSILON_PROCS]
    e_mc_cells = [[] for _ in UPSILON_PROCS]

    for idx in np.ndindex(*kin_shapes):
        tot_sig = sum(
            float(ups_v_list[s][idx].sum()) for s in range(len(UPSILON_PROCS))
        )
        if tot_sig < min_sig_mc:
            continue
        # Compute cell-level signal-weighted mean coordinates (or bin centers)
        lbl_parts = []
        centers = {}
        xtilde = {}
        bounds = {}
        for ia, ax in enumerate(kin_axes):
            i = idx[ia]
            lo, hi = float(ax.edges[i]), float(ax.edges[i + 1])
            cval = sig_means[ax.name][i] if ax.name in sig_means else 0.5 * (lo + hi)
            g_lo, g_hi = float(ax.edges[0]), float(ax.edges[-1])
            centers[ax.name] = cval
            bounds[ax.name] = (lo, hi)
            xtilde[ax.name] = (
                2.0 * (cval - g_lo) / (g_hi - g_lo) - 1.0 if g_hi > g_lo else 0.0
            )
            lbl_parts.append(f"{ax.name}{i}")
        cell_coords.append(idx)
        cell_meta.append(
            {
                "coord": idx,
                "label": "_".join(lbl_parts),
                "axis_names": kin_names,
                "centers": centers,
                "bounds": bounds,
                "xtilde": xtilde,
            }
        )
        data_cells.append(data_v[idx])
        for s in range(len(UPSILON_PROCS)):
            sv = ups_v_list[s][idx]
            svar = ups_var_list[s][idx]
            ups_cells_val[s].append(sv)
            ups_cells_var[s].append(svar)
            p_sum = float(sv[0].sum())
            f_sum = float(sv[1].sum())
            e_mc = p_sum / (p_sum + f_sum) if (p_sum + f_sum) > 0 else 0.9
            e_mc_cells[s].append(e_mc)

    data_arr = np.asarray(data_cells, dtype=float)  # (n_cells, 2, n_mll)
    ups_vals = np.asarray(ups_cells_val, dtype=float)  # (3, n_cells, 2, n_mll)
    ups_vars = np.asarray(ups_cells_var, dtype=float)
    e_mc_state = np.asarray(e_mc_cells, dtype=float)  # (3, n_cells)
    return (
        mll_axis,
        kin_axes,
        cell_coords,
        cell_meta,
        data_arr,
        ups_vals,
        ups_vars,
        e_mc_state,
    )


def compute_cell_results(
    mode, e_mc_state, ups_vals, B_state, theta, cov_theta, cell_meta
):
    """Evaluate fitted eps_Data, eps_MC, SF_iso, SF_antiiso and propagated uncertainties per cell."""
    n_cells = len(cell_meta)
    n_states = len(UPSILON_PROCS)
    # Yield-weighted combined Upsilon MC efficiency per cell
    w_states = ups_vals.sum(axis=(2, 3))  # (3, n_cells)
    w_tot = np.maximum(w_states.sum(axis=0), 1e-12)
    e_mc_comb = (w_states * e_mc_state).sum(axis=0) / w_tot

    rows = []
    for ic in range(n_cells):
        # Evaluate using state-0 basis (or yield-weighted average across states)
        P_s = np.array([float(B_state[s][ic] @ theta) for s in range(n_states)])
        w_p, w_f, dln_p, dln_f, eps_s = eval_eff_factors(mode, e_mc_state[:, ic], P_s)
        e_mc = float(e_mc_comb[ic])
        eps_data = float((w_states[:, ic] * eps_s).sum() / w_tot[ic])
        sf_pass = eps_data / e_mc
        sf_fail = (1.0 - eps_data) / (1.0 - e_mc)

        # Propagate covariance through d(eps_data)/d(theta)
        grad_eps = np.zeros(len(theta), dtype=float)
        for s in range(n_states):
            ws = w_states[s, ic] / w_tot[ic]
            # d(eps_s)/dP = eps_s * dln_wpass/dP
            deps_dP = eps_s[s] * dln_p[s]
            grad_eps += ws * deps_dP * B_state[s][ic]
        var_eps = float(grad_eps @ cov_theta @ grad_eps)
        err_eps = float(np.sqrt(max(var_eps, 0.0)))
        err_sf_pass = err_eps / e_mc
        err_sf_fail = err_eps / (1.0 - e_mc)

        rows.append(
            {
                "label": cell_meta[ic]["label"],
                "coord": list(cell_meta[ic]["coord"]),
                "bounds": cell_meta[ic]["bounds"],
                "centers": cell_meta[ic]["centers"],
                "eps_mc": e_mc,
                "eps_data": eps_data,
                "eps_data_err": err_eps,
                "sf_pass": sf_pass,
                "sf_pass_err": err_sf_pass,
                "sf_fail": sf_fail,
                "sf_fail_err": err_sf_fail,
                "eps_mc_per_state": [float(x) for x in e_mc_state[:, ic]],
                "eps_data_per_state": [float(x) for x in eps_s],
                "sf_pass_per_state": [float(x) for x in w_p],
                "sf_fail_per_state": [float(x) for x in w_f],
                "sig_mc_yield": float(w_tot[ic]),
            }
        )
    return rows


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("infile", help="Input histmaker HDF5 file")
    parser.add_argument("-o", "--outdir", required=True, help="Output directory")
    parser.add_argument("--tag", default="default", help="Run tag / prefix")
    parser.add_argument(
        "--mode",
        choices=["binned", "cheb_linear", "cheb_logit"],
        default="cheb_logit",
        help="Efficiency parameterization mode",
    )
    parser.add_argument(
        "--projectAxis",
        choices=["none", "eta_pt", "abseta_pt", "eta", "abseta", "pt", "dR", "compPt"],
        default="none",
        help="Fit full 3D grid ('none'), 2D ('eta_pt' or 'abseta_pt'), or a 1D projection",
    )
    parser.add_argument(
        "--mtRegion",
        choices=["all", "high", "low"],
        default="all",
        help="Transverse mass slice",
    )
    parser.add_argument("--rebinMll", type=int, default=1, help="Rebin factor for mll")
    parser.add_argument(
        "--drEdges",
        type=float,
        nargs="+",
        default=[0.0, 0.40, 0.55, 0.70, 1.00],
        help="Merged dR bin edges (must be subset of histogram dR edges)",
    )
    parser.add_argument(
        "--ptEdges",
        type=float,
        nargs="+",
        default=None,
        help="Optional merged pt bin edges",
    )
    parser.add_argument(
        "--etaMode",
        choices=["additive", "decorr"],
        default="additive",
        help="How |eta| interacts with pT and dR Chebyshev polynomials",
    )
    parser.add_argument("--ptOrder", type=int, default=2, help="Chebyshev order in pT")
    parser.add_argument("--dROrder", type=int, default=2, help="Chebyshev order in dR")
    parser.add_argument(
        "--ptDrCross",
        action="store_true",
        help="Include T_1(pT)*T_1(dR) cross term",
    )
    parser.add_argument(
        "--perStateSF",
        action="store_true",
        help="Float separate global SF offsets for Y(2S) and Y(3S) vs Y(1S)",
    )
    parser.add_argument(
        "--bkgOrder",
        type=int,
        choices=[1, 2],
        default=1,
        help="Continuum log-polynomial order (1=exp, 2=log-quadratic)",
    )
    parser.add_argument(
        "--noMassScaleRes",
        action="store_true",
        help="Disable per-|eta| mass scale and resolution morphing nuisances",
    )
    parser.add_argument(
        "--noFloatStateRatios",
        action="store_true",
        help="Fix 2S/1S and 3S/1S relative yields to unfolded nominal",
    )
    parser.add_argument(
        "--minSigMC",
        type=float,
        default=30.0,
        help="Minimum raw Upsilon MC yield to include a cell",
    )
    parser.add_argument("--maxIter", type=int, default=6, help="Max Rabbit iterations")
    parser.add_argument("--tol", type=float, default=1e-5, help="Convergence tolerance")
    parser.add_argument("--delta", type=float, default=0.05, help="Linearization step")
    parser.add_argument("--asimov", action="store_true", help="Run Asimov fit")
    parser.add_argument(
        "--injectShift",
        type=float,
        default=None,
        help="Inject constant shift in P(theta) into MC+continuum pseudodata for closure test",
    )
    parser.add_argument(
        "--noSplitConeDR",
        action="store_true",
        help="Disable dedicated inside-cone (dR <= 0.40) step offset(s)",
    )
    parser.add_argument(
        "--saveHists",
        action="store_true",
        help="Save prefit/postfit histograms on final iteration for rabbit_plot_hists.py",
    )
    args = parser.parse_args()

    os.makedirs(args.outdir, exist_ok=True)
    dr_edges = args.drEdges if args.projectAxis in ("none", "dR") else None

    data_h, ups_noiso, ups_nom, sig_means = load_prepared_hists(
        args.infile,
        project_axis=args.projectAxis,
        mt_region=args.mtRegion,
        rebin_mll=args.rebinMll,
        dr_edges=dr_edges,
        pt_edges=args.ptEdges,
        signed_eta=args.projectAxis in ("eta_pt", "eta"),
    )

    (
        mll_axis,
        kin_axes,
        cell_coords,
        cell_meta,
        data_arr,
        ups_vals,
        ups_vars,
        e_mc_state,
    ) = build_cell_grid(
        data_h, ups_noiso, min_sig_mc=args.minSigMC, sig_means=sig_means
    )

    print(
        f"[{args.tag}] mode={args.mode}, project={args.projectAxis}, mt={args.mtRegion}: "
        f"{len(cell_coords)} active cells, {mll_axis.size} mll bins"
    )

    param_names, B_state = build_basis_matrix(
        cell_coords,
        cell_meta,
        mode=args.mode,
        eta_mode=args.etaMode,
        pt_order=args.ptOrder,
        dr_order=args.dROrder,
        pt_dr_cross=args.ptDrCross,
        per_state_sf=args.perStateSF,
        split_cone_dr=not args.noSplitConeDR,
    )
    print(
        f"[{args.tag}] {len(param_names)} efficiency parameters: {param_names[:10]}..."
    )

    # Optional injected pseudodata closure test
    pseudodata_arr = None
    if args.injectShift is not None:
        pseudodata_arr = np.zeros_like(data_arr)
        mll_centers = mll_axis.centers
        for ic in range(len(cell_coords)):
            for iiso in range(2):
                bkg = make_smooth_bkg_baseline(data_arr[ic, iiso, :], mll_centers)
                pseudodata_arr[ic, iiso, :] += bkg
        for s in range(len(UPSILON_PROCS)):
            P_inj = np.full(len(cell_coords), float(args.injectShift))
            w_p, w_f, _, _, _ = eval_eff_factors(args.mode, e_mc_state[s], P_inj)
            pseudodata_arr[:, 0, :] += ups_vals[s, :, 0, :] * w_p[:, None]
            pseudodata_arr[:, 1, :] += ups_vals[s, :, 1, :] * w_f[:, None]

    theta = np.zeros(len(param_names), dtype=float)
    cov_theta = np.zeros((len(param_names), len(param_names)), dtype=float)
    edmval = np.nan
    chi2_sat = np.nan
    ndof = np.nan
    final_fit_path = None
    final_card_path = None

    for it in range(args.maxIter):
        card_path = os.path.join(args.outdir, f"card_{args.tag}_iter{it}.hdf5")
        fit_name = f"fit_{args.tag}_iter{it}.hdf5"
        write_rabbit_card(
            card_path,
            data_arr,
            ups_vals,
            ups_vars,
            e_mc_state,
            mll_axis,
            cell_coords,
            cell_meta,
            param_names,
            B_state,
            theta,
            mode=args.mode,
            delta=args.delta,
            bkg_order=args.bkgOrder,
            mass_scale_res=not args.noMassScaleRes,
            float_state_ratios=not args.noFloatStateRatios,
            pseudodata_arr=pseudodata_arr,
        )
        fit_path, fitres, meta, _ = run_rabbit_fit(
            card_path,
            args.outdir,
            fit_name,
            asimov=args.asimov,
            save_hists=False,
            compute_hist_errors=False,
        )
        dtheta, cov_theta, edmval, chi2_sat, ndof = extract_fit_summary(
            fitres, param_names, args.delta
        )
        # Dampen huge initial jumps for stability in linear mode
        step_scale = 1.0
        max_step = float(np.max(np.abs(dtheta)))
        if args.mode == "cheb_linear" and max_step > 0.15:
            step_scale = 0.15 / max_step
        elif args.mode in ("cheb_logit", "binned") and max_step > 1.5:
            step_scale = 1.5 / max_step
        theta = theta + step_scale * dtheta
        print(
            f"  iter {it}: max|dtheta|={max_step:.3e} (scale={step_scale:.2f}), "
            f"edmval={edmval:.3e}, 2*dNLL={chi2_sat:.1f}/{ndof}"
        )
        final_fit_path = fit_path
        final_card_path = card_path
        if max_step < args.tol:
            break

    # Final pass at converged theta with --saveHists --computeHistErrors & Project mapping
    if args.saveHists:
        card_path = os.path.join(args.outdir, f"card_{args.tag}_final.hdf5")
        fit_name = f"fit_{args.tag}_final.hdf5"
        write_rabbit_card(
            card_path,
            data_arr,
            ups_vals,
            ups_vars,
            e_mc_state,
            mll_axis,
            cell_coords,
            cell_meta,
            param_names,
            B_state,
            theta,
            mode=args.mode,
            delta=args.delta,
            bkg_order=args.bkgOrder,
            mass_scale_res=not args.noMassScaleRes,
            float_state_ratios=not args.noFloatStateRatios,
            pseudodata_arr=pseudodata_arr,
        )
        extra_mappings = [
            ["Project", "ch0", "isoCat", "mll"],
        ]
        fit_path, fitres, meta, _ = run_rabbit_fit(
            card_path,
            args.outdir,
            fit_name,
            asimov=args.asimov,
            save_hists=True,
            compute_hist_errors=True,
            extra_mappings=extra_mappings,
        )
        dtheta, cov_theta, edmval, chi2_sat, ndof = extract_fit_summary(
            fitres, param_names, args.delta
        )
        theta = theta + dtheta
        final_fit_path = fit_path
        final_card_path = card_path
        print(
            f"  FINAL: max|dtheta|={np.max(np.abs(dtheta)):.3e}, "
            f"edmval={edmval:.3e}, 2*dNLL={chi2_sat:.1f}/{ndof}"
        )

    # Extract fitted nuisance summary (including mass scale/res and 2S/3S ratios)
    fitres_final = rabbit.io_tools.get_fitresult(
        final_fit_path, result="asimov" if args.asimov else None
    )
    h_parms = fitres_final["parms"].get()
    all_parms = {
        str(k): (
            float(h_parms.values()[i]),
            float(np.sqrt(max(h_parms.variances()[i], 0.0))),
        )
        for i, k in enumerate(h_parms.axes["parms"])
    }

    cell_rows = compute_cell_results(
        args.mode, e_mc_state, ups_vals, B_state, theta, cov_theta, cell_meta
    )

    # Global yield-weighted averages
    w_sig = np.array([r["sig_mc_yield"] for r in cell_rows])
    w_sig /= w_sig.sum()
    avg_emc = float(np.sum(w_sig * np.array([r["eps_mc"] for r in cell_rows])))
    avg_edata = float(np.sum(w_sig * np.array([r["eps_data"] for r in cell_rows])))
    print(
        f"[{args.tag}] Yield-weighted avg: eps_MC={avg_emc:.4f}, eps_Data={avg_edata:.4f}, "
        f"SF_iso={avg_edata/avg_emc:.4f}, SF_antiiso={(1-avg_edata)/(1-avg_emc):.4f}"
    )

    summary = {
        "tag": args.tag,
        "mode": args.mode,
        "projectAxis": args.projectAxis,
        "mtRegion": args.mtRegion,
        "etaMode": args.etaMode,
        "ptOrder": args.ptOrder,
        "dROrder": args.dROrder,
        "ptDrCross": args.ptDrCross,
        "bkgOrder": args.bkgOrder,
        "perStateSF": args.perStateSF,
        "splitConeDR": not args.noSplitConeDR,
        "drEdges": dr_edges,
        "param_names": param_names,
        "theta": [float(x) for x in theta],
        "theta_err": [
            float(np.sqrt(max(cov_theta[i, i], 0.0))) for i in range(len(theta))
        ],
        "cov_theta": cov_theta.tolist(),
        "edmval": float(edmval),
        "chi2_sat": float(chi2_sat),
        "ndof": float(ndof),
        "avg_eps_mc": avg_emc,
        "avg_eps_data": avg_edata,
        "avg_sf_pass": avg_edata / avg_emc,
        "avg_sf_fail": (1.0 - avg_edata) / (1.0 - avg_emc),
        "final_fit_path": final_fit_path,
        "final_card_path": final_card_path,
        "extra_parms": {
            k: v
            for k, v in all_parms.items()
            if k.startswith(("massScale", "massRes", "ratio_", "effIso_delta_"))
        },
        "cells": cell_rows,
    }

    # Retain the Chebyshev domain even when the signal cut drops edge bins.
    for axis in kin_axes:
        if axis.name == "pt":
            summary["ptRange"] = [float(axis.edges[0]), float(axis.edges[-1])]

    out_json = os.path.join(args.outdir, f"summary_{args.tag}.json")
    with open(out_json, "w") as f:
        json.dump(summary, f, indent=2)
    print(f"Wrote summary -> {out_json}")

    # Also save compact pkl.lz4 with boost axes + SF arrays for downstream reweighting
    out_pkl = os.path.join(args.outdir, f"sf_{args.tag}.pkl.lz4")
    with lz4.frame.open(out_pkl, "wb") as f:
        pickle.dump(
            {
                "summary": summary,
                "kin_axes": kin_axes,
                "cell_coords": cell_coords,
                "cell_meta": cell_meta,
                "theta": theta,
                "cov_theta": cov_theta,
                "B_state": B_state,
            },
            f,
        )
    print(f"Wrote SF bundle -> {out_pkl}")


if __name__ == "__main__":
    main()
