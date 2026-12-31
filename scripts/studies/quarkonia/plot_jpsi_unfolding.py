"""Plot unfolded pre-FSR J/psi cross sections, angular coefficients, polarization parameters,
and postfit mass/kinematic projections from a Rabbit masked unfolding fit.

Saves PDF + PNG + .log per figure following cms-plots conventions.
"""

import argparse
import json
import os
from pathlib import Path

import h5py
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.ticker import NullLocator
import mplhep as hep
import numpy as np

from rabbit import io_tools
from wums import output_tools, plot_tools

hep.style.use(hep.style.ROOT)

REPO = str(Path(__file__).resolve().parents[3])
DEFAULT_OUTDIR = os.path.expanduser("~/public_html/CMS/Unfolding/261210_jpsi")


def extract_masked_result(fitresult_path, result_name=None):
    fitresult, _ = io_tools.get_fitresult(str(fitresult_path), result=result_name, meta=True)
    # Locate the Select mapping containing JPsi_masked
    mappings = fitresult["mappings"]
    sel_key = None
    for k in mappings.keys():
        if "JPsi_masked" in mappings[k].get("channels", {}):
            sel_key = k
            break
    if sel_key is None:
        raise KeyError(f"Could not find JPsi_masked in mappings: {list(mappings.keys())}")
    ch = mappings[sel_key]["channels"]["JPsi_masked"]
    h_post = ch["hist_postfit_inclusive"].get()
    h_pre = ch["hist_prefit_inclusive"].get()
    cov = None
    for ck in ("hist_postfit_inclusive_cov", "cov_postfit_inclusive"):
        if ck in ch:
            cov = ch[ck].get().values()
            break
    if cov is None and "hist_postfit_inclusive_cov" in mappings[sel_key]:
        cov = mappings[sel_key]["hist_postfit_inclusive_cov"].get().values()
    return fitresult, h_post, h_pre, cov


def propagate_polarizations(H, cov):
    """Compute (A0, A1, A2) and (lambda_theta, lambda_phi, lambda_thetaphi) with 1st-order covariance.

    H has shape (npt, ny, 4) for (H_UL, H_0, H_1, H_2).
    cov has shape (npt*ny*4, npt*ny*4) or None (falls back to diagonal errors).
    """
    npt, ny, _ = H.shape
    A = np.zeros((npt, ny, 3))
    A_err = np.zeros((npt, ny, 3))
    lam = np.zeros((npt, ny, 3))
    lam_err = np.zeros((npt, ny, 3))

    for i in range(npt):
        for j in range(ny):
            h = H[i, j]
            h_ul, h0, h1, h2 = h
            idx0 = (i * ny + j) * 4
            c4 = cov[idx0 : idx0 + 4, idx0 : idx0 + 4]

            # A_k = H_k / H_UL
            A[i, j] = [h0 / h_ul, h1 / h_ul, h2 / h_ul]
            JA = np.array([
                [-h0 / h_ul**2, 1.0 / h_ul, 0.0, 0.0],
                [-h1 / h_ul**2, 0.0, 1.0 / h_ul, 0.0],
                [-h2 / h_ul**2, 0.0, 0.0, 1.0 / h_ul],
            ])
            A_err[i, j] = np.sqrt(np.maximum(np.diag(JA @ c4 @ JA.T), 0.0))

            # BPH-11-023:
            # denom = 2*H_UL + H_0
            # l_th  = (2*H_UL - 3*H_0) / denom
            # l_ph  = H_2 / denom
            # l_tp  = 2*H_1 / denom
            D = 2.0 * h_ul + h0
            lam[i, j] = [(2.0 * h_ul - 3.0 * h0) / D, h2 / D, 2.0 * h1 / D]
            JL = np.array([
                [(2.0 * D - 2.0 * (2.0 * h_ul - 3.0 * h0)) / D**2,
                 (-3.0 * D - (2.0 * h_ul - 3.0 * h0)) / D**2, 0.0, 0.0],
                [-2.0 * h2 / D**2, -h2 / D**2, 0.0, 1.0 / D],
                [-4.0 * h1 / D**2, -2.0 * h1 / D**2, 2.0 / D, 0.0],
            ])
            lam_err[i, j] = np.sqrt(np.maximum(np.diag(JL @ c4 @ JL.T), 0.0))
    return A, A_err, lam, lam_err


def save_fig(fig, outdir, name, args):
    plot_tools.save_pdf_and_png(str(outdir), name, fig=fig)
    log_args = argparse.Namespace(**{k: str(v) if isinstance(v, Path) else v for k, v in vars(args).items()})
    output_tools.write_logfile(str(outdir), name, args=log_args, wd=REPO)
    plt.close(fig)


def plot_xsec_by_y(H, H_err, ref_ul, pt_edges, y_edges, outdir, args, lumi_fb):
    npt, ny, _ = H.shape
    # Display finite bin edges (last bin open-ended: show [55, 80] with arrow/label)
    disp_pt = pt_edges.copy()
    if not np.isfinite(disp_pt[-1]):
        disp_pt[-1] = disp_pt[-2] + 25.0
    widths_pt = np.diff(disp_pt)
    widths_y = np.diff(y_edges)
    centers = 0.5 * (disp_pt[:-1] + disp_pt[1:])
    xerr = 0.5 * widths_pt

    for iy in range(ny):
        yl, yh = y_edges[iy], y_edges[iy + 1]
        dy = widths_y[iy]
        # Convert integrated pb per bin to d^2sigma/(dpT d|Y|) [pb/GeV] (note last bin is integrated/25 GeV display width)
        sig = H[:, iy, 0] / (widths_pt * dy)
        err = H_err[:, iy, 0] / (widths_pt * dy)
        mc = ref_ul[:, iy] / (widths_pt * dy)

        fig, (ax, rax) = plt.subplots(
            2, 1, figsize=(8, 7), gridspec_kw={"height_ratios": [3, 1], "hspace": 0.06}, sharex=True
        )
        ax.stairs(mc, disp_pt, color="tab:blue", lw=2.0, label="Pythia8 CP5 (prompt MC)")
        ax.errorbar(
            centers, sig, yerr=err, xerr=xerr, fmt="ko", ms=5, lw=1.5,
            label=r"Data unfolded ($|d_{xy}^{\mathrm{BS}}| < 0.05$ cm)"
        )
        ax.set_yscale("log")
        ax.set_ylabel(r"$d^2(\sigma \times \mathcal{B}) / (dp_T\, d|Y|)$ [pb / GeV]")
        ax.legend(loc="upper right", frameon=False)
        hep.cms.label("Preliminary", data=True, lumi=round(lumi_fb, 1), com=13, ax=ax)
        ax.text(
            0.05, 0.12,
            rf"${yl:.1f} \leq |Y(J/\psi)| < {yh:.1f}$" + "\n(last bin: $p_T \\geq " + f"{pt_edges[-2]:g}$ GeV)",
            transform=ax.transAxes, fontsize=13,
        )

        ratio = sig / np.where(mc > 0, mc, 1.0)
        rerr = err / np.where(mc > 0, mc, 1.0)
        rax.axhline(1.0, color="gray", ls="--", lw=1.0)
        rax.errorbar(centers, ratio, yerr=rerr, xerr=xerr, fmt="ko", ms=5, lw=1.5)
        rax.set_xlabel(r"Pre-FSR $p_T(J/\psi)$ [GeV]")
        rax.set_ylabel("Data / MC")
        rax.set_ylim(0.0, max(2.2, float(np.max(ratio + rerr) * 1.15)))
        rax.set_xlim(disp_pt[0], disp_pt[-1])

        save_fig(fig, outdir, f"jpsi_sigmaUL_absy_{yl:.1f}_{yh:.1f}".replace(".", "p"), args)


def plot_angular_and_lambda(A, A_err, lam, lam_err, pt_edges, y_edges, outdir, args, lumi_fb):
    npt, ny, _ = A.shape
    disp_pt = pt_edges.copy()
    if not np.isfinite(disp_pt[-1]):
        disp_pt[-1] = disp_pt[-2] + 25.0
    centers = 0.5 * (disp_pt[:-1] + disp_pt[1:])
    xerr = 0.5 * np.diff(disp_pt)
    colors = ["tab:blue", "tab:orange", "tab:green", "tab:red"]

    # Plot A0, A1, A2 (one plot per coefficient, overlaid rapidity bins)
    for k, (cname, ref_val, ylim) in enumerate([
        ("A0", 2.0 / 3.0, (-0.2, 1.6)),
        ("A1", 0.0, (-0.8, 0.8)),
        ("A2", 0.0, (-0.8, 0.8)),
    ]):
        fig, ax = plt.subplots(figsize=(8, 6))
        ax.axhline(ref_val, color="gray", ls="--", lw=1.2, label=f"Isotropic ({ref_val:.2f})")
        for iy in range(ny):
            yl, yh = y_edges[iy], y_edges[iy + 1]
            offset = (iy - 0.5 * (ny - 1)) * 0.45
            ax.errorbar(
                centers + offset, A[:, iy, k], yerr=A_err[:, iy, k],
                fmt="o", ms=5, lw=1.5, color=colors[iy % len(colors)],
                label=rf"${yl:.1f} \leq |Y| < {yh:.1f}$",
            )
        ax.set_xlabel(r"Pre-FSR $p_T(J/\psi)$ [GeV]")
        ax.set_ylabel(rf"$A_{k} = H_{k} / H_{{UL}}$ (Collins-Soper)")
        ax.set_ylim(*ylim)
        ax.set_xlim(disp_pt[0], disp_pt[-1])
        ax.legend(ncol=2, frameon=False)
        hep.cms.label("Preliminary", data=True, lumi=round(lumi_fb, 1), com=13, ax=ax)
        save_fig(fig, outdir, f"jpsi_{cname}", args)

    # Plot lambda_theta, lambda_phi, lambda_thetaphi
    for k, (lname, tex, ylim) in enumerate([
        ("lambda_theta", r"$\lambda_\theta$", (-1.2, 1.2)),
        ("lambda_phi", r"$\lambda_\phi$", (-0.6, 0.6)),
        ("lambda_thetaphi", r"$\lambda_{\theta\phi}$", (-0.6, 0.6)),
    ]):
        fig, ax = plt.subplots(figsize=(8, 6))
        ax.axhline(0.0, color="gray", ls="--", lw=1.2, label="Unpolarized (0)")
        for iy in range(ny):
            yl, yh = y_edges[iy], y_edges[iy + 1]
            offset = (iy - 0.5 * (ny - 1)) * 0.45
            ax.errorbar(
                centers + offset, lam[:, iy, k], yerr=lam_err[:, iy, k],
                fmt="o", ms=5, lw=1.5, color=colors[iy % len(colors)],
                label=rf"${yl:.1f} \leq |Y| < {yh:.1f}$",
            )
        ax.set_xlabel(r"Pre-FSR $p_T(J/\psi)$ [GeV]")
        ax.set_ylabel(rf"{tex} (Collins-Soper)")
        ax.set_ylim(*ylim)
        ax.set_xlim(disp_pt[0], disp_pt[-1])
        ax.legend(ncol=2, frameon=False)
        hep.cms.label("Preliminary", data=True, lumi=round(lumi_fb, 1), com=13, ax=ax)
        save_fig(fig, outdir, f"jpsi_{lname}", args)


def plot_mass_postfit(fitresult, det_mass, y_edges, outdir, args, lumi_fb):
    """Plot postfit mass projections (inclusive and per |Y|) with exact correlated uncertainties."""
    mappings = fitresult["mappings"]

    def make_mass_plot(h_d, h_p, h_t, title_txt, fname):
        d = h_d.values()
        d_err = np.sqrt(np.maximum(d, 0.0))
        tot = h_t.values()
        tot_err = np.sqrt(np.maximum(h_t.variances(), 0.0))
        procs = list(h_p.axes["processes"])
        centers = 0.5 * (det_mass[:-1] + det_mass[1:])
        widths = np.diff(det_mass)

        fig, (ax, rax) = plt.subplots(
            2, 1, figsize=(8, 7), gridspec_kw={"height_ratios": [3, 1], "hspace": 0.06}, sharex=True
        )
        stack_order = [p for p in ("DY2to10", "HFBackground", "JPsiFeedIn", "JPsi") if p in procs]
        colors = {"DY2to10": "#2ca02c", "HFBackground": "#ff7f0e", "JPsiFeedIn": "#9467bd", "JPsi": "#1f77b4"}
        labels = {"DY2to10": "DY (2-10 GeV)", "HFBackground": "HF/comb. exp. bkg", "JPsiFeedIn": r"$J/\psi$ feed-in", "JPsi": r"$J/\psi \to \mu\mu$"}
        bottom = np.zeros_like(tot)
        for p in stack_order:
            vals = h_p[{"processes": p}].values()
            ax.bar(centers, vals / widths, width=widths, bottom=bottom / widths,
                   color=colors[p], alpha=0.85, label=labels[p], edgecolor="none")
            bottom = bottom + vals
        ax.errorbar(centers, d / widths, yerr=d_err / widths, fmt="ko", ms=4, lw=1.3, label="Data")
        ax.set_yscale("log")
        ax.set_ylabel("Events / GeV")
        ax.legend(loc="upper right", frameon=False, fontsize=11)
        ax.text(0.05, 0.85, title_txt, transform=ax.transAxes, fontsize=13)
        hep.cms.label("Preliminary", data=True, lumi=round(lumi_fb, 1), com=13, ax=ax)

        ratio = d / np.where(tot > 0, tot, 1.0)
        rerr = d_err / np.where(tot > 0, tot, 1.0)
        merr = tot_err / np.where(tot > 0, tot, 1.0)
        rax.axhline(1.0, color="gray", ls="--", lw=1.0)
        rax.fill_between(det_mass, np.r_[1 - merr, 1 - merr[-1]], np.r_[1 + merr, 1 + merr[-1]],
                         step="post", color="gray", alpha=0.3, label="Model unc.")
        rax.errorbar(centers, ratio, yerr=rerr, fmt="ko", ms=4, lw=1.3)
        rax.set_xlabel(r"$m(\mu^+\mu^-)$ [GeV]")
        rax.set_ylabel("Data / Pred")
        max_dev = max(0.05, float(np.max(np.abs(ratio - 1.0) + rerr)) * 1.2)
        ylim_half = min(max(0.15, max_dev), 0.5)
        rax.set_ylim(1.0 - ylim_half, 1.0 + ylim_half)
        rax.set_xlim(det_mass[0], det_mass[-1])
        save_fig(fig, outdir, fname, args)

    def _get_ch(key):
        if key in mappings and "jpsi" in mappings[key].get("channels", {}):
            ch = mappings[key]["channels"]["jpsi"]
            if "hist_postfit" in ch and "hist_data_obs" in ch:
                return ch
        return None

    ch_mass = _get_ch("Project jpsi mass")
    if ch_mass is not None:
        make_mass_plot(
            ch_mass["hist_data_obs"].get(),
            ch_mass["hist_postfit"].get(),
            ch_mass["hist_postfit_inclusive"].get(),
            r"Inclusive $p_T \geq 20$ GeV, $|Y| < 2.4$",
            "jpsi_postfit_mass_inclusive",
        )

    ch_ymass = _get_ch("Project jpsi absy mass")
    if ch_ymass is not None:
        h_d = ch_ymass["hist_data_obs"].get()
        h_p = ch_ymass["hist_postfit"].get()
        h_t = ch_ymass["hist_postfit_inclusive"].get()
        for iy in range(len(y_edges) - 1):
            yl, yh = y_edges[iy], y_edges[iy + 1]
            make_mass_plot(
                h_d[{"absy": iy}],
                h_p[{"absy": iy}],
                h_t[{"absy": iy}],
                rf"$p_T \geq 20$ GeV, ${yl:.1f} \leq |Y| < {yh:.1f}$",
                f"jpsi_postfit_mass_absy_{yl:.1f}_{yh:.1f}".replace(".", "p"),
            )

    # Also plot postfit detector pT and angle projections if present
    for axis_name, xlabel, logy, fname in (
        ("pt", r"Reco $p_T(\mu^+\mu^-)$ [GeV]", True, "jpsi_postfit_reco_pt"),
        ("angle", r"Angular bin ($4 \cos\theta^* \times 4 |\phi^*|/\pi$)", False, "jpsi_postfit_reco_angle"),
    ):
        ch_a = _get_ch(f"Project jpsi {axis_name}")
        if ch_a is None:
            continue
        h_d = ch_a["hist_data_obs"].get()
        h_p = ch_a["hist_postfit"].get()
        h_t = ch_a["hist_postfit_inclusive"].get()
        d = h_d.values()
        d_err = np.sqrt(np.maximum(d, 0.0))
        tot = h_t.values()
        tot_err = np.sqrt(np.maximum(h_t.variances(), 0.0))
        edges = h_d.axes[0].edges
        centers = 0.5 * (edges[:-1] + edges[1:])
        widths = np.diff(edges)
        procs = list(h_p.axes["processes"])
        stack_order = [p for p in ("DY2to10", "HFBackground", "JPsiFeedIn", "JPsi") if p in procs]
        colors = {"DY2to10": "#2ca02c", "HFBackground": "#ff7f0e", "JPsiFeedIn": "#9467bd", "JPsi": "#1f77b4"}
        labels = {"DY2to10": "DY (2-10 GeV)", "HFBackground": "HF/comb. exp. bkg", "JPsiFeedIn": r"$J/\psi$ feed-in", "JPsi": r"$J/\psi \to \mu\mu$"}

        fig, (ax, rax) = plt.subplots(
            2, 1, figsize=(8, 7), gridspec_kw={"height_ratios": [3, 1], "hspace": 0.06}, sharex=True
        )
        bottom = np.zeros_like(tot)
        scale_w = widths if axis_name == "pt" else np.ones_like(widths)
        for p in stack_order:
            vals = h_p[{"processes": p}].values()
            ax.bar(centers, vals / scale_w, width=widths, bottom=bottom / scale_w,
                   color=colors[p], alpha=0.85, label=labels[p], edgecolor="none")
            bottom = bottom + vals
        ax.errorbar(centers, d / scale_w, yerr=d_err / scale_w, fmt="ko", ms=4, lw=1.3, label="Data")
        if logy:
            ax.set_yscale("log")
            ax.set_ylabel("Events / GeV")
        else:
            ax.set_ylabel("Events / bin")
            ax.set_ylim(0.0, float(np.max(np.maximum(d, tot))) * 1.32)
        ax.legend(loc="upper right", frameon=False, fontsize=11)
        hep.cms.label("Preliminary", data=True, lumi=round(lumi_fb, 1), com=13, ax=ax)

        ratio = d / np.where(tot > 0, tot, 1.0)
        rerr = d_err / np.where(tot > 0, tot, 1.0)
        merr = tot_err / np.where(tot > 0, tot, 1.0)
        rax.axhline(1.0, color="gray", ls="--", lw=1.0)
        rax.fill_between(edges, np.r_[1 - merr, 1 - merr[-1]], np.r_[1 + merr, 1 + merr[-1]],
                         step="post", color="gray", alpha=0.3)
        rax.errorbar(centers, ratio, yerr=rerr, fmt="ko", ms=4, lw=1.3)
        rax.set_xlabel(xlabel)
        rax.set_ylabel("Data / Pred")
        max_dev = max(0.05, float(np.max(np.abs(ratio - 1.0) + rerr)) * 1.2)
        ylim_half = min(max(0.10, max_dev), 0.5)
        rax.set_ylim(1.0 - ylim_half, 1.0 + ylim_half)
        rax.set_xlim(edges[0], edges[-1])
        save_fig(fig, outdir, fname, args)


def plot_correlation_matrix(cov, outdir, args, lumi_fb):
    std = np.sqrt(np.maximum(np.diag(cov), 1e-30))
    corr = cov / np.outer(std, std)
    fig, ax = plt.subplots(figsize=(10.5, 8.5))
    im = ax.imshow(corr, vmin=-1.0, vmax=1.0, cmap="RdBu_r", origin="lower", aspect="auto")
    ax.xaxis.set_minor_locator(NullLocator())
    ax.yaxis.set_minor_locator(NullLocator())
    ax.set_xlabel("Unfolded $(p_T, |Y|, H_k)$ index")
    ax.set_ylabel("Unfolded $(p_T, |Y|, H_k)$ index")
    cb = fig.colorbar(im, ax=ax)
    cb.set_label("Correlation")
    hep.cms.label("Preliminary", data=True, lumi=round(lumi_fb, 1), com=13, fontsize=20, ax=ax)
    save_fig(fig, outdir, "jpsi_unfolded_correlation", args)


def main():
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("directory", type=Path, help="Fit directory containing jpsi_masked.hdf5 and fitresults_observed.hdf5")
    p.add_argument("--fitresult", type=Path, default=None)
    p.add_argument("--outdir", type=Path, default=Path(DEFAULT_OUTDIR))
    args = p.parse_args()

    fitresult_path = args.fitresult or (args.directory / "fitresults_observed.hdf5")
    args.outdir.mkdir(parents=True, exist_ok=True)

    with h5py.File(args.directory / "jpsi_masked.hdf5") as card:
        pt_edges = card["jpsi/gen_pt_edges"][:]
        y_edges = card["jpsi/gen_absy_edges"][:]
        det_mass = card["jpsi/det_mass_edges"][:]
        ref_pb = card["jpsi/reference_pb"][:]
        lumi_fb = float(card["jpsi"].attrs["luminosity_pb_inverse"]) / 1000.0

    fitresult, h_post, h_pre, cov = extract_masked_result(fitresult_path)
    H = h_post.values()
    H_err = np.sqrt(np.maximum(h_post.variances(), 0.0))
    if cov is None:
        cov = np.diag(h_post.variances().ravel())

    A, A_err, lam, lam_err = propagate_polarizations(H, cov)

    plot_xsec_by_y(H, H_err, ref_pb[..., 0], pt_edges, y_edges, args.outdir, args, lumi_fb)
    plot_angular_and_lambda(A, A_err, lam, lam_err, pt_edges, y_edges, args.outdir, args, lumi_fb)
    plot_mass_postfit(fitresult, det_mass, y_edges, args.outdir, args, lumi_fb)
    plot_correlation_matrix(cov, args.outdir, args, lumi_fb)

    # Save numerical summary JSON
    summary = dict(
        luminosity_fb=lumi_fb,
        gen_pt_edges=[float(x) if np.isfinite(x) else None for x in pt_edges],
        gen_absy_edges=y_edges.tolist(),
        H_pb=H.tolist(),
        H_err_pb=H_err.tolist(),
        ref_UL_pb=ref_pb[..., 0].tolist(),
        A0_A1_A2=A.tolist(),
        A0_A1_A2_err=A_err.tolist(),
        lambda_th_ph_tp=lam.tolist(),
        lambda_th_ph_tp_err=lam_err.tolist(),
    )
    (args.outdir / "jpsi_unfolded_summary.json").write_text(json.dumps(summary, indent=2) + "\n")
    print(f"Plots and summary written to {args.outdir}", flush=True)


if __name__ == "__main__":
    main()
