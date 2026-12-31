"""Plot pre-FSR J/psi cross sections, coefficients, polarization
and postfit mass/kinematic projections from a Rabbit masked unfolding fit.

The rates are integrated over each pT and absolute rapidity bin.
"""

import argparse
import json
import sys
from pathlib import Path

import h5py
import hist
import matplotlib.pyplot as plt
import mplhep as hep
import numpy as np
from matplotlib.ticker import NullLocator

from rabbit import io_tools
from rabbit.covariance_plot import draw_matrix
from wums import output_tools, plot_tools

hep.style.use(hep.style.ROOT)

REPO = str(Path(__file__).resolve().parents[3])


def extract_masked_result(src):
    if "results" not in src:
        raise ValueError("An observed data fit is required")
    fitresult = io_tools.get_fitresult(src)
    mapping = fitresult["mappings"]["Select"]
    ch = mapping["channels"]["JPsi_masked"]
    h_post = ch["hist_postfit_inclusive"].get()
    h_pre = ch["hist_prefit_inclusive"].get()
    if (
        h_post.axes.name != ("ptVGen", "absYVGen", "helicitySig")
        or h_post.axes != h_pre.axes
    ):
        raise ValueError(
            f"Unexpected masked axes {h_post.axes.name}, {h_pre.axes.name}"
        )
    np.testing.assert_array_equal(list(h_post.axes["helicitySig"]), [-1, 0, 1, 2])
    if (
        "hist_postfit_inclusive_cov" not in mapping
        or h_post.storage_type != hist.storage.Weight
    ):
        raise ValueError(
            "Polarization errors require --computeHistCov and --computeHistErrors"
        )
    cov = mapping["hist_postfit_inclusive_cov"].get().values()
    n = h_post.values().size
    if cov.shape != (n, n) or not np.isfinite(cov).all():
        raise ValueError(f"Expected a finite {n} by {n} masked covariance")
    np.testing.assert_allclose(
        np.diag(cov), h_post.variances().ravel(), rtol=1e-8, atol=1e-12
    )
    np.linalg.cholesky(cov)
    return fitresult, h_post, h_pre, cov


def propagate_polarizations(H, cov):
    """Compute A_i and polarization parameters with first-order errors.

    H has shape (npt, ny, 4) for (H_UL, H_0, H_1, H_2).
    cov has shape (npt*ny*4, npt*ny*4).
    """
    if H.ndim != 3 or H.shape[-1] != 4 or cov.shape != (H.size, H.size):
        raise ValueError(
            f"Incompatible helicity and covariance shapes {H.shape}, {cov.shape}"
        )
    if not np.isfinite(H).all() or not np.isfinite(cov).all():
        raise ValueError("Nonfinite helicity or covariance")
    if np.any(H[..., 0] == 0) or np.any(2 * H[..., 0] + H[..., 1] == 0):
        raise ValueError(
            "Undefined angular coefficient or polarization at zero denominator"
        )
    np.testing.assert_allclose(cov, cov.T, rtol=2e-7, atol=1e-9)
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
            cell = slice(idx0, idx0 + 4)
            c4 = cov[cell, cell]

            # A_k = H_k / H_UL
            A[i, j] = [h0 / h_ul, h1 / h_ul, h2 / h_ul]
            JA = np.array(
                [
                    [-h0 / h_ul**2, 1.0 / h_ul, 0.0, 0.0],
                    [-h1 / h_ul**2, 0.0, 1.0 / h_ul, 0.0],
                    [-h2 / h_ul**2, 0.0, 0.0, 1.0 / h_ul],
                ]
            )
            A_err[i, j] = np.sqrt(np.maximum(np.diag(JA @ c4 @ JA.T), 0.0))

            # BPH-11-023:
            # denom = 2*H_UL + H_0
            # l_th  = (2*H_UL - 3*H_0) / denom
            # l_ph  = H_2 / denom
            # l_tp  = 2*H_1 / denom
            D = 2.0 * h_ul + h0
            lam[i, j] = [(2.0 * h_ul - 3.0 * h0) / D, h2 / D, 2.0 * h1 / D]
            JL = np.array(
                [
                    [
                        (2.0 * D - 2.0 * (2.0 * h_ul - 3.0 * h0)) / D**2,
                        (-3.0 * D - (2.0 * h_ul - 3.0 * h0)) / D**2,
                        0.0,
                        0.0,
                    ],
                    [-2.0 * h2 / D**2, -h2 / D**2, 0.0, 1.0 / D],
                    [-4.0 * h1 / D**2, -2.0 * h1 / D**2, 2.0 / D, 0.0],
                ]
            )
            lam_err[i, j] = np.sqrt(np.maximum(np.diag(JL @ c4 @ JL.T), 0.0))
    return A, A_err, lam, lam_err


def save_fig(fig, outdir, name, args):
    plot_tools.save_pdf_and_png(str(outdir), name, fig=fig)
    log_args = argparse.Namespace(
        **{k: str(v) if isinstance(v, Path) else v for k, v in vars(args).items()}
    )
    output_tools.write_logfile(str(outdir), name, args=log_args, wd=REPO)
    plt.close(fig)


def set_pt_bins(ax, edges, label):
    """Open bins have integrated values, so use equal-width slots for the whole axis."""
    ticks = [
        f"{lo:g}–{hi:g}" if np.isfinite(hi) else f"≥{lo:g}"
        for lo, hi in zip(edges[:-1], edges[1:])
    ]
    ax.set_xticks(np.arange(len(ticks)) + 0.5, labels=ticks, rotation=45, fontsize=12)
    ax.xaxis.set_minor_locator(NullLocator())
    ax.set_xlim(0, len(ticks))
    ax.set_xlabel(label, fontsize=16)


def pt_hist(h):
    n = h.axes[0].size
    out = hist.Hist(
        hist.axis.Regular(n, 0, n, name=h.axes[0].name), storage=hist.storage.Weight()
    )
    out.values()[:] = h.values()
    out.variances()[:] = h.variances() if h.variances() is not None else h.values()
    return out


def plot_xsec_by_y(h_post, h_pre, pt_edges, y_edges, outdir, args, lumi_fb):
    import rabbit_plot_hists

    options = rabbit_plot_hists.make_parser().parse_args(
        [
            str(args.fitresult),
            "--unfoldedXsec",
            "--dataName",
            "Unfolded data",
            "--noLowerPanel",
            "--noBinWidthNorm",
        ]
    )
    for iy, (yl, yh) in enumerate(zip(y_edges[:-1], y_edges[1:])):
        selection = {"absYVGen": iy, "helicitySig": 0}
        data, model = (pt_hist(h[selection]) for h in (h_post, h_pre))
        sig = data.values()
        err = np.sqrt(data.variances())
        mc = model.values()
        if not np.all(mc > 0):
            raise ValueError("Expected a positive reference cross section in every bin")
        fig, (ax, rax) = plt.subplots(
            2,
            1,
            figsize=(9, 8),
            gridspec_kw={"height_ratios": [3, 1], "hspace": 0.06},
            sharex=True,
        )
        rabbit_plot_hists.make_plot(
            h_data=data,
            h_inclusive=model,
            h_stack=[],
            axes=model.axes,
            outdir=None,
            config=None,
            colors=[],
            labels=[],
            args=options,
            binwnorm=None,
            counts=False,
            panel_axis=ax,
        )
        ax.set_xlabel("")
        if np.all(sig > err):
            ax.set_yscale("log")
        else:
            ax.set_yscale("symlog", linthresh=np.min(mc))
        ax.set_ylabel(
            r"$\sigma_{\mathrm{UL}}\,\mathcal{B}_{\mu\mu}$ [pb / bin]", fontsize=17
        )
        ax.legend(loc="upper right", frameon=False, fontsize=14)
        hep.cms.label(
            "Work in progress",
            data=True,
            lumi=round(lumi_fb, 1),
            com=13,
            fontsize=17,
            ax=ax,
        )
        ax.text(
            0.05,
            0.12,
            rf"$ {yl:g} \leq |Y(J/\psi)| < {yh:g}$",
            transform=ax.transAxes,
            fontsize=14,
        )
        rax.axhline(1.0, color="gray", ls="--", lw=1.0)
        rax.errorbar(
            data.axes[0].centers,
            sig / mc,
            yerr=err / mc,
            xerr=0.5,
            fmt="ko",
            ms=5,
            lw=1.5,
        )
        set_pt_bins(rax, pt_edges, r"Pre-FSR $p_T(J/\psi)$ bin [GeV]")
        rax.set_ylabel("Data / Prefit", fontsize=15)
        save_fig(fig, outdir, f"jpsi_sigmaUL_absy_{yl}_{yh}".replace(".", "p"), args)


def plot_angular_and_lambda(
    A, A_err, lam, lam_err, pt_edges, y_edges, outdir, args, lumi_fb
):
    npt, ny, _ = A.shape
    centers = np.arange(npt) + 0.5
    colors = ["tab:blue", "tab:orange", "tab:green", "tab:red"]
    for name, tex, values, errors, ref in (
        ("A0", r"$A_0$", A[..., 0], A_err[..., 0], 2.0 / 3.0),
        ("A1", r"$A_1$", A[..., 1], A_err[..., 1], 0.0),
        ("A2", r"$A_2$", A[..., 2], A_err[..., 2], 0.0),
        ("lambda_theta", r"$\lambda_\theta$", lam[..., 0], lam_err[..., 0], 0.0),
        ("lambda_phi", r"$\lambda_\phi$", lam[..., 1], lam_err[..., 1], 0.0),
        (
            "lambda_thetaphi",
            r"$\lambda_{\theta\phi}$",
            lam[..., 2],
            lam_err[..., 2],
            0.0,
        ),
    ):
        fig, ax = plt.subplots(figsize=(9, 7))
        ax.axhline(ref, color="gray", ls="--", lw=1.2, label=f"Isotropic ({ref:.2f})")
        for iy, (yl, yh) in enumerate(zip(y_edges[:-1], y_edges[1:])):
            offset = (iy - 0.5 * (ny - 1)) * 0.65 / ny
            ax.errorbar(
                centers + offset,
                values[:, iy],
                yerr=errors[:, iy],
                fmt="o",
                ms=5,
                lw=1.5,
                color=colors[iy % len(colors)],
                label=rf"$ {yl:g} \leq |Y| < {yh:g}$",
            )
        set_pt_bins(ax, pt_edges, r"Pre-FSR $p_T(J/\psi)$ bin [GeV]")
        ax.set_ylabel(f"{tex} (Collins-Soper)", fontsize=17)
        if np.max(np.abs(values) + errors) > 30:
            ax.set_yscale("symlog", linthresh=1)
        ax.margins(y=0.34)
        ax.legend(ncol=2, frameon=False, fontsize=13, loc="upper right")
        hep.cms.label(
            "Work in progress",
            data=True,
            lumi=round(lumi_fb, 1),
            com=13,
            fontsize=17,
            ax=ax,
        )
        save_fig(fig, outdir, f"jpsi_{name}", args)


def plot_mass_postfit(fitresult, det_mass, det_pt, outdir, args, lumi_fb):
    """Use Rabbit's stock stacks and the fitted projection errors in the ratio."""
    import rabbit_plot_hists

    options = rabbit_plot_hists.make_parser().parse_args(
        [str(args.fitresult), "--noLowerPanel", "--dataHist", "data_obs"]
    )
    styles = {
        "DY2to10": ("#2ca02c", "DY (2–10 GeV)"),
        "HFBackground": ("#ff7f0e", "HF/comb. exp. bkg"),
        "JPsiFeedIn": ("#9467bd", r"$J/\psi$ feed-in"),
        "JPsi": ("#1f77b4", r"$J/\psi \to \mu\mu$"),
    }

    def make_projection(h_d, h_p, h_t, name, title=""):
        axis = h_t.axes[0].name
        procs = list(h_p.axes["processes"])
        if set(procs) != set(styles):
            raise ValueError(f"Unexpected processes for {name}: {procs}")
        stack = [h_p[{"processes": p}] for p in styles]
        if axis == "pt":
            check_pt_edges(h_d.axes[0], det_pt)
            h_d, h_t = pt_hist(h_d), pt_hist(h_t)
            stack = [pt_hist(h) for h in stack]
        elif axis == "mass":
            np.testing.assert_array_equal(h_d.axes[0].edges, det_mass)
        edges = h_t.axes[0].edges
        tot = h_t.values()
        d = h_d.values()
        np.testing.assert_allclose(
            np.sum([h.values() for h in stack], axis=0), tot, rtol=1e-8, atol=1e-8
        )
        fig, (ax, rax) = plt.subplots(
            2,
            1,
            figsize=(9, 8),
            gridspec_kw={"height_ratios": [3, 1], "hspace": 0.06},
            sharex=True,
        )
        colors, labels = zip(*styles.values())
        rabbit_plot_hists.make_plot(
            h_data=h_d,
            h_inclusive=h_t,
            h_stack=stack,
            axes=h_t.axes,
            outdir=None,
            config=None,
            colors=list(colors),
            labels=list(labels),
            args=options,
            binwnorm=1.0 if axis == "mass" else None,
            counts=True,
            panel_axis=ax,
        )
        ax.set_xlabel("")
        if axis != "angle" and np.all(tot > 0):
            # Exclude the zero baseline of the stacked fills from log autoscaling.
            width = np.diff(edges) if axis == "mass" else 1.0
            layers = np.cumsum([h.values() for h in stack], axis=0) / width
            counts = np.concatenate((layers.ravel(), d / width))
            floor = counts[counts > 0].min() / 2
            peak = counts.max()
            ax.set_yscale("log")
            ax.set_ylim(floor, peak * (peak / floor) ** 0.35)
        ax.set_ylabel("Events / GeV" if axis == "mass" else "Events / bin", fontsize=16)
        ax.margins(y=0.30)
        ax.legend(loc="upper right", frameon=False, fontsize=12, ncol=2)
        ax.text(0.04, 0.91, title, transform=ax.transAxes, fontsize=13)
        hep.cms.label(
            "Work in progress",
            data=True,
            lumi=round(lumi_fb, 1),
            com=13,
            fontsize=17,
            ax=ax,
        )

        den = np.where(tot > 0, tot, np.nan)
        merr = np.sqrt(h_t.variances()) / den
        rax.axhline(1.0, color="gray", ls="--", lw=1.0)
        rax.fill_between(
            edges,
            np.r_[1 - merr, 1 - merr[-1]],
            np.r_[1 + merr, 1 + merr[-1]],
            step="post",
            color="gray",
            alpha=0.3,
        )
        rax.errorbar(
            h_t.axes[0].centers, d / den, yerr=np.sqrt(d) / den, fmt="ko", ms=4, lw=1.3
        )
        rax.set_ylabel("Data / Pred", fontsize=15)
        rax.set_xlim(edges[0], edges[-1])
        if axis == "pt":
            set_pt_bins(rax, det_pt, r"Reco $p_T(\mu^+\mu^-)$ bin [GeV]")
        else:
            rax.set_xlabel(
                r"$m(\mu^+\mu^-)$ [GeV]" if axis == "mass" else "Angular bin",
                fontsize=16,
            )
        save_fig(fig, outdir, name, args)

    for axes, stem in (
        ("mass", "mass_inclusive"),
        ("absy mass", "mass_absy"),
        ("pt", "reco_pt"),
        ("angle", "reco_angle"),
    ):
        mapping = fitresult["mappings"].get(f"Project jpsi {axes}")
        if mapping is None:
            continue
        ch = mapping["channels"]["jpsi"]
        hists = [
            ch[name].get()
            for name in ("hist_data_obs", "hist_postfit", "hist_postfit_inclusive")
        ]
        name = f"jpsi_postfit_{stem}"
        if axes == "absy mass":
            y_edges = hists[0].axes["absy"].edges
            for iy, (yl, yh) in enumerate(zip(y_edges[:-1], y_edges[1:])):
                make_projection(
                    *(h[{"absy": iy}] for h in hists),
                    f"{name}_{yl}_{yh}".replace(".", "p"),
                    rf"$ {yl:g} \leq |Y| < {yh:g}$",
                )
        else:
            make_projection(*hists, name)


def check_pt_edges(axis, edges):
    # Older J/psi cards use a finite placeholder for an open last bin in the histogram.
    if np.isposinf(edges[-1]) and np.isfinite(axis.edges[-1]):
        edges = edges.copy()
        edges[-1] = max(1.5 * edges[-2], 100.0)
    np.testing.assert_array_equal(axis.edges, edges)


def plot_correlation_matrix(cov, outdir, args, lumi_fb):
    fig, ax = plt.subplots(figsize=(10.5, 8.5))
    draw_matrix(
        ax,
        cov,
        correlation=True,
        cmap="RdBu_r",
        linewidths=0,
        rasterized=True,
        cbar_kws={"label": "Correlation"},
    )
    ax.xaxis.set_minor_locator(NullLocator())
    ax.yaxis.set_minor_locator(NullLocator())
    ax.tick_params(labelsize=10)
    ax.set_xlabel("Unfolded $(p_T, |Y|, H_k)$ index", fontsize=16)
    ax.set_ylabel("Unfolded $(p_T, |Y|, H_k)$ index", fontsize=16)
    hep.cms.label(
        "Work in progress",
        data=True,
        lumi=round(lumi_fb, 1),
        com=13,
        fontsize=17,
        ax=ax,
    )
    save_fig(fig, outdir, "jpsi_unfolded_correlation", args)


def main():
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument(
        "directory",
        type=Path,
        help="Fit directory containing jpsi_masked.hdf5 and fitresults_observed.hdf5",
    )
    p.add_argument("--fitresult", type=Path, default=None)
    p.add_argument("--outdir", type=Path, required=True)
    args = p.parse_args()

    sys.path.insert(0, str(Path(REPO) / "rabbit" / "bin"))
    args.fitresult = args.fitresult or (args.directory / "fitresults_observed.hdf5")
    args.outdir.mkdir(parents=True, exist_ok=True)

    with h5py.File(args.directory / "jpsi_masked.hdf5") as card:
        pt_edges = card["jpsi/gen_pt_edges"][:]
        y_edges = card["jpsi/gen_absy_edges"][:]
        det_mass = card["jpsi/det_mass_edges"][:]
        det_pt = card["jpsi/det_pt_edges"][:]
        ref_pb = card["jpsi/reference_pb"][:]
        lumi_fb = float(card["jpsi"].attrs["luminosity_pb_inverse"]) / 1000.0

    with h5py.File(args.fitresult) as src:
        fitresult, h_post, h_pre, cov = extract_masked_result(src)
        check_pt_edges(h_post.axes["ptVGen"], pt_edges)
        np.testing.assert_array_equal(h_post.axes["absYVGen"].edges, y_edges)
        np.testing.assert_allclose(h_pre.values(), ref_pb, rtol=1e-8, atol=1e-10)
        H = h_post.values()
        H_err = np.sqrt(h_post.variances())
        A, A_err, lam, lam_err = propagate_polarizations(H, cov)
        plot_xsec_by_y(h_post, h_pre, pt_edges, y_edges, args.outdir, args, lumi_fb)
        plot_angular_and_lambda(
            A, A_err, lam, lam_err, pt_edges, y_edges, args.outdir, args, lumi_fb
        )
        plot_mass_postfit(fitresult, det_mass, det_pt, args.outdir, args, lumi_fb)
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
    (args.outdir / "jpsi_unfolded_summary.json").write_text(
        json.dumps(summary, indent=2, allow_nan=False) + "\n"
    )
    print(f"Plots and summary written to {args.outdir}", flush=True)


if __name__ == "__main__":
    main()
