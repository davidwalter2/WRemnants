#!/usr/bin/env python3
"""Plot measured prompt-Upsilon conditional isolation efficiencies (eps_Data vs
eps_MC) and Data/MC scale factors (SF_iso, SF_antiiso) as a function of |eta|,
pT, dR, and companion pT, comparing model-independent binned fits against
smooth Chebyshev (PR #709 linear and logit) parameterizations and mT / bkg
cross-checks.
"""

import argparse
import json
import os

import matplotlib.pyplot as plt
import mplhep as hep
import numpy as np

from wums import output_tools, plot_tools

hep.style.use(hep.style.ROOT)

AXIS_LABELS = {
    "eta": r"$\eta^{\mu}$",
    "abseta": r"$|\eta^{\mu}|$",
    "pt": r"$p_{\mathrm{T}}^{\mu}$ (GeV)",
    "dR": r"$\Delta R(\mu, \mu_{\mathrm{comp}})$",
    "compPt": r"$p_{\mathrm{T}}^{\mu,\mathrm{comp}}$ (GeV)",
}


def load_json(path):
    with open(path) as f:
        return json.load(f)


def aggregate_3d_to_1d(summary, axis_name):
    """Yield-weight 3D fitted cells onto 1D bins of axis_name."""
    groups = {}
    for row in summary["cells"]:
        lo, hi = row["bounds"][axis_name]
        key = (round(lo, 5), round(hi, 5))
        groups.setdefault(key, []).append(row)

    xs, xerrs, e_mc, e_da, e_da_err, sf_p, sf_p_err, sf_f, sf_f_err = (
        [],
        [],
        [],
        [],
        [],
        [],
        [],
        [],
        [],
    )
    for lo, hi in sorted(groups.keys()):
        rows = groups[(lo, hi)]
        w = np.array([r["sig_mc_yield"] for r in rows], dtype=float)
        w /= w.sum()
        emc = float(np.sum(w * np.array([r["eps_mc"] for r in rows])))
        eda = float(np.sum(w * np.array([r["eps_data"] for r in rows])))
        x_mean = float(np.sum(w * np.array([r["centers"][axis_name] for r in rows])))
        eda_err = float(
            np.sqrt(np.sum((w * np.array([r["eps_data_err"] for r in rows])) ** 2))
        )
        xs.append(x_mean)
        xerrs.append(0.5 * (hi - lo))
        e_mc.append(emc)
        e_da.append(eda)
        e_da_err.append(eda_err)
        sf_p.append(eda / emc)
        sf_p_err.append(eda_err / emc)
        sf_f.append((1.0 - eda) / (1.0 - emc))
        sf_f_err.append(eda_err / (1.0 - emc))

    return {
        "x": np.array(xs),
        "xerr": np.array(xerrs),
        "eps_mc": np.array(e_mc),
        "eps_data": np.array(e_da),
        "eps_data_err": np.array(e_da_err),
        "sf_pass": np.array(sf_p),
        "sf_pass_err": np.array(sf_p_err),
        "sf_fail": np.array(sf_f),
        "sf_fail_err": np.array(sf_f_err),
    }


def extract_1d_points(summary, axis_name):
    rows = sorted(summary["cells"], key=lambda r: r["bounds"][axis_name][0])
    lo = np.array([r["bounds"][axis_name][0] for r in rows])
    hi = np.array([r["bounds"][axis_name][1] for r in rows])
    return {
        "x": 0.5 * (lo + hi),
        "xerr": 0.5 * (hi - lo),
        "eps_mc": np.array([r["eps_mc"] for r in rows]),
        "eps_data": np.array([r["eps_data"] for r in rows]),
        "eps_data_err": np.array([r["eps_data_err"] for r in rows]),
        "sf_pass": np.array([r["sf_pass"] for r in rows]),
        "sf_pass_err": np.array([r["sf_pass_err"] for r in rows]),
        "sf_fail": np.array([r["sf_fail"] for r in rows]),
        "sf_fail_err": np.array([r["sf_fail_err"] for r in rows]),
    }


def plot_eff_and_sf_1d(
    axis_name,
    binned_1d,
    cheb_logit_3d,
    cheb_lin_3d,
    outdir,
    args,
    extra_curves=None,
    suffix="",
):
    """Upper panel: eps_Data vs eps_MC. Lower panel: SF_iso (pass) & SF_antiiso (fail) info."""
    fig, (ax_top, ax_bot) = plt.subplots(
        2,
        1,
        figsize=(8.0, 7.2),
        gridspec_kw={"height_ratios": [1.35, 1.0], "hspace": 0.08},
        sharex=True,
    )

    p1 = extract_1d_points(binned_1d, axis_name)
    # Upper panel: MC and Data efficiencies
    ax_top.errorbar(
        p1["x"],
        p1["eps_mc"],
        xerr=p1["xerr"],
        fmt="s",
        color="#1f77b4",
        markersize=5,
        label=r"MC ($\Upsilon$ raw, no Z-pole iso SF)",
    )
    ax_top.errorbar(
        p1["x"],
        p1["eps_data"],
        yerr=p1["eps_data_err"],
        xerr=p1["xerr"],
        fmt="o",
        color="black",
        markersize=5.5,
        label=r"Data (binned 1D fit)",
    )

    if cheb_logit_3d is not None:
        pl = aggregate_3d_to_1d(cheb_logit_3d, axis_name)
        ax_top.plot(
            pl["x"],
            pl["eps_data"],
            "-",
            color="#d62728",
            linewidth=2.0,
            label="3D Logit-Chebyshev fit",
        )
        ax_bot.plot(
            pl["x"],
            pl["sf_pass"],
            "-",
            color="#d62728",
            linewidth=2.0,
            label="3D Logit-Chebyshev",
        )

    if cheb_lin_3d is not None:
        pn = aggregate_3d_to_1d(cheb_lin_3d, axis_name)
        lbl_lin = getattr(args, "chebLinearLabel", "Linear-Chebyshev (PR #709)")
        ax_top.plot(
            pn["x"],
            pn["eps_data"],
            "--",
            color="#2ca02c",
            linewidth=2.0,
            label=lbl_lin,
        )
        ax_bot.plot(
            pn["x"],
            pn["sf_pass"],
            "--",
            color="#2ca02c",
            linewidth=2.0,
            label=lbl_lin,
        )

    if extra_curves:
        colors = ["#9467bd", "#ff7f0e", "#8c564b"]
        markers = ["^", "v", "D"]
        for i, (lbl, summ) in enumerate(extra_curves):
            pe = extract_1d_points(summ, axis_name)
            dx = (i - 0.5 * (len(extra_curves) - 1)) * 0.12 * np.min(pe["xerr"])
            ax_bot.errorbar(
                pe["x"] + dx,
                pe["sf_pass"],
                yerr=pe["sf_pass_err"],
                fmt=markers[i % len(markers)],
                color=colors[i % len(colors)],
                markersize=4.5,
                alpha=0.85,
                label=lbl,
            )

    if axis_name == "dR":
        ax_top.axvline(0.40, color="gray", linestyle=":", linewidth=1.4)
        ax_bot.axvline(0.40, color="gray", linestyle=":", linewidth=1.4)
        ax_top.text(0.415, 0.57, r"PF cone $\Delta R = 0.4$", color="gray", fontsize=11)

    ax_top.set_ylabel(r"$\varepsilon_{\mathrm{iso}|\mathrm{HLT}}$")
    ax_top.set_ylim(0.50 if axis_name in ("dR", "compPt") else 0.70, 1.02)
    ax_top.legend(loc="lower right", frameon=False, fontsize=10.5)
    hep.cms.label("Preliminary", data=True, lumi=16.8, com=13, ax=ax_top, fontsize=14)

    # Lower panel: SF_iso = eps_Data / eps_MC
    ax_bot.axhline(1.0, color="gray", linestyle="--", linewidth=1.0)
    ax_bot.errorbar(
        p1["x"],
        p1["sf_pass"],
        yerr=p1["sf_pass_err"],
        xerr=p1["xerr"],
        fmt="o",
        color="black",
        markersize=5.5,
        label=r"Data / MC (binned 1D)",
    )
    ax_bot.set_ylabel(
        r"$\mathrm{SF}_{\mathrm{iso}} = \varepsilon_{\mathrm{Data}} / \varepsilon_{\mathrm{MC}}$"
    )
    ax_bot.set_xlabel(AXIS_LABELS.get(axis_name, axis_name))
    if axis_name in ("dR", "compPt"):
        ax_bot.set_ylim(0.55, 1.08)
        ax_bot.legend(loc="lower right", frameon=False, fontsize=9.5, ncol=2)
    else:
        ax_bot.set_ylim(0.82, 1.06)
        ax_bot.legend(loc="upper left", frameon=False, fontsize=9.5, ncol=2)

    name = f"upsilon_iso_eff_vs_{axis_name}{suffix}"
    plot_tools.save_pdf_and_png(outdir, name, fig=fig)
    output_tools.write_logfile(outdir, name, args=args)
    plt.close(fig)

    # Also plot anti-iso scale factor SF_antiiso = (1 - eps_Data) / (1 - eps_MC)
    fig2, ax = plt.subplots(figsize=(8.0, 5.2))
    ax.axhline(1.0, color="gray", linestyle="--", linewidth=1.0)
    ax.errorbar(
        p1["x"],
        p1["sf_fail"],
        yerr=p1["sf_fail_err"],
        xerr=p1["xerr"],
        fmt="o",
        color="black",
        markersize=5.5,
        label="Binned 1D fit",
    )
    if cheb_logit_3d is not None:
        pl = aggregate_3d_to_1d(cheb_logit_3d, axis_name)
        ax.plot(
            pl["x"],
            pl["sf_fail"],
            "-",
            color="#d62728",
            lw=2.0,
            label="3D Logit-Chebyshev",
        )
    if cheb_lin_3d is not None:
        pn = aggregate_3d_to_1d(cheb_lin_3d, axis_name)
        lbl_lin = getattr(args, "chebLinearLabel", "Linear-Chebyshev (PR #709)")
        ax.plot(
            pn["x"],
            pn["sf_fail"],
            "--",
            color="#2ca02c",
            lw=2.0,
            label=lbl_lin,
        )
    if axis_name == "dR":
        ax.axvline(0.40, color="gray", linestyle=":", linewidth=1.4)
    ax.set_xlabel(AXIS_LABELS.get(axis_name, axis_name))
    ax.set_ylabel(
        r"$\mathrm{SF}_{\mathrm{anti\text{-}iso}} = (1 - \varepsilon_{\mathrm{Data}}) / (1 - \varepsilon_{\mathrm{MC}})$"
    )
    ax.set_ylim(0.8, 3.2)
    ax.legend(loc="upper right", frameon=False, fontsize=11)
    hep.cms.label("Preliminary", data=True, lumi=16.8, com=13, ax=ax, fontsize=14)
    name2 = f"upsilon_antiiso_sf_vs_{axis_name}{suffix}"
    plot_tools.save_pdf_and_png(outdir, name2, fig=fig2)
    output_tools.write_logfile(outdir, name2, args=args)
    plt.close(fig2)


def plot_sf_vs_pt_by_eta(summary, outdir, args, suffix=""):
    """Plot fitted SF_iso and SF_antiiso vs pT with one curve per signed eta bin."""
    eta_groups = {}
    for row in summary["cells"]:
        ax_eta = "eta" if "eta" in row["bounds"] else "abseta"
        lo, hi = row["bounds"][ax_eta]
        eta_groups.setdefault((round(lo, 4), round(hi, 4)), []).append(row)

    eta_bins = sorted(eta_groups.keys())
    # Group by |eta| interval so +eta (solid) and -eta (dashed) share one color
    abseta_keys = sorted(
        set(
            (round(min(abs(lo), abs(hi)), 4), round(max(abs(lo), abs(hi)), 4))
            for lo, hi in eta_bins
        )
    )
    palette = ["#1f77b4", "#ff7f0e", "#2ca02c", "#d62728", "#9467bd", "#8c564b"]
    color_map = {k: palette[i % len(palette)] for i, k in enumerate(abseta_keys)}

    # Evaluate smooth Chebyshev curves + exact covariance error bands for SF_iso
    param_names = summary.get("param_names", [])
    theta = np.asarray(summary.get("theta", []), dtype=float)
    cov_theta = np.asarray(summary.get("cov_theta", []), dtype=float)
    pt_edges_all = sorted(set(e for r in summary["cells"] for e in r["bounds"]["pt"]))
    pt_lo, pt_hi = pt_edges_all[0], pt_edges_all[-1]
    pt_grid = np.linspace(pt_lo, pt_hi, 200)
    x_grid = 2.0 * (pt_grid - pt_lo) / (pt_hi - pt_lo) - 1.0
    use_smooth = (
        summary.get("mode") == "cheb_linear"
        and summary.get("etaMode") == "decorr"
        and len(theta) == len(param_names)
        and cov_theta.shape == (len(theta), len(theta))
    )

    for quantity, ylabel, ylim, fname in [
        (
            "sf_pass",
            r"$\mathrm{SF}_{\mathrm{iso}} = \varepsilon_{\mathrm{Data}} / \varepsilon_{\mathrm{MC}}$",
            (0.80, 1.05),
            f"upsilon_iso_sf_vs_pt_by_eta{suffix}",
        ),
        (
            "sf_fail",
            r"$\mathrm{SF}_{\mathrm{anti\text{-}iso}} = (1 - \varepsilon_{\mathrm{Data}}) / (1 - \varepsilon_{\mathrm{MC}})$",
            (1.2, 4.3),
            f"upsilon_antiiso_sf_vs_pt_by_eta{suffix}",
        ),
    ]:
        fig, ax = plt.subplots(figsize=(9.0, 6.2))
        ax.axhline(1.0, color="gray", linestyle=":", linewidth=1.1)

        # Plot positive eta first (left column) then negative eta (right column) for clean 2-col legend
        ordered_bins = [b for b in eta_bins if b[0] >= -1e-6] + sorted(
            [b for b in eta_bins if b[0] < -1e-6], key=lambda b: abs(b[1])
        )
        for lo, hi in ordered_bins:
            rows = sorted(eta_groups[(lo, hi)], key=lambda r: r["bounds"]["pt"][0])
            ie = rows[0]["coord"][0]
            absk = (round(min(abs(lo), abs(hi)), 4), round(max(abs(lo), abs(hi)), 4))
            col = color_map[absk]
            is_pos = lo >= -1e-6
            ls = "-" if is_pos else "--"
            mk = "o" if is_pos else "s"
            mfc = col if is_pos else "white"
            band_alpha = 0.16 if is_pos else 0.11
            lbl = rf"$\eta \in [{lo:+.1f},\,{hi:+.1f})$"

            xs = np.array([r["centers"]["pt"] for r in rows], dtype=float)
            ys = np.array([r[quantity] for r in rows], dtype=float)
            yerr = np.array([r[f"{quantity}_err"] for r in rows], dtype=float)

            if quantity == "sf_pass" and use_smooth:
                # Build exact design matrix G (len(pt_grid), n_params) for this eta bin
                G = np.zeros((len(pt_grid), len(param_names)), dtype=float)
                for ip, pname in enumerate(param_names):
                    if pname == f"effIso_eta{ie}_c0":
                        G[:, ip] = 1.0
                    elif pname == f"effIso_eta{ie}_pt1":
                        G[:, ip] = x_grid
                    elif pname == f"effIso_eta{ie}_pt2":
                        G[:, ip] = 2.0 * x_grid * x_grid - 1.0
                sf_grid = 1.0 + G @ theta
                var_grid = np.einsum("ij,jk,ik->i", G, cov_theta, G)
                err_grid = np.sqrt(np.maximum(var_grid, 0.0))
                ax.fill_between(
                    pt_grid,
                    sf_grid - err_grid,
                    sf_grid + err_grid,
                    color=col,
                    alpha=band_alpha,
                    linewidth=0,
                )
                ax.plot(pt_grid, sf_grid, linestyle=ls, color=col, lw=1.8, label=lbl)
                ax.plot(
                    xs,
                    ys,
                    linestyle="None",
                    marker=mk,
                    color=col,
                    mfc=mfc,
                    markersize=4.5,
                    alpha=0.9,
                )
            else:
                ax.fill_between(
                    xs,
                    ys - yerr,
                    ys + yerr,
                    color=col,
                    alpha=band_alpha,
                    linewidth=0,
                )
                ax.plot(
                    xs,
                    ys,
                    linestyle=ls,
                    marker=mk,
                    color=col,
                    mfc=mfc,
                    markersize=4.5,
                    lw=1.7,
                    label=lbl,
                )

        ax.set_xlabel(r"$p_{\mathrm{T}}^{\mu}$ (GeV)")
        ax.set_ylabel(ylabel)
        ax.set_xlim(pt_lo - 0.5, pt_hi + 0.5)
        ax.set_ylim(*ylim)
        leg_loc = "upper right" if quantity == "sf_pass" else "upper left"
        ax.legend(loc=leg_loc, ncol=2, frameon=False, fontsize=9.5, columnspacing=1.2)
        hep.cms.label("Preliminary", data=True, lumi=16.8, com=13, ax=ax, fontsize=14)
        plot_tools.save_pdf_and_png(outdir, fname, fig=fig)
        output_tools.write_logfile(outdir, fname, args=args)
        plt.close(fig)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument(
        "--fitdir", required=True, help="Directory with summary_*.json files"
    )
    parser.add_argument(
        "--chebLinearJson",
        default=None,
        help="Optional explicit path to linear-Chebyshev summary JSON",
    )
    parser.add_argument(
        "--chebLinearLabel",
        default="Linear-Chebyshev (PR #709)",
        help="Legend label for linear-Chebyshev curve",
    )
    parser.add_argument("-o", "--outdir", required=True, help="Web output directory")
    args = parser.parse_args()

    os.makedirs(args.outdir, exist_ok=True)

    logit_3d_path = os.path.join(args.fitdir, "summary_3d_cheb_logit_bkg2.json")
    if not os.path.exists(logit_3d_path):
        logit_3d_path = os.path.join(args.fitdir, "summary_3d_cheb_logit.json")
    lin_3d_path = args.chebLinearJson or os.path.join(
        args.fitdir, "summary_3d_cheb_linear_bkg2.json"
    )
    if not os.path.exists(lin_3d_path):
        lin_3d_path = os.path.join(args.fitdir, "summary_3d_cheb_linear.json")
    cheb_logit_3d = load_json(logit_3d_path) if os.path.exists(logit_3d_path) else None
    cheb_lin_3d = load_json(lin_3d_path) if os.path.exists(lin_3d_path) else None

    for ax_name in ["eta", "abseta", "pt", "dR", "compPt"]:
        p_bin = os.path.join(args.fitdir, f"summary_1d_{ax_name}_binned.json")
        if not os.path.exists(p_bin):
            continue
        b1d = load_json(p_bin)
        extra = []
        for tag_extra, lbl_extra in [
            (f"1d_{ax_name}_mtHigh", r"$m_{\mathrm{T}} > 40$ GeV"),
            (f"1d_{ax_name}_mtLow", r"$m_{\mathrm{T}} < 40$ GeV"),
            (f"1d_{ax_name}_bkg2", "Log-quad bkg"),
        ]:
            pe = os.path.join(args.fitdir, f"summary_{tag_extra}.json")
            if os.path.exists(pe):
                extra.append((lbl_extra, load_json(pe)))
        use_3d_l = cheb_logit_3d if ax_name != "compPt" else None
        use_3d_n = cheb_lin_3d if ax_name != "compPt" else None
        plot_eff_and_sf_1d(
            ax_name,
            b1d,
            use_3d_l,
            use_3d_n,
            args.outdir,
            args,
            extra_curves=extra if extra else None,
        )
        print(f"Plotted {ax_name} summary figures -> {args.outdir}")

    if cheb_lin_3d is not None and any(
        "pt" in r["bounds"] and ("eta" in r["bounds"] or "abseta" in r["bounds"])
        for r in cheb_lin_3d.get("cells", [])
    ):
        plot_sf_vs_pt_by_eta(cheb_lin_3d, args.outdir, args)
        print(f"Plotted SF vs pT by eta figures -> {args.outdir}")


if __name__ == "__main__":
    main()
