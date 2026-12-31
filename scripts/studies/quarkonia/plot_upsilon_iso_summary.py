#!/usr/bin/env python3
"""Plot measured prompt-Upsilon conditional isolation efficiencies (eps_Data vs
eps_MC) and Data/MC scale factors (SF_iso, SF_antiiso) as a function of |eta|,
pT, dR, and companion pT, comparing model-independent binned fits against
smooth Chebyshev (PR #709 linear and logit) parameterizations and mT / bkg
cross-checks. Pass a 2D linear Chebyshev summary with --chebLinearJson for
combined Upsilon scale factors versus pT in individual eta or |eta| bins.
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


def _save_plot(fig, outdir, name, args):
    plot_tools.save_pdf_and_png(outdir, name, fig=fig)
    output_tools.write_logfile(outdir, name, args=args, wd=os.path.dirname(__file__))
    plt.close(fig)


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
    _save_plot(fig, outdir, name, args)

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
    _save_plot(fig2, outdir, name2, args)


def _eta_pt_groups(summary):
    """Accept genuine 2D projections only. Never join different dR slices."""
    cells = summary.get("cells", [])
    if not cells:
        return None
    axis = "eta" if "eta" in cells[0]["bounds"] else "abseta"
    if any(set(row["bounds"]) != {axis, "pt"} for row in cells):
        return None
    groups = {}
    for row in cells:
        groups.setdefault(tuple(row["bounds"][axis]), []).append(row)
    for rows in groups.values():
        rows.sort(key=lambda row: row["bounds"]["pt"][0])
        if len({tuple(r["bounds"]["pt"]) for r in rows}) != len(rows):
            raise ValueError("Multiple fitted cells for the same eta and pT bin")
    return axis, groups


def _iso_band(summary, axis, rows, pt_range):
    """Return the linear fit and pointwise 1 sigma band, or use the cell results."""
    order = summary.get("ptOrder")
    mode = summary.get("etaMode")
    if (
        summary.get("mode") != "cheb_linear"
        or summary.get("perStateSF")
        or mode not in ("decorr", "additive")
        or order not in range(4)
        or not all(r.get("coord") for r in summary["cells"])
    ):
        return None

    names = summary.get("param_names", [])
    theta = np.asarray(summary.get("theta"), dtype=float)
    cov = np.asarray(summary.get("cov_theta"), dtype=float)
    n = len(names)
    if (
        theta.shape != (n,)
        or cov.shape != (n, n)
        or len(set(names)) != n
        or not np.isfinite(theta).all()
        or not np.isfinite(cov).all()
    ):
        return None

    # The fit has one intercept per eta bin. Higher orders are either
    # shared across eta or independent, named as in build_basis_matrix.
    def terms(index):
        prefix = f"effIso_{axis}{index}"
        slope = f"{prefix}_pt" if mode == "decorr" else "effIso_pt_c"
        return [f"{prefix}_c0"] + [f"{slope}{k}" for k in range(1, order + 1)]

    eta_ids = {row["coord"][0] for row in summary["cells"]}
    if set(names) != {name for i in eta_ids for name in terms(i)}:
        return None
    indices = [names.index(term) for term in terms(rows[0]["coord"][0])]
    cov = cov[np.ix_(indices, indices)]
    if not np.allclose(cov, cov.T) or np.linalg.eigvalsh(cov).min() < -1e-12:
        return None

    # The fit normalizes pT on the original axis before filtering cells.
    # Check the legacy range inferred from active bins against the stored
    # results. Clipped efficiencies can also invalidate the linear model.
    low, high = summary.get("ptRange", pt_range)
    if not low <= pt_range[0] < pt_range[1] <= high:
        return None
    grid = np.linspace(rows[0]["bounds"]["pt"][0], rows[-1]["bounds"]["pt"][1], 200)
    centers = [r["centers"]["pt"] for r in rows]
    x = 2 * (np.concatenate((centers, grid)) - low) / (high - low) - 1
    basis = np.polynomial.chebyshev.chebvander(x, order)
    sf = 1 + basis @ theta[indices]
    var = np.einsum("ij,jk,ik->i", basis, cov, basis)
    err = np.sqrt(np.maximum(var, 0))
    count = len(rows)
    for values, field in ((sf, "sf_pass"), (err, "sf_pass_err")):
        if not np.allclose(
            values[:count], [r[field] for r in rows], rtol=1e-7, atol=1e-10
        ):
            return None
    return grid, sf[count:], err[count:]


def plot_sf_vs_pt_by_eta(summary, outdir, args, suffix=""):
    """Plot the fitted isolation and anti-isolation scale factors in each eta bin."""
    grouped = _eta_pt_groups(summary)
    if grouped is None:
        print("Skipping per-eta plots. They require a 2D eta or |eta| versus pT fit.")
        return
    axis, groups = grouped
    edges = [x for row in summary["cells"] for x in row["bounds"]["pt"]]
    pt_range = min(edges), max(edges)

    # Match the two signs by colour and order them by |eta| in the legend.
    def abs_interval(bounds):
        lo, hi = bounds
        return (0 if lo < 0 < hi else min(abs(lo), abs(hi)), max(abs(lo), abs(hi)))

    bins = sorted(groups, key=lambda b: (b[1] <= 0, abs_interval(b)))
    palette = plt.rcParams["axes.prop_cycle"].by_key()["color"]
    intervals = sorted({abs_interval(b) for b in bins})
    if len(intervals) > len(palette):
        palette = plt.get_cmap("turbo")(np.linspace(0.05, 0.95, len(intervals)))
    colors = {key: palette[i] for i, key in enumerate(intervals)}
    eta = r"\eta" if axis == "eta" else r"|\eta|"

    for quantity, tag, ylabel in [
        ("sf_pass", "iso", r"$\mathrm{SF}_{\mathrm{iso}}$"),
        ("sf_fail", "antiiso", r"$\mathrm{SF}_{\mathrm{anti\text{-}iso}}$"),
    ]:
        fig, ax = plt.subplots(figsize=(9, 6.2))
        ax.axhline(1.0, color="gray", linestyle=":", linewidth=1.1)
        for bounds in bins:
            lo, hi = bounds
            rows = groups[bounds]
            color = colors[abs_interval(bounds)]
            negative = hi <= 0
            label = rf"$ {lo:g} \leq {eta} < {hi:g}$"
            xs = np.array([r["centers"]["pt"] for r in rows])
            ys = np.array([r[quantity] for r in rows])
            errors = np.array([r[f"{quantity}_err"] for r in rows])
            # Anti-isolation also depends on the cell's MC efficiency.
            # Its fitted errors are already propagated through this ratio.
            band = _iso_band(summary, axis, rows, pt_range) if tag == "iso" else None
            if tag == "iso" and band is None:
                print(f"Using fitted cell values and errors for {axis} bin {bounds}")
            x, y, err = band if band is not None else (xs, ys, errors)
            ax.fill_between(
                x,
                y - err,
                y + err,
                color=color,
                alpha=0.11 if negative else 0.16,
                linewidth=0,
            )
            ax.plot(x, y, "--" if negative else "-", color=color, lw=1.8, label=label)
            ax.errorbar(
                xs,
                ys,
                yerr=errors if len(rows) == 1 else None,
                fmt="s" if negative else "o",
                color=color,
                mfc="white" if negative else color,
                ms=4.5,
            )
        ax.set_xlabel(AXIS_LABELS["pt"])
        ax.set_ylabel(ylabel)
        ax.set_xlim(pt_range[0] - 0.5, pt_range[1] + 0.5)
        ax.margins(y=0.08)
        ax.legend(
            loc="upper left",
            bbox_to_anchor=(1.01, 1),
            ncol=1 + (len(bins) - 1) // 10,
            frameon=False,
            fontsize=12,
            title=r"$\Upsilon$(1S–3S) combined" + "\n" + r"Fit $\pm 1\sigma$",
            title_fontsize=13,
        )
        ax.text(
            1.03,
            0.10,
            "Markers show fitted\nvalues in each bin",
            transform=ax.transAxes,
            fontsize=11,
            va="bottom",
        )
        hep.cms.label("Preliminary", data=True, lumi=16.8, com=13, ax=ax, fontsize=14)
        name = f"upsilon_{tag}_sf_vs_pt_by_eta{suffix}"
        _save_plot(fig, outdir, name, args)
        print(f"Plotted {name} -> {outdir}")


def _projection_for_axis(summary, axis):
    """A 2D fit may lack dR or use a different eta convention than the 1D fits."""
    if (
        summary
        and summary.get("cells")
        and all(axis in row["bounds"] for row in summary["cells"])
    ):
        return summary
    return None


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument(
        "--fitdir", required=True, help="Directory with summary_*.json files"
    )
    parser.add_argument(
        "--chebLinearJson",
        default=None,
        help="Use a 2D eta-pt fit for per-eta curves, or a 3D fit for projections",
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
    if args.chebLinearJson and not os.path.isfile(lin_3d_path):
        parser.error(f"Cannot find the requested linear fit {lin_3d_path}")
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
        plot_eff_and_sf_1d(
            ax_name,
            b1d,
            _projection_for_axis(cheb_logit_3d, ax_name),
            _projection_for_axis(cheb_lin_3d, ax_name),
            args.outdir,
            args,
            extra_curves=extra if extra else None,
        )
        print(f"Plotted {ax_name} summary figures -> {args.outdir}")

    if cheb_lin_3d is not None:
        plot_sf_vs_pt_by_eta(cheb_lin_3d, args.outdir, args)


if __name__ == "__main__":
    main()
