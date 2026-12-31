#!/usr/bin/env python3
"""Compare matched rabbit fits, with and without the low-mass DY sample.

The manifest is a JSON list of {key, label, reference, new} objects. Each key is
also the subdirectory used by plot_comparisons.py. Input results stay untouched.
"""
import argparse
import csv
import html
import json
import math
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import mplhep as hep
import numpy as np
from rabbit import io_tools
from wums import logging, output_tools, plot_tools

hep.style.use(hep.style.ROOT)
logger = logging.child_logger(__name__)
REPO = Path(__file__).resolve().parents[3]
POI = "massShiftW100MeV"
MW0 = 80379.0
IMPORTANT = [
    "QCDscaleWinclusive_PtV0_13000helicity_0_SymAvg",
    "QCDscaleWfine_PtV40_13000helicity_0_SymAvg",
    "resumFOScaleWSymAvg", "resumFOScaleZSymAvg",
    "resumTransitionWSymAvg", "resumTransitionZSymAvg",
    "weak_default", "horaceqedew_FSR", "horacelophotosmecoffew_FSR",
    "recoil_calibration_qtParam_para", "recoil_calibration_qtParam_perp",
    "recoil_calibration_bkg_para", "recoil_calibration_bkg_perp", "recoilQtExtrap",
    "CMS_Top", "CMS_VV", "CMS_PhotonInducedQG", "CMS_PhotonInducedGG", "lumi",
    "effSyst_veto_reco_fullyCorr", "effSyst_veto_tracking_fullyCorr",
]


def scalar(result, key):
    try:
        return float(np.asarray(result[key]))
    except (KeyError, ValueError, TypeError):
        return float("nan")


def load_fit(filename):
    result, meta = io_tools.get_fitresult(str(filename), meta=True)
    hist = result["parms"].get()
    names = list(map(str, hist.axes["parms"]))
    values = dict(zip(names, map(float, hist.values())))
    variances = hist.variances()
    with np.errstate(invalid="ignore"):
        errors = dict(zip(names, map(float, np.sqrt(variances))))
    hpre = result["parms_prefit"].get()
    pre_names = list(map(str, hpre.axes["parms"]))
    pre_values = dict(zip(pre_names, map(float, hpre.values())))
    pre_errors = dict(zip(pre_names, map(float, np.sqrt(hpre.variances()))))
    impacts = {}
    for kind in ["global_impacts", "global_impacts_grouped"]:
        if kind in result:
            h = result[kind].get()[{"parms": POI}]
            impacts[kind] = dict(zip(map(str, h.axes["impacts"]), map(float, 100 * h.values())))
    diagnostics = {k: scalar(result, k) for k in [
        "edmval", "status", "errstatus", "nllvalreduced", "ndfsat",
        "mcstat_gof_pvalue", "postfit_profile",
    ]}
    min_status = result.get("minimizer_status", {})
    if isinstance(min_status, dict):
        diagnostics["status"] = float(min_status.get("status", float("nan")))
        diagnostics["minimizer_message"] = str(min_status.get("message", ""))
        diagnostics["minimizer_success"] = min_status.get("success")
    diagnostics["parameter_count"] = len(variances)
    diagnostics["finite_positive_variance_count"] = int(
        np.count_nonzero(np.isfinite(variances) & (variances > 0))
    )
    diagnostics["finite_parameter_value_count"] = int(
        np.count_nonzero(np.isfinite(hist.values()))
    )
    diagnostics["twice_reduced_nll"] = 2 * diagnostics["nllvalreduced"]
    return dict(values=values, errors=errors, pre_values=pre_values,
                pre_errors=pre_errors, impacts=impacts, diagnostics=diagnostics,
                mw=MW0 + 100 * values[POI], sigma=100 * errors[POI],
                command=meta.get("meta_info", meta).get("command", ""), file=str(filename))


def normalized(fit, name):
    v = fit["values"].get(name, float("nan"))
    e = fit["errors"].get(name, float("nan"))
    p = fit["pre_values"].get(name, float("nan"))
    pe = fit["pre_errors"].get(name, float("nan"))
    if not np.isfinite(pe) or pe <= 0:
        return v, e, float("nan"), float("nan")
    return v, e, (v - p) / pe, e / pe


def write_csv(path, rows):
    if not rows:
        return
    with path.open("w", newline="") as fout:
        writer = csv.DictWriter(fout, fieldnames=list(rows[0]))
        writer.writeheader()
        writer.writerows(rows)


def fmt(value, digits=3, signed=False):
    if not math.isfinite(value):
        return "—"
    return format(value, f"{'+' if signed else ''}.{digits}f")


def table(headers, rows):
    return "<table><thead><tr>" + "".join(f"<th>{html.escape(h)}</th>" for h in headers) + "</tr></thead><tbody>" + "".join(
        "<tr>" + "".join(f"<td>{html.escape(str(x))}</td>" for x in row) + "</tr>" for row in rows
    ) + "</tbody></table>"


def prefit_yields_section(path):
    """Optional six-region yields produced by region_yields.py."""
    if not path.is_file():
        return ""
    yields = json.loads(path.read_text())
    regions = yields["regions"]
    old, new = yields["reference"], yields["new"]
    processes = [p for p in ["W", "Z", "TopVV", "PhotonInduced", "Fake",
                             "Total prediction", "Data"] if p in old and p in new]
    rows = []
    for process in processes:
        if process == "Z" and "z_mass_components" in yields:
            split = yields["z_mass_components"]
            for label in ("DY 10–50 GeV", "Z >50 GeV"):
                rows.append([label, *[f"{a:,.0f} → {b:,.0f}" for a, b in zip(
                    split["reference"][label], split["new"][label])]])
            continue
        cells = [f"{a:,.0f} → {b:,.0f}" for a, b in zip(old[process], new[process])]
        if process == "Data" and old[process] == new[process]:
            cells = [f"{value:,.0f}" for value in old[process]]
        rows.append([process, *cells])
    if "low_mass_DY" in yields:
        z_label = "Z >50 GeV" if "z_mass_components" in yields else "Z"
        insertion = next((i + 1 for i, row in enumerate(rows) if row[0] == z_label), 0)
        rows.insert(insertion,
                    ["Added DY 2–10 GeV", *[f"{v:,.0f}" for v in yields["low_mass_DY"]]])
    return "\n".join([
        "<h2>Prefit event yields in the six ABCD regions</h2>",
        "<p>Entries show without → with low-mass DY, rounded to the nearest event. "
        "The unchanged observed data count is shown once. These are nominal prompt templates "
        "plus the saved cubic fake-model initialization, including the nominal 0.85 correction "
        "in the signal region. They are before fitting and are not the optimizer warm-start "
        "snapshot. The nominal counts do not depend on the MC-statistical uncertainty treatment.</p>",
        "<p>Bx, B, and D (SR) have relative isolation &lt; 0.15 and transverse mass "
        "below 20, 20–40, and at least 40 GeV, respectively. Ax, A, and C use "
        "relative isolation ≥ 0.15 with no upper isolation limit and the same transverse-mass "
        "intervals. All entries include both charges, |η| &lt; 2.4, and 26 ≤ p<sub>T</sub> &lt; 56 GeV.</p>",
        ("<p>The Z &gt;50 GeV row includes dimuon and ditau decays. "
         "The DY 10–50 GeV and DY 2–10 GeV rows contain the corresponding dimuon samples.</p>"
         if "z_mass_components" in yields else ""),
        table(["Process", *regions], rows),
        '<p><a href="prefit_yields/prefit_region_yields.csv">Full-precision yields CSV</a> · '
        '<a href="prefit_yields/prefit_region_yields.json">Yields, axes, and input files JSON</a></p>',
    ])


def mcstat_power_section(path):
    """Optional statistical-power comparison produced by mcstat_power.py."""
    if not path.is_file():
        return ""
    power = json.loads(path.read_text())
    low_name, high_name = "Zmumu2to10_2016PostVFP", "Zmumu10to50_2016PostVFP"
    metrics = {(r["region"], r["sample"], r["scenario"]): r
               for r in power["region_metrics"]}
    comparisons = {r["region"]: r for r in power["region_comparisons"]}
    sr = "mt40plus_iso"
    low = metrics[sr, low_name, "current"]
    full = metrics[sr, low_name, "planned_full"]
    high = metrics[sr, high_name, "current"]
    comp = comparisons[sr]
    regions = [("Bx", "mt0to20_iso"), ("B", "mt20to40_iso"),
               ("D (SR)", sr), ("Ax", "mt0to20_noniso"),
               ("A", "mt20to40_noniso"), ("C", "mt40plus_noniso")]
    rows = []
    for label, region in regions:
        now = metrics[region, low_name, "current"]
        planned = metrics[region, low_name, "planned_full"]
        reference = metrics[region, high_name, "current"]
        ratio = comparisons[region]
        rows.append([label, f"{now['effective_events']:,.0f}",
                     f"{planned['effective_events']:,.0f}",
                     f"{reference['effective_events']:,.0f}",
                     f"{ratio['current_integrated_neff_ratio']:.3f}",
                     f"{ratio['planned_integrated_neff_ratio']:.3f}"])
    return "\n".join([
        "<h2>Low-mass DY statistical power</h2>",
        f"<p>The appended DY 2–10 GeV sample contains "
        f"{power['sample_info'][low_name]['events']/1e6:.2f} million generated events, "
        f"{100*power['completed_fraction']:.0f}% of the planned "
        f"{power['planned_lowmass_events']/1e6:.2f} million. The extrapolation to full production "
        f"assumes unchanged selection efficiencies and weight distributions. "
        "These numbers use the nominal histogram variances before MC-statistical inflation.</p>",
        "<p>For each integrated region, N<sub>eff</sub> = Y²/V, where Y is the weighted yield "
        "and V its summed squared weights. Equal N<sub>eff</sub> means equal fractional precision "
        "on the integrated sample yield. The equivalent luminosity is "
        "L<sub>eff</sub> = L<sub>data</sub>N<sub>eff</sub>/Y; it also accounts for the different sample yields.</p>",
        f"<p>In the signal region, DY 2–10 GeV has N<sub>eff</sub> = "
        f"{low['effective_events']:,.0f} now and {full['effective_events']:,.0f} at full production, "
        f"versus {high['effective_events']:,.0f} for DY 10–50 GeV. Full production therefore reaches "
        f"{100*comp['planned_integrated_neff_ratio']:.1f}% of the higher-mass effective events, "
        f"with a {100*(comp['planned_integrated_relative_error_ratio']-1):.1f}% larger fractional "
        f"MC uncertainty. Equivalent luminosity rises from {low['effective_lumi_fb']:.2f} to "
        f"{full['effective_lumi_fb']:.2f} fb⁻¹, compared with {high['effective_lumi_fb']:.2f} fb⁻¹ "
        "for DY 10–50 GeV.</p>",
        f"<p>Matching the DY 10–50 GeV signal-region fractional precision would require approximately "
        f"{comp['lowmass_events_for_equal_integrated_neff']/1e6:.0f} million generated low-mass events "
        f"in total; matching its equivalent luminosity would require "
        f"{comp['lowmass_events_for_equal_integrated_leff']/1e6:.0f} million. "
        f"The luminosity requirement is stricter because the expected low-mass SR yield is "
        f"{low['yield']:,.0f}, {100*(low['yield']/high['yield']-1):.1f}% above the "
        f"{high['yield']:,.0f} DY 10–50 GeV yield. Equal N<sub>eff</sub> gives equal fractional "
        "yield error but a smaller equivalent luminosity for the larger yield. "
        "The six-region comparisons below refer to integrated counts, not a forecast of the fitted W-mass uncertainty.</p>",
        f"<p>The signal-region bin check gives a DY 10–50-yield-weighted median N<sub>eff</sub> "
        f"ratio of {comp['bin_planned_neff_ratio_yield_weighted_median']:.3f} at full production "
        "over common positive-yield bins. This supports the integrated comparison without "
        "assuming equal precision ratios in every η–p<sub>T</sub>–charge bin.</p>",
        table(["Region", "DY 2–10 current Neff", "DY 2–10 planned Neff",
               "DY 10–50 Neff", "Current / DY 10–50", "Planned / DY 10–50"], rows),
        '<p><a href="mcstat_power/lowmass_mcstat_power.json">Definitions and full results JSON</a> · '
        '<a href="mcstat_power/lowmass_mcstat_power.csv">Region metrics CSV</a> · '
        '<a href="mcstat_power/lowmass_mcstat_power_comparison.csv">Region and bin comparisons CSV</a></p>',
    ])


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--manifest", required=True)
    parser.add_argument("--outdir", required=True)
    parser.add_argument("--keys", nargs="+", help="Publish only these completed comparison keys")
    args = parser.parse_args()
    outdir = Path(args.outdir)
    outdir.mkdir(parents=True, exist_ok=True)
    requested_manifest = json.loads(Path(args.manifest).read_text())
    available_keys = {item["key"] for item in requested_manifest}
    if args.keys and set(args.keys) - available_keys:
        parser.error(f"Unknown comparison keys: {sorted(set(args.keys) - available_keys)}")
    manifest = [item for item in requested_manifest if not args.keys or item["key"] in args.keys]
    omitted = [item for item in requested_manifest if item not in manifest]
    pairs, summary, nuisance_rows, group_rows = [], [], [], []
    for item in manifest:
        old, new = load_fit(item["reference"]), load_fit(item["new"])
        pair = dict(item, old=old, added=new)
        pairs.append(pair)
        row = dict(key=item["key"], label=item["label"],
                   reference_mw_MeV=old["mw"], reference_sigma_MeV=old["sigma"],
                   new_mw_MeV=new["mw"], new_sigma_MeV=new["sigma"],
                   delta_mw_MeV=new["mw"]-old["mw"],
                   delta_sigma_MeV=new["sigma"]-old["sigma"],
                   delta_variance_MeV2=new["sigma"]**2-old["sigma"]**2)
        for prefix, fit in [("reference", old), ("new", new)]:
            row.update({f"{prefix}_{k}": v for k, v in fit["diagnostics"].items()})
            row[f"{prefix}_file"] = fit["file"]
            row[f"{prefix}_command"] = fit["command"]
        summary.append(row)
        for name in sorted(set(old["values"]) | set(new["values"])):
            if name == POI:
                continue
            ov, oe, op, oc = normalized(old, name)
            nv, ne, npull, nc = normalized(new, name)
            oi = old["impacts"].get("global_impacts", {}).get(name, float("nan"))
            ni = new["impacts"].get("global_impacts", {}).get(name, float("nan"))
            nuisance_rows.append(dict(
                key=item["key"], parameter=name,
                reference_value=ov, reference_error=oe, reference_pull=op,
                reference_constraint=oc, new_value=nv, new_error=ne,
                new_pull=npull, new_constraint=nc, delta_pull=npull-op,
                delta_constraint=nc-oc, reference_global_impact_MeV=oi,
                new_global_impact_MeV=ni, delta_global_impact_MeV=ni-oi,
            ))
        og = old["impacts"].get("global_impacts_grouped", {})
        ng = new["impacts"].get("global_impacts_grouped", {})
        for name in sorted(set(og) | set(ng)):
            ov, nv = og.get(name, float("nan")), ng.get(name, float("nan"))
            group_rows.append(dict(key=item["key"], group=name,
                reference_global_impact_MeV=ov, new_global_impact_MeV=nv,
                delta_global_impact_MeV=nv-ov))

    # Omit unavailable diagnostics instead of publishing entirely empty columns.
    empty_fields = [k for k in summary[0] if all(
        isinstance(r[k], (int, float)) and not math.isfinite(r[k]) for r in summary
    )]
    for row in summary:
        for field in empty_fields:
            row.pop(field)
    write_csv(outdir / "mw_summary.csv", summary)
    write_csv(outdir / "nuisance_comparison.csv", nuisance_rows)
    write_csv(outdir / "grouped_impacts.csv", group_rows)
    (outdir / "comparison_manifest.json").write_text(json.dumps(requested_manifest, indent=2) + "\n")
    report_selection = {"included": [item["key"] for item in manifest],
                        "not_yet_included": [item["key"] for item in omitted]}
    (outdir / "report_fit_keys.json").write_text(json.dumps(report_selection, indent=2) + "\n")
    # JSON null represents unavailable diagnostics, rather than nonstandard NaN.
    def clean(obj):
        if isinstance(obj, dict): return {k: clean(v) for k, v in obj.items()}
        if isinstance(obj, list): return [clean(v) for v in obj]
        if isinstance(obj, float) and not math.isfinite(obj): return None
        return obj
    (outdir / "mw_summary.json").write_text(json.dumps(clean(summary), indent=2) + "\n")

    fig, ax = plt.subplots(figsize=(10, 5.2))
    yy = np.arange(len(summary))
    for offset, prefix, color, label in [
        (-0.14, "reference", "#555555", "Without DY 2–10 GeV"),
        (0.14, "new", "#0072B2", "With DY 2–10 GeV"),
    ]:
        ax.errorbar([r[f"{prefix}_mw_MeV"]-80360 for r in summary], yy+offset,
                    xerr=[r[f"{prefix}_sigma_MeV"] for r in summary],
                    fmt="o", color=color, capsize=3, label=label)
    ax.set_yticks(yy, [r["label"] for r in summary], fontsize=13)
    ax.tick_params(axis="x", labelsize=12)
    ax.invert_yaxis()
    ax.set_xlabel(r"$m_W - 80360$ [MeV]", fontsize=15)
    ax.grid(axis="x", alpha=0.2)
    ax.set_ylim(len(summary)-0.5, -0.5)
    ax.legend(loc="upper left", bbox_to_anchor=(0, -0.22), ncol=2, fontsize=11)
    ax.text(0, 1.03, "CMS", transform=ax.transAxes, fontsize=17, fontweight="bold")
    ax.text(0.13, 1.03, "Work in Progress", transform=ax.transAxes, fontsize=14, fontstyle="italic")
    fig.subplots_adjust(left=0.38, bottom=0.25, top=0.87, right=0.97)
    plot_tools.save_pdf_and_png(str(outdir), "mw_comparison")
    output_tools.write_logfile(str(outdir), "mw_comparison", args=args,
                               meta_info={"fit_pairs":manifest}, wd=str(REPO))
    plt.close(fig)

    lines = ["Fit comparison: adding DY 2 < m_mumu < 10 GeV", "",
             f"Included comparisons: {len(manifest)}/{len(requested_manifest)}: " + ", ".join(item["label"] for item in manifest),
             "Not yet included: " + (", ".join(item["label"] for item in omitted) or "none"), "",
             "mW = 80379 MeV + 100 MeV * massShiftW100MeV", ""]
    for r in summary:
        lines.append(f"{r['label']}: {r['reference_mw_MeV']:.3f} +/- {r['reference_sigma_MeV']:.3f} -> "
                     f"{r['new_mw_MeV']:.3f} +/- {r['new_sigma_MeV']:.3f} MeV; "
                     f"delta {r['delta_mw_MeV']:+.3f} MeV, delta sigma {r['delta_sigma_MeV']:+.3f} MeV; "
                     f"new EDM={r['new_edmval']:.3g}, minimizer status={r['new_status']:g}")
    (outdir / "00_README.txt").write_text("\n".join(lines) + "\n")
    print("\n".join(lines))

    diagnostic_headers = ["Fit", "EDM ref → new", "Minimizer status ref → new",
                          "Finite positive parameter variances ref → new",
                          "2ΔNLL ref → new", "ndf ref → new"]
    diagnostic_rows = [
        [r["label"], f"{r['reference_edmval']:.2g} → {r['new_edmval']:.2g}",
         f"{fmt(r['reference_status'],0)} → {fmt(r['new_status'],0)}",
         f"{r['reference_finite_positive_variance_count']}/{r['reference_parameter_count']} → "
         f"{r['new_finite_positive_variance_count']}/{r['new_parameter_count']}",
         f"{fmt(r['reference_twice_reduced_nll'],1)} → {fmt(r['new_twice_reduced_nll'],1)}",
         f"{fmt(r['reference_ndfsat'],0)} → {fmt(r['new_ndfsat'],0)}"]
        for r in summary
    ]
    has_gof = any(math.isfinite(r.get(f"{prefix}_mcstat_gof_pvalue", float("nan")))
                  for r in summary for prefix in ["reference", "new"])
    if has_gof:
        diagnostic_headers.append("Stored MC-stat-adjusted p(GOF) ref → new")
        for r, d in zip(summary, diagnostic_rows):
            d.append(f"{fmt(r.get('reference_mcstat_gof_pvalue', float('nan')))} → "
                     f"{fmt(r.get('new_mcstat_gof_pvalue', float('nan')))}")
    diagnostic_notes = [
        "<p>The variance check reads the stored parameter variances only; "
        "it does not establish positive definiteness of the full covariance matrix.</p>"
    ]
    if has_gof:
        diagnostic_notes.append("<p>A dash in the p(GOF) column means that the result file "
                                "does not store an MC-stat-adjusted p-value.</p>")
    status_two = [r for r in summary if r.get("new_status") == 2]
    if status_two:
        diagnostic_notes.append("<p>New fits reporting minimizer status 2:</p><ul>")
        for r in status_two:
            valid = (r["new_finite_positive_variance_count"] == r["new_parameter_count"]
                     and r["new_finite_parameter_value_count"] == r["new_parameter_count"])
            small_edm = math.isfinite(r["new_edmval"]) and 0 <= r["new_edmval"] < 1e-6
            interpretation = (
                "The small residual EDM and finite positive fitted variances are consistent "
                "with stopping at numerical precision."
                if valid and small_edm else
                "The stored diagnostics require further convergence checks."
            )
            diagnostic_notes.append(
                f"<li>{html.escape(r['label'])}: {html.escape(r.get('new_minimizer_message', ''))} "
                f"EDM = {r['new_edmval']:.3g}; "
                f"{r['new_finite_positive_variance_count']}/{r['new_parameter_count']} finite positive "
                f"parameter variances. {interpretation}</li>"
            )
        diagnostic_notes.append("</ul>")
        if any(r.get("new_minimizer_success") is False for r in status_two):
            diagnostic_notes.append(
                "<p>The optimizer records success=false for the status-2 results above. "
                "The interpretation based on EDM and fitted variances does not change that recorded flag.</p>"
            )

    completeness = (
        f"<p><strong>Available comparisons: {len(manifest)} of {len(requested_manifest)}.</strong> "
        f"Not yet included: {html.escape(', '.join(item['label'] for item in omitted))}. "
        "The omitted fit has not been used in the tables or plots below.</p>"
        if omitted else
        f"<p>All {len(manifest)} requested comparisons are included.</p>"
    )
    body = ["<h1>W-mass fits with low-mass DY</h1>", completeness,
            "<p>Matched fits of the wide recoil-calibration histograms, before and after adding "
            "the DY 2 &lt; m<sub>μμ</sub> &lt; 10 GeV sample. SR fits use Fisher covariance; "
            "simultaneous extended-ABCD fits use observed covariance. Inflated fits use "
            "MC statistical uncertainties ×1.26 for all simulated processes; k-fold fits use "
            "uninflated MC, two folds, and the reference debiasing settings.</p>",
            "<p>Mass convention: m<sub>W</sub> = 80379 MeV + 100 MeV × massShiftW100MeV. "
            "All differences are with-low-mass minus without-low-mass. These are matched fit differences; "
            "no independent uncertainty is assigned to the difference.</p>",
            table(["Fit", "Reference mW ± σ [MeV]", "With low-mass DY [MeV]", "ΔmW [MeV]", "Δσ [MeV]"], [
                [r["label"], f"{r['reference_mw_MeV']:.3f} ± {r['reference_sigma_MeV']:.3f}",
                 f"{r['new_mw_MeV']:.3f} ± {r['new_sigma_MeV']:.3f}",
                 fmt(r["delta_mw_MeV"], signed=True), fmt(r["delta_sigma_MeV"], signed=True)] for r in summary]),
            '<p><a href="mw_comparison.pdf">Mass comparison PDF</a> · <a href="mw_summary.csv">Mass table CSV</a> · '
            '<a href="nuisance_comparison.csv">All parameter comparisons CSV</a> · '
            '<a href="grouped_impacts.csv">Grouped impacts CSV</a> · '
            '<a href="comparison_manifest.json">Input files</a></p>',
            '<img class="overview" src="mw_comparison.png" alt="W-mass comparison">',
            "<h2>Prefit and postfit distributions</h2>",
            "<p>The simultaneous fits with MC statistical uncertainties ×1.26 have "
            "p<sub>T</sub> stack and ratio plots in all six ABCD regions, for each muon "
            "charge and for the charge sum:</p>",
            '<ul><li><a href="simultaneousFit_withDY2to10/regions.html">With DY 2–10 GeV: labeled six-region gallery</a> '
            '(<a href="simultaneousFit_withDY2to10/">all files</a>)</li>'
            '<li><a href="simultaneousFit_withoutDY2to10/regions.html">Without DY 2–10 GeV: matching reference gallery</a> '
            '(<a href="simultaneousFit_withoutDY2to10/">all files</a>)</li></ul>',
            prefit_yields_section(outdir / "prefit_yields/prefit_region_yields.json"),
            mcstat_power_section(outdir / "mcstat_power/lowmass_mcstat_power.json"),
            "<h2>Fit diagnostics</h2>",
            "<p>EDM and the recorded minimizer status are shown for each matched fit.</p>",
            table(diagnostic_headers, diagnostic_rows),
            "\n".join(diagnostic_notes),
            "<h2>Pulls, constraints, and impacts</h2>",
            "<p>Pull = (postfit − prefit value)/prefit σ; constraint = postfit σ/prefit σ. "
            "Unconstrained parameters have no normalized pull or constraint. Tables list selected theory, "
            "recoil, and background parameters plus the largest pull changes. Full results are in the CSV. "
            "Global impacts are in MeV; correlated group impacts need not add in quadrature.</p>"]
    for pair in pairs:
        key, label = pair["key"], pair["label"]
        rows = [r for r in nuisance_rows if r["key"] == key]
        keyed = {r["parameter"]: r for r in rows}
        largest = sorted([r for r in rows if np.isfinite(r["delta_pull"])], key=lambda r: abs(r["delta_pull"]), reverse=True)
        selected = list(dict.fromkeys([n for n in IMPORTANT if n in keyed] + [r["parameter"] for r in largest[:12]]))
        body += [f"<h3>{html.escape(label)}</h3>",
                 f'<p><a href="{key}/">All plots</a> · '
                 f'<a href="{key}/pulls_and_global_impacts_{POI}.html">Interactive pulls and impacts</a> · '
                 f'<a href="{key}/pulls_and_global_impacts_{POI}_absPullDiff.html">Largest pull changes</a> · '
                 f'<a href="{key}/global_impacts_grouped_{POI}.pdf">Grouped impacts PDF</a></p>',
                 table(["Parameter", "Reference pull ± constraint", "New pull ± constraint", "Δpull", "Global impact ref → new [MeV]"], [
                    [n, f"{fmt(keyed[n]['reference_pull'],signed=True)} ± {fmt(keyed[n]['reference_constraint'])}",
                     f"{fmt(keyed[n]['new_pull'],signed=True)} ± {fmt(keyed[n]['new_constraint'])}",
                     fmt(keyed[n]["delta_pull"],signed=True),
                     f"{fmt(keyed[n]['reference_global_impact_MeV'])} → {fmt(keyed[n]['new_global_impact_MeV'])}"] for n in selected])]
    (outdir / "report.html").write_text(
        '<!doctype html><html><head><meta charset="utf-8"><title>W-mass low-mass DY comparison</title>'
        '<style>body{font:16px system-ui,sans-serif;max-width:1450px;margin:2em auto;padding:0 1em;color:#222}'
        'table{border-collapse:collapse;margin:1em 0;font-size:14px}th,td{padding:.45em .7em;border-bottom:1px solid #ddd;'
        'text-align:right}th:first-child,td:first-child{text-align:left}thead{background:#eee}a{color:#005b9a}'
        '.overview{max-width:100%;width:1000px}h2{margin-top:2em}</style></head><body>' + "\n".join(body) + '</body></html>\n')
    output_tools.write_logfile(str(outdir), "comparison", args=args,
                               meta_info={"fit_pairs":manifest,
                                          "report_fit_selection": report_selection,
                                          "prefit_yields_source": str(outdir / "prefit_yields/prefit_region_yields.json")
                                          if (outdir / "prefit_yields/prefit_region_yields.json").is_file() else None,
                                          "mcstat_power_source": str(outdir / "mcstat_power/lowmass_mcstat_power.json")
                                          if (outdir / "mcstat_power/lowmass_mcstat_power.json").is_file() else None},
                               wd=str(REPO))


if __name__ == "__main__":
    main()
