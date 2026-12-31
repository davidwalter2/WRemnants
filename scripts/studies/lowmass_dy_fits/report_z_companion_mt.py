"""Report Z companion rejection versus W-like mT, isolation and pair charge."""
import argparse
import html
import json
import math
from pathlib import Path

import pandas as pd


def table(headers, rows):
    def tr(tag, vals):
        return '<tr>'+''.join(f'<{tag}>{html.escape(str(v))}</{tag}>' for v in vals)+'</tr>'
    return '<div class="scroll"><table><thead>'+tr("th",headers)+'</thead><tbody>'+''.join(tr("td",r) for r in rows)+'</tbody></table></div>'


def pm(val, err, digits):
    if not math.isfinite(val) or not math.isfinite(err):
        return "—"
    return f"{val:.{digits}f} ± {err:.{digits}f}"


def leg(q):
    return "μ+" if q=="plus" else "μ−"


def window(lo, hi):
    return f"≥{lo:g}" if hi==float("inf") else f"{lo:g}–{hi:g}"


def signal_factors(rates):
    selected = rates[(rates.mass_window == "60_120") & (rates.binning == "inclusive")]
    rows = []
    for row in selected.itertuples():
        rows.append([leg(row.charge), row.isolation, row.sign,
                     pm(100*row.dy_fail_fraction, 100*row.dy_fail_fraction_error, 4),
                     pm(row.survival_sf, row.survival_sf_error, 6)])
    return table(["Tested leg", "Isolation", "Pair", "Rejected in Z MC [%]",
                  "Survival efficiency, data / MC"], rows)


def template_checks(out):
    fits = pd.read_csv(out/"template_checks.csv")
    inclusive = fits[(fits.binning == "inclusive") & (fits.sign == "OS")]
    rows = []
    for (charge, iso), group in inclusive.groupby(["charge", "isolation"], sort=False):
        group = group.set_index("method")
        cells = []
        for method in ("MC subtraction", "5_GeV", "linear sidebands"):
            estimate = group.loc[method]
            cells.append(pm(100*estimate.failure_data, 100*estimate.failure_data_err, 3))
        rows.append([leg(charge), iso, *cells])
    return table(["Tested leg", "Isolation", "Nominal OS rejected [%]",
                  "Floated Z-mass templates [%]", "Linear sidebands [%]"], rows)


def report(out, note, background_note, mt_note, public_dir=None):
    rates=pd.read_csv(out/"veto_rates.csv")
    pairs=pd.read_csv(out/"os_ss_comparison.csv")
    tests=pd.read_csv(out/"constancy.csv")
    info = json.loads((out/"rates_metadata.json").read_text())
    max_dz = info.get("max_abs_delta_dz_cm")
    dz_label = f" · |Δdz| &lt;{max_dz:.2f} cm" if max_dz is not None else ""
    dz_definition = (f"The same KF companion must have |Muon_dz[tag] − Muon_dz[companion]| "
                     f"&lt;{max_dz:.2f} cm. Both impact parameters use the first primary vertex."
                     if max_dz is not None else "")
    compare = ""
    if (out/"dz_retention.csv").is_file():
        fractions = pd.read_csv(out/"dz_retention.csv")
        fractions = fractions[(fractions.mass_window == "60_120") & (fractions.binning == "inclusive")]
        comparison_rows = []
        for (charge, iso, sign), group in fractions.groupby(["charge", "isolation", "sign"]):
            group = group.set_index("sample")
            comparison_rows.append([leg(charge), iso, sign,
                                    *[pm(100*group.loc[proc,"retention"], 100*group.loc[proc,"retention_error"], 2)
                                      for proc in ("subtracted", "dy")]])
        compare = ("<h2>Effect of longitudinal track compatibility</h2>"
                   "<p>Entries give the fraction of legs rejected by the original veto that still fail after the "
                   "Δdz requirement. The uncertainties include the overlap between the nested selections.</p>"
                   + table(["Tested leg", "Isolation", "Pair", "Veto retained in data − bkg [%]",
                            "Veto retained in Z MC [%]"], comparison_rows))
    tables=[]
    for scheme in ("inclusive","wlike"):
        sub=rates[(rates.mass_window=="60_120") & (rates.binning==scheme)]
        both=pairs[(pairs.mass_window=="60_120") & (pairs.binning==scheme)]
        rows=[]
        for q in ("plus","minus"):
            for iso in ("pass","fail"):
                group=sub[(sub.charge==q)&(sub.isolation==iso)]
                for low in sorted(group.mt_low.unique()):
                    pool=group[group.mt_low==low].set_index("sign")
                    os,ss=pool.loc["OS"],pool.loc["SS"]
                    match=both[(both.charge==q)&(both.isolation==iso)&(both.mt_low==low)].iloc[0]
                    rows.append([leg(q),iso,window(low,os.mt_high),
                                *[pm(100*v.subtracted_fail_fraction,100*v.subtracted_fail_fraction_error,3) for v in (os,ss)],
                                pm(match.subtracted_os_over_ss,match.subtracted_os_over_ss_error,2),
                                *[pm(v.failure_ratio,v.failure_ratio_error,2) for v in (os,ss)]])
        tables.append(table(["Leg","Isolation","W-like mT [GeV]","OS rejected [%]","SS rejected [%]",
                             "OS / SS in data − bkg","OS data / MC","SS data / MC"], rows))
    labels = {"subtracted_fail_fraction":"Rejection in data − bkg",
              "failure_ratio":"Rejection data / MC", "survival_sf":"Survival data / MC"}
    relevant = tests[(tests.mass_window=="60_120") & tests.binning.isin(["fine","wlike"])
                     & (tests.test=="across_mt") & tests.observable.isin(labels)]
    rows = []
    for (q,iso,sign,observable), group in relevant.groupby(["charge","isolation","sign","observable"]):
        fits = group.set_index("binning")
        row = [leg(q), iso, sign, labels[observable]]
        for binning in ("wlike", "fine"):
            result = fits.loc[binning]
            row.extend([f"{result.chi2:.2f} / {int(result.ndof)}", f"{result.p_value:.3g}"])
        rows.append(row)
    constancy = table(["Tested leg","Isolation","Pair","Quantity","3 regions χ² / ndf","p",
                       "Plot bins χ² / ndf","p"], rows)
    panels=[]
    for iso in ("pass","fail"):
        for q in ("plus","minus"):
            for sign in ("OS","SS"):
                name=f"veto_{q}_{iso}Iso_{sign}"
                zoom = f"{name}_zoom"
                detail = (f' · <a href="{zoom}.pdf">mT ≥40 GeV</a>'
                          if (out/f"{zoom}.pdf").is_file() else '')
                panels.append(f'<figure><a href="{name}.pdf"><img src="{name}.png" alt="{leg(q)}, {iso} isolation, {sign}"/></a>'
                              f'<figcaption>{leg(q)} · {iso} isolation · {sign} · <a href="{name}.pdf">PDF</a>{detail} · <a href="{name}.log">Plot log</a></figcaption></figure>')
    w_link = ('<a href="../261210_KF_companion_dz/report.html">W scan with the Δdz requirement</a>'
              if max_dz is not None else '<a href="../261209_Z_KF_companion_veto/mw_working_point.csv">W selection at 12 GeV and ΔR &lt;1.0</a>')
    template_download = '<a href="template_checks.csv">Template fits, sidebands and paired OS−SS differences</a>.'
    full_downloads = ('<a href="veto_rates.csv">Rates and yields</a> · <a href="os_ss_comparison.csv">Paired OS/SS tests</a> · '
                      '<a href="constancy.csv">All constancy tests</a> · <a href="joint_counts.csv">Four-outcome counts</a> · '
                      '<a href="joint_mass_spectra.csv">Joint Z-mass spectra</a> · <a href="mz_dilepton_rejection.hdf5">Framework plot input</a> · ')
    if (out/"dz_retention.csv").is_file():
        full_downloads += '<a href="dz_retention.csv">Conditional Δdz retention</a> · '
    if (out/"coverage_audit.json").is_file():
        full_downloads += '<a href="coverage_audit.json">Input coverage and validation</a> · '
    prior_link = '<a href="report_no_dz.html">Original Z result without the Δdz requirement</a> · ' if max_dz is not None else ''
    content=f"""<!doctype html><html lang="en"><meta charset="utf-8"><meta name="viewport" content="width=device-width,initial-scale=1"><title>Muon veto versus W-like transverse mass</title>
<style>body{{max-width:1180px;margin:2rem auto;padding:0 18px;font:16px/1.55 system-ui;color:#172735}}a{{color:#145c84}}
table{{border-collapse:collapse;white-space:nowrap;margin:1rem 0 2rem}}td,th{{padding:6px 11px;text-align:right;border-bottom:1px solid #ddd}}
th{{background:#edf3f5}}.scroll{{overflow-x:auto}}.gallery{{display:grid;grid-template-columns:repeat(2,minmax(0,1fr));gap:1rem}}
figure{{margin:0 0 1.4rem}}img{{width:100%}}@media(max-width:720px){{.gallery{{grid-template-columns:1fr}}}}</style>
<h1>Does the soft-muon veto depend on W-like transverse mass, isolation or companion charge?</h1>
<p>Z→μμ, 2016 post-VFP · {info["luminosity_fb"]:.2f} fb⁻¹ · ΔR &lt;1 · pair mass &lt;12 GeV{dz_label}</p>
<p>{html.escape(note)}</p>
<h2>Integrated charge comparison</h2>
<p>“Rejected” is the probability of finding at least one companion of the tested sign. OS and SS tests use the same triggered Z legs. The OS / SS uncertainty includes their covariance, including legs that fail both tests. Percentages refer to background-subtracted data. The two rightmost columns divide that rejection probability by the corresponding Z→μμ MC probability.</p>
{tables[0]}<h2>Three W-like transverse-mass regions</h2>{tables[1]}
<p>Errors are statistical and include the squared nominal event weights in the simulated backgrounds. Signed background subtraction can give poorly constrained rates in low-purity bins. The W-like thresholds are 22.5 and 45 GeV. The W selection uses 20 and 40 GeV.</p>
<h2>Correction for signal events that survive the veto</h2>
<p>For each choice of companion charge, the event weight for simulated signal passing the veto is (1 − f<sub>data−bkg</sub>) / (1 − f<sub>DY</sub>), where f is the rejection probability. The OS rows correspond to the proposed W selection. The factors below are integrated over W-like mT.</p>
{signal_factors(rates)}
{compare}
<h2>Rejection versus W-like mT</h2><p>{html.escape(mt_note)}</p>
<p>Each panel uses the WRemnants <code>makeDataMCStackPlot.py</code> entry point with background-subtracted data and Z MC. The final bin includes all events with mT ≥120 GeV.</p>
<div class="gallery">{''.join(panels)}</div>
<h2>Tests of a common value</h2><p>Each fit uses disjoint mT bins within a single charge and isolation category. The uncertainty on a fitted constant uses the per-bin statistical variances with MC sample normalization held fixed. The charge samples overlap and are presented separately.</p>{constancy}
<h2>Sensitivity to the background estimate</h2>
<p>{html.escape(background_note)}</p>
<p>The template fit lets the Z and summed background yields float separately in veto-pass and veto-fail samples, using 5 GeV Z-mass bins. The sideband estimate subtracts 70–80 and 100–110 GeV from 80–100 GeV, correcting for signal leakage with the DY mass shape. Its background estimate assumes a locally linear spectrum. Errors in this table use joint fluctuations of data, DY and background templates. {template_download}</p>
{template_checks(out)}
<h2>Measurement</h2>
<p>Two opposite-sign analysis muons satisfy 26 &lt; pT &lt; 60 GeV, |η| &lt; 2.4 and 60 &lt; m(Z) &lt; 120 GeV. The ordinary third-veto-muon selection applies. For each tested charge we require its single-muon trigger match. Passing isolation means vertex-agnostic relative isolation below 0.15. The other Z leg is unrestricted in isolation. The recoil is calibrated with the tested leg visible and the other leg hidden, then the hidden leg is added to missing transverse momentum for the native <code>mz_wlike</code> transverse mass. Both Z legs are excluded from the companion search. All other KF muons passing loose ID, pT &gt;3 GeV and |η| &lt;2.4 are eligible. OS and SS refer to charge relative to the tested leg.</p>
<p>{dz_definition} In each category we subtract simulated backgrounds from the veto-pass and veto-fail data yields and compare the resulting rejection probability with pole DY simulation. Equivalent OS and SS rates would be consistent with an uncorrelated, charge-symmetric source. Determining the companion’s origin requires additional information.</p>
<p>The earlier few-file W scan gives raw rejected counts and rejection fractions for low-mass DY, quarkonia, W and Z in each of the six W regions at this same working point. {w_link}.</p>
<p>{full_downloads}{prior_link}<a href="../261209_Z_KF_companion_veto/report.html">Pass/fail mass spectra</a> · <a href="../261209_KF_companion_veto/report.html">Original W cut scan</a></p></html>"""
    (out/"report.html").write_text(content)
    if public_dir is not None:
        public_dir.mkdir(parents=True, exist_ok=True)
        (public_dir/"report.html").write_text(content.replace(template_download, "").replace(full_downloads, ""))


if __name__=="__main__":
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument("outdir",type=Path)
    p.add_argument("--note",required=True)
    p.add_argument("--background-note",required=True)
    p.add_argument("--mt-note",required=True)
    p.add_argument("--public-dir", type=Path, help="Also write a figure-browser report with the public links")
    args=p.parse_args()
    report(args.outdir,args.note,args.background_note,args.mt_note,args.public_dir)
