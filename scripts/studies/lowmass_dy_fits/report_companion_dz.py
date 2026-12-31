"""Render the companion-track Δdz cut scan and the prompt-Z check."""
import argparse
import html
import math
from pathlib import Path

import pandas as pd


def table(headers, rows):
    def cells(tag, values):
        return "<tr>" + "".join(f"<{tag}>{html.escape(str(value))}</{tag}>" for value in values) + "</tr>"
    return ('<div class="scroll"><table><thead>' + cells("th", headers) + '</thead><tbody>'
            + "".join(cells("td", row) for row in rows) + "</tbody></table></div>")


def cut_label(cut):
    return f"{cut:g}" if math.isfinite(cut) else "Current veto"


def percent(row, field, uncertainty, digits=2):
    if not math.isfinite(row[field]) or not math.isfinite(row[uncertainty]):
        return "—"
    return f"{100*row[field]:.{digits}f} ± {100*row[uncertainty]:.{digits}f}"


def render(mw_path, z_path, output, chosen, interpret, z_note):
    mw = pd.read_csv(mw_path).set_index(["region","process","dz_max_cm"]).sort_index()
    z = pd.read_csv(z_path).set_index(["sample","charge","isolation","pair_charge","max_abs_delta_dz_cm"]).sort_index()
    cuts = sorted(mw.index.get_level_values("dz_max_cm").unique())

    sources = ["Zmumu0p2to2","Zmumu2to10","Zmumu10to50","Charmonium","Bottomonium"]
    short = ["DY 0.2–2", "DY 2–10", "DY 10–50", "Charmonium", "Bottomonium"]
    scan = []
    for cut in cuts:
        row = [cut_label(cut)]
        for proc in sources:
            row.append(percent(mw.loc["D",proc,cut], "veto_retention", "veto_retention_error", 1))
        for proc in ("W", "Z"):
            signal = mw.loc["D",proc,cut]
            row.append(percent(signal, "rejected_fraction", "rejected_fraction_error", 3))
        scan.append(row)
    sr = table(["Maximum |Δdz| [cm]", *[s+" kept [%]" for s in short],
                "W loss [%]", "Z loss [%]"], scan)
    counts = []
    for proc, label in zip([*sources, "Quarkonia", "W", "Z"], [*short, "All quarkonia", "W", "Z"]):
        baseline = mw.loc["D",proc,math.inf]
        v = mw.loc["D",proc,chosen]
        counts.append([label, f"{int(v.raw_selected):,}", f"{int(baseline.raw_rejected):,}",
                       f"{int(v.raw_rejected):,}", percent(baseline,"rejected_fraction","rejected_fraction_error",3),
                       percent(v,"rejected_fraction","rejected_fraction_error",3)])
    selected_counts = table(["Process","Selected (raw)","Vetoed before (raw)","Vetoed after (raw)",
                             "Vetoed before [%]","Vetoed after [%]"],counts)

    rows = []
    regions = [("Bx","Pass","0–20"),("B","Pass","20–40"),("D","Pass","≥40"),
               ("Ax","Fail","0–20"),("A","Fail","20–40"),("C","Fail","≥40")]
    for reg, isolation, mt in regions:
        row = [reg, isolation, mt]
        for proc in ("DY<10","Quarkonia"):
            v = mw.loc[reg,proc,chosen]
            row.append(percent(v, "veto_retention", "veto_retention_error", 1))
        for proc in ("W", "Z"):
            b, v = mw.loc[reg,proc,math.inf], mw.loc[reg,proc,chosen]
            row.extend([f"{int(v.raw_rejected)} / {int(b.raw_rejected)}",
                        percent(v, "rejected_fraction", "rejected_fraction_error", 3)])
        rows.append(row)
    regional = table(["Region","Isolation","W mT [GeV]", "DY <10 kept [%]", "Quarkonia kept [%]",
                      "W vetoed / previously vetoed (raw)","W loss [%]",
                      "Z vetoed / previously vetoed (raw)","Z loss [%]"],rows)

    controls = []
    for iso, sign in [("pass","OS"),("pass","SS"),("fail","OS"),("fail","SS")]:
        rows = []
        for cut in cuts:
            row = [cut_label(cut)]
            for charge in ("plus","minus"):
                for sample in ("data","dy"):
                    a = z.loc[sample,charge,iso,sign,cut]
                    row.append(percent(a,"retention","retention_err",1))
            rows.append(row)
        controls.append(f'<h3>{sign}, isolation {iso}</h3>' + table(["Maximum |Δdz| [cm]",
                        "μ+ data [%]","μ+ DY [%]","μ− data [%]","μ− DY [%]"],rows))

    z_rates = []
    for charge, label in (("plus","μ+"), ("minus","μ−")):
        for pair_charge in ("OS","SS"):
            row = [label, pair_charge]
            for sample in ("data","dy"):
                before = z.loc[sample,charge,"pass",pair_charge,math.inf]
                after = z.loc[sample,charge,"pass",pair_charge,chosen]
                row.extend([percent(before,"rejected_fraction","rejected_fraction_err",4),
                            percent(after,"rejected_fraction","rejected_fraction_err",4)])
            z_rates.append(row)
    z_rates_table = table(["Isolated Z leg","Pair","Data before [%]","Data after [%]",
                           "DY before [%]","DY after [%]"], z_rates)

    plots = []
    for charge, label in (("plus", "μ+"), ("minus", "μ−")):
        stem = f"dz_{charge}_OS"
        if (output.parent / (stem+".pdf")).is_file():
            plots.append(f'<figure><a href="{stem}.pdf"><img width="420" src="{stem}.png" alt="|Δdz|, isolated {label}, OS"/></a>'
                         f'<figcaption>{label} · <a href="{stem}.pdf">PDF</a> · <a href="{stem}.log">Plot log</a></figcaption></figure>')
    plot_section = ('<h3>Closest OS companion in longitudinal impact parameter</h3>'
                    '<p>Among isolated legs rejected by the current veto, each leg enters once at the smallest |Δdz| of its eligible OS companions. Each sample is normalized to its own vetoed legs.</p>'
                    '<div style="display:flex;flex-wrap:wrap">' + ''.join(plots) + '</div>') if plots else ''
    page = f"""<!doctype html><html lang="en"><meta charset="utf-8"><meta name="viewport" content="width=device-width,initial-scale=1">
<title>Track Δdz in the loose-muon veto</title>
<style>body{{max-width:1180px;margin:2rem auto;padding:0 18px;font:16px/1.5 system-ui;color:#172735}}a{{color:#145c84}}th,td{{text-align:right;white-space:nowrap;padding:6px 11px;border-bottom:1px solid #ddd}}th{{background:#edf3f5}}table{{border-collapse:collapse;margin:1rem 0 2rem}}.scroll{{overflow-x:auto}}</style>
<h1>Can longitudinal track compatibility reduce W and Z signal loss?</h1>
<p>{html.escape(interpret)}</p>
<h2>W signal region</h2>
<p>In the nominal W signal region (passing isolation and mT ≥40 GeV), “kept” is the percentage of the current background rejection retained. W and Z loss is the percentage of all selected signal events rejected. W and Z include direct muon and tau decays with generated boson mass above 50 GeV. Errors are MC statistical and account for nested event selections. The 10–50 GeV column uses dimuon DY.</p>{sr}
<h3>Event counts in the W signal region at |Δdz| &lt;{chosen:g} cm</h3>
<p>The same four files per process enter both columns. Counts are unweighted. Percentages use the nominal MC event weights.</p>{selected_counts}
<h2>Six W analysis regions at |Δdz| &lt;{chosen:g} cm</h2>
<p>Raw signal counts refer to the files processed. The adjacent loss percentages use nominal event weights. In regions with very few rejected signal events the raw counts show the statistical reach of the scan.</p>{regional}
<h2>Cross-check in prompt Z candidates</h2>
<p>{html.escape(z_note)}</p>
<p>For each isolated, trigger-matched Z leg, the following fractions use all eligible legs as the denominator. The after column includes |Δdz| &lt;{chosen:g} cm. Data are observed counts before background subtraction, while pole DY uses nominal simulation weights.</p>{z_rates_table}
{plot_section}<h3>Fraction of the original veto retained</h3><p>The following threshold tables use previously vetoed legs as the denominator. Both Z legs are excluded from the companion search.</p>{''.join(controls)}
<h2>Track and pair definitions</h2>
<p>A candidate must pass loose ID, have KF pT &gt;3 GeV and |η| &lt;2.4, and form a pair with ΔR &lt;1.0 and mass &lt;12 GeV. A W event is vetoed if any OS companion satisfies these cuts and the Δdz cut on that same pair. The Z study tests OS and SS separately.</p>
<p>Both values of <code>Muon_dz</code> are signed longitudinal impact parameters of the PAT muon best track at the first reconstructed primary vertex, in cm. Its common z coordinate cancels in the difference. Track resolution and the projection from the transverse reference point still enter. Prompt pairs, underlying-event tracks from the same collision and pileup close in z can all satisfy the cut. The measurement does not classify the origin of a companion. <a href="https://github.com/WMass/cmssw/blob/267efac48a26c27343fa54117e8237efc374f848/PhysicsTools/NanoAOD/python/muons_cff.py#L202-L205">NanoAOD definitions</a> · <a href="https://github.com/WMass/cmssw/blob/267efac48a26c27343fa54117e8237efc374f848/PhysicsTools/PatAlgos/plugins/LeptonUpdater.cc#L96-L100">Best-track reference</a></p>
<p><a href="../261209_Z_KF_companion_mt/report_no_dz.html">Full Z data/MC calibration before the Δdz cut</a> · <a href="../261209_Z_KF_companion_veto/report_no_dz.html">Pass/fail mass spectra</a> · <a href="../261209_KF_companion_veto/report.html">Original W cut scan</a></p></html>"""
    output.write_text(page)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("mw", type=Path)
    parser.add_argument("z", type=Path)
    parser.add_argument("output", type=Path)
    parser.add_argument("--cut", required=True, type=float)
    parser.add_argument("--interpretation", required=True)
    parser.add_argument("--z-note", required=True)
    args = parser.parse_args()
    render(args.mw, args.z, args.output, args.cut, args.interpretation, args.z_note)
