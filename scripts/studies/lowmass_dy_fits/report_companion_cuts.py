"""Render the W efficiencies CSV as a compact HTML table."""
import csv
from pathlib import Path
import sys

base = Path(sys.argv[1])
with (base / "efficiencies.csv").open() as stream:
    rows = list(csv.DictReader(stream))

labels = {"none": "Both cuts", "mass": "ΔR < 1 only",
          "dR": "mμμ < 12 GeV only", "both": "Neither cut"}
tables = []
for region, process, title in [
    ("D", "W", "W signal region"),
    ("D", "Wmunu", "W signal region, direct W → μν only"),
    ("inclusive", "W", "All six W analysis regions combined"),
]:
    group = [r for r in rows if r["process"] == process and r["region"] == region]
    lines = []
    for r in group:
        eff = f'{float(r["efficiency_pct"]):.4f} ± {float(r["efficiency_err_pp"]):.4f}'
        loss = f'{float(r["loss_pp"]):.4f} ± {float(r["loss_err_pp"]):.4f}' if r["dropped"] != "none" else "—"
        lines.append(f'<tr><td>{labels[r["dropped"]]}</td><td>{eff}</td><td>{loss}</td>'
                     f'<td>{int(r["raw_rejected"]):,}</td><td>{int(r["raw_extra"]):,}</td></tr>')
    tables.append(f"""<h2>{title}</h2><p>{int(group[0]["raw_selected"]):,} simulated events before the veto.</p>
<div><table><thead><tr><th>Pair cuts retained</th><th>Efficiency (%)</th><th>Extra loss (pp)</th>
<th>Vetoed</th><th>Extra vetoed</th></tr></thead><tbody>{''.join(lines)}</tbody></table></div>""")

(base / "report.html").write_text("""<!doctype html><html lang="en"><meta charset="utf-8">
<meta name="viewport" content="width=device-width, initial-scale=1">
<title>W efficiency of the low-mass dimuon veto</title>
<style>body{max-width:960px;margin:2rem auto;padding:0 1rem;color:#183047;font:16px/1.5 system-ui}
div{overflow:auto}table{width:100%;border-collapse:collapse;font-variant-numeric:tabular-nums}
td,th{white-space:nowrap;padding:.5em;text-align:right;border-bottom:1px solid #dae1e8}
td:first-child,th:first-child{text-align:left}th{background:#eaf2f5}h2{margin:1.4em 0 0}p{margin:.6em 0}
a{color:#006181}</style><h1>W efficiency of the low-mass dimuon veto</h1>
<p>2016 post-VFP MC · NanoAOD v15 · WRemnants 464905d6 · 32 files per charge and decay mode</p>
<p>The reference veto rejects events with at least one opposite-sign loose muon satisfying
p<sub>T</sub> &gt; 3 GeV, |η| &lt; 2.4 and |Δd<sub>z</sub>| &lt; 0.2 cm, with ΔR &lt; 1 and
m<sub>μμ</sub> &lt; 12 GeV for that same pair. Only the last two cuts vary.
Removing a condition allows more pairs to trigger the veto.</p>
<p>The denominator is the pre-veto W selection with muon p<sub>T</sub> of 26–58 GeV and
LHE W mass above 50 GeV. The signal region requires relative isolation below 0.15 and
m<sub>T</sub> ≥ 40 GeV. Both W charges and the τ → μ channel are included unless indicated.</p>
""" + "".join(tables) + """
<h2>How to read the tables</h2>
<p>The efficiency uses nominal weights with each sample normalized to its cross section.
Extra loss is the fraction of the pre-veto sample rejected only by the wider veto, in percentage points.
Uncertainties are MC statistical, computed from squared weights for each subset and its complement.
Counts are unweighted. The reference decision was checked against the production veto event by event,
and pre-veto weighted yields were checked against the nominal templates in all six regions.</p>
<p>The original v9 files were unavailable during this study. The v15 sample uses the standard v15
track refit and correction settings. Use the within-sample differences for the comparison.</p>
<p><a href="efficiencies.csv">All six regions and individual W samples (CSV)</a>
 · <a href="../261210_KF_companion_dz/report.html">Earlier v9 study of the longitudinal cut</a></p></html>
""")
