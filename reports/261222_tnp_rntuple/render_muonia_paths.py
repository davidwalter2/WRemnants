#!/usr/bin/env python3
"""Render the event-level MuOnia pilot check. Run beside muonia_paths.py."""
from pathlib import Path
import json
import html

root = Path(__file__).resolve().parent
infile = root / "muonia_paths-7975326.json"
data = json.loads(infile.read_text())
paths = data["paths"]
n = data["events"]
assert n == sum(data["files"].values()) == paths["MuOnia_OR"]["events"]
assert all(0 <= row["iso_OR"] <= row["events"] <= n for row in paths.values())
assert all(0 <= row["high_pt_medium"] <= row["events"] for row in paths.values())
l2name = "HLT_Mu7p5_L2Mu2_Upsilon"
mu25 = "HLT_Mu25_TkMu0_dEta18_Onia"
l2 = data["tag_sa_L2"]
rows = ""
for name, row in paths.items():
    label = html.escape(name)
    rows += (f'<tr><th scope="row">{label}</th><td>{row["events"]:,}</td>'
             f'<td>{row["high_pt_medium"]:,}</td><td>{row["iso_OR"]:,}</td></tr>\n')
pairs = ""
for key, name in [("L2", "Mu7p5 + L2Mu2 Υ"), ("track_OR","Mu7p5 + track Υ (any)"), ("all","All MuOnia")]:
    row = data["tag_sa_"+key]
    pairs += f'<tr><th scope="row">{name}</th>' + "".join(f'<td>{row[k]:,}</td>' for k in
        ["tag_sa","tag_sa_3to5","w_like_kinematics","w_like_kinematics_3to5"]) + "</tr>\n"
out = f"""<!doctype html><html lang="en"><meta charset="utf-8">
<meta name="viewport" content="width=device-width,initial-scale=1">
<title>MuOnia trigger selection • Run2016F</title>
<style>
body{{font:16px/1.55 system-ui,sans-serif;margin:2.5rem auto;max-width:920px;padding:0 1em;color:#192e42}}
header{{font-size:.85rem;color:#116f70;font-weight:700;letter-spacing:.07em}}
h1,h2{{line-height:1.18}} h1{{font-size:2.1em}} h2{{margin-top:1.7em}} a{{color:#005b8d}}
section{{border-left:4px solid #187875;padding:1em 1.4em;background:#edf6f4}}
div{{overflow:auto}}table{{border-collapse:collapse;width:100%;font-variant-numeric:tabular-nums;font-size:0.92rem}}
td,th{{text-align:right;padding:.45em .7em;border-bottom:1px solid #d9e3e7}}
th:first-child{{text-align:left}}thead{{background:#1f425c;color:white}}tbody tr:nth-child(even){{background:#f1f5f7}}
tbody th{{font-weight:500}}code{{overflow-wrap:anywhere}}footer{{font-size:.9em;color:#435e73;margin-top:2em}}
</style>
<header>WMASS · RUN2016F · 22 DEC 2026 · PRELIMINARY</header>
<h1>Which MuOnia events can test the 3 GeV veto?</h1>
<p>Five early v1.6 RNTuples contain {n:,} distinct events. Every event fires at least one of the MuOnia paths listed below.
Trigger overlaps and mass-window counts describe this sample only. They include backgrounds and cannot be interpreted as efficiencies.</p>
<section><b>For the veto, prioritize SingleMuon with an isolated trigger matched to the high-p<sub>T</sub> tag.</b>
This keeps the actual isolation requirement while allowing the second particle to fail reconstruction.
The MuOnia L2 path is useful for a separate tracking check conditional on a muon-system probe.
Of {paths[l2name]["events"]:,} events passing that path, {l2["tag_sa_3to5"]:,} contain a 3–5 GeV standalone candidate
in a broad Υ window. Only {l2["w_like_kinematics_3to5"]} also passes the high tag momentum and close-pair requirements below.</section>
<h2>Standalone candidate counts</h2>
<p>At least one opposite-sign pair with a medium-ID muon tag above 8 GeV and a merged standalone track above 3 GeV.
Both have |η| &lt; 2.4. The pair mass is 8–12 GeV using the muon mass for both legs.
The close selection adds 26 &lt; tag p<sub>T</sub> &lt; 56 GeV and ΔR &lt; 1. Each event counts at most once per column.</p>
<div><table><thead><tr><th>Event selection</th><th>All probes</th><th>3–5 GeV</th><th>Close, all</th><th>Close, 3–5 GeV</th></tr></thead>
<tbody>{pairs}</tbody></table></div>
<p>The test makes no trigger-object match, isolation cut, same-vertex cut, certified-lumi cut or signal fit.
The standalone momentum has finite resolution. These counts do not establish a selected Υ yield.
The close selection tests only part of the W analysis phase space.</p>
<h2>Why the reference trigger matters</h2>
<ul><li><b>Mu7p5 + L2Mu2 Υ</b> uses a double-muon L1 seed and L2 muons. The mass filter combines an L3 tag with
an L2 probe. This avoids requiring an inner track on that probe but samples only probes seen by the online muon system.
A dedicated L2 object and final-filter association are absent from v1.6.</li>
<li><b>Mu7p5 + Track2 Υ</b> requires an online track with p<sub>T</sub> ≥ 2 GeV, total momentum ≥ 3.5 GeV and at least eight hits.
It can check muon ID given an online track. It is sensitive to tracking losses and threshold biases near 3 GeV.</li>
<li><b>Mu25 + TkMu0 Onia</b> requires a high-p<sub>T</sub> online muon and a tracker-muon partner. It can probe
isolation conditional on this topology. It cannot count failures of the common online reconstruction independently.</li></ul>
<h2>Event-level path overlaps</h2>
<p>High-p<sub>T</sub> denotes any medium-ID muon with |η| &lt; 2.4 and 26 &lt; p<sub>T</sub> &lt; 56 GeV.
The isolated OR combines IsoMu24 and IsoTkMu24. The last two columns independently intersect each row with their named requirement.
Rows overlap. The exclusive counts are diagnostics only. Retain overlapping events when selecting a reference path.</p>
<div><table><thead><tr><th>Path or combination</th><th>Events</th><th>With high-p<sub>T</sub> muon</th><th>With isolated OR</th></tr></thead>
<tbody>{rows}</tbody></table></div>
<footer><p><b>Inputs</b> &nbsp; MuOnia Run2016F 21Feb2020 UL2016 v1 AOD, CMSSW_16_0_11, NanoV15_v1.6,
CRAB task 261222_141334. Jobs {", ".join(data["files"])}. Runs {", ".join(map(str,data["runs"]))}.
The sample comes from the first available files at MIT and has no luminosity or prescale weighting.</p>
<p>Trigger definitions checked in CMSSW_8_0_36_UL_patch1 <code>HLTrigger/Configuration/python/HLT_GRun_cff.py</code>
(lines 21568, 22405 and 64800–64804). See the <a href="https://opendata.cern.ch/record/cms-30510">CMS MuOnia path list for G</a>,
<a href="https://arxiv.org/abs/2102.04790">CMS Run 2 muon trigger study</a> and
<a href="muonia_paths.json">counts in JSON</a>.</p></footer></html>"""
(root / "muonia_paths.html").write_text(out)
