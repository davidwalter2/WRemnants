#!/usr/bin/env python3
"""Summarize the four FWLite filter checks as a single page."""
import json
from pathlib import Path
from html import escape

root = Path(__file__).resolve().parent
jobs = {"MuOniaMini":7975452, "DoubleMuon":7975437, "MuOnia":7975427, "SingleMuon":7975428}
files = {
    "MuOniaMini":"/store/data/Run2016F/MuOnia/MINIAOD/UL2016_MiniAODv2-v1/120000/1FC398E3-D11D-E941-86D1-CD881F5DD908.root",
    "DoubleMuon":"/store/data/Run2016F/DoubleMuon/MINIAOD/UL2016_MiniAODv2-v1/140000/82A17E01-DFFF-C542-85C5-500CF91D3892.root",
    "MuOnia":"/store/data/Run2016F/MuOnia/AOD/21Feb2020_UL2016-v1/40000/5ED92456-FBF7-8642-B63C-A9D13146124B.root",
    "SingleMuon":"/store/data/Run2016H/SingleMuon/AOD/21Feb2020_UL2016_WMass-v3/2430000/A3CEE52A-F0A9-0743-BDEB-7A9C9700B888.root",
}
names = {"MuOniaMini":"Υ · MuOnia MiniAOD","DoubleMuon":"Z · DoubleMuon MiniAOD",
         "MuOnia":"Υ · MuOnia AOD","SingleMuon":"Z · SingleMuon AOD"}
data = {}
row, keys = {}, ""
for sample,j in jobs.items():
    res = json.loads((root / f"iso-{sample}-{j}.json").read_text())
    assert res["sample"] == sample
    res["input"] = files[sample]
    data[sample] = res
    c = res["counts"]
    pp = [c["probe_"+s] for s in ["pre","ecal","hcal","final"]]
    assert pp == sorted(pp,reverse=True) and pp[0]
    assert pp[-1] <= c["probes_with_event_iso_OR"] <= pp[0]
    title = names[sample]
    row[sample] = (f'<tr><th scope="row">{title}</th>' + "".join(f'<td>{v:,}</td>' for v in pp)
                   + f'<td><b>{100*pp[3]/pp[0]:.1f}%</b></td><td>{c["probes_with_event_iso_OR"]:,}</td></tr>')
    for leg in ["HLT_IsoMu24","HLT_IsoTkMu24"]:
        assert c[leg+"_out_of_order"] == 0 and c[leg+"_filter_path_disagreement"] == 0
        keys += f'<tr><th>{title}</th><td>{leg[4:]}</td>'
        keys += "".join('<td>{:,}</td>'.format(c[leg+"_"+s+"_keys"]) for s in ["pre","ecal","hcal","final"])+'</tr>'
assert all(x["filters"] == data["MuOnia"]["filters"] for x in data.values())
labels = "".join(f'<h3>{name}</h3><ol>'+ "".join(f'<li><code>{f}</code></li>' for f in leg)+'</ol>'
                 for name, leg in zip(["IsoMu24","IsoTkMu24"], data["MuOnia"]["filters"]))
ds = "".join(f'<p><b>{names[k]}</b> · {r["counts"]["events"]:,} events · run {", ".join(map(str,r["runs"]))}<br><code>{escape(r["input"])}</code></p>'
             for k,r in data.items())
(root/"hlt_isolation.json").write_text(json.dumps(data,indent=2)+"\n")
d = data["DoubleMuon"]["counts"]
n = d["probe_pre"]
p = d["probe_final"]
e = d["probes_with_event_iso_OR"]
page = f"""<!doctype html><html lang="en"><meta charset="utf-8">
<meta name="viewport" content="width=device-width, initial-scale=1">
<title>Can we separate HLT isolation in Υ and Z events?</title>
<style>
body{{font:16px/1.55 system-ui,sans-serif;margin:2.5rem auto;max-width:950px;padding:0 1em;color:#192e42}}
header{{font-size:.85rem;color:#116f70;font-weight:700;letter-spacing:.08em}}
h1,h2{{line-height:1.18}} h1{{font-size:2em}} h2{{margin-top:1.7em}} a{{color:#005b8d}}
aside{{border-left:4px solid #187875;padding:1em 1.4em;background:#edf6f4}}
div{{overflow:auto}}table{{border-collapse:collapse;width:100%;font-variant-numeric:tabular-nums;font-size:.92rem}}
td,th{{text-align:right;padding:.55em .7em;border-bottom:1px solid #d9e3e7}}
th:first-child{{text-align:left}}thead{{background:#1f425c;color:white}}tbody tr:nth-child(even){{background:#f1f5f7}}
tbody th{{font-weight:500}}code{{overflow-wrap:anywhere}}footer{{font-size:.9em;color:#435e73;margin-top:2em}}
summary{{cursor:pointer;font-weight:600;color:#005b8d}}details{{margin:1em 0}}li{{margin:.4em 0}}
</style>
<header>WMASS · 2016 POSTVFP · 22 DECEMBER 2026</header>
<h1>Measuring online muon isolation in Υ and Z events</h1>
<aside><b>The 2016 trigger records allow a conditional isolation measurement.</b>
For each probe passing either single-muon trigger immediately before isolation, follow that candidate through the ECAL, HCAL and track filters. Count the probe once when either chain succeeds. The results below test feasibility in small samples. They include backgrounds and different probe populations.</aside>
<h2>Probe counts after successive requirements</h2>
<div><table><thead><tr><th>Reference sample</th><th>Before isolation</th><th>ECAL</th><th>HCAL</th><th>Final</th><th>Final / before</th><th>Event OR</th></tr></thead>
<tbody>{row["MuOniaMini"]}{row["DoubleMuon"]}{row["MuOnia"]}{row["SingleMuon"]}</tbody></table></div>
<p>The first two rows use nonisolated dimuon reference triggers. The last two are separate AOD checks. The two Υ files may overlap. The Z control in SingleMuon requires a trigger-matched isolated tag. No rows should be combined.</p>
<p><b>Why match objects?</b> In the DoubleMuon Z sample, {e:,} of {n:,} probes are in events where the single-muon trigger OR fired.
Only {p:,} pass on the matched probe itself. The event decision would overcount by {e-p:,}.</p>
<h2>What the fraction measures</h2>
<p>Within a given reference selection, the total single-muon efficiency is the pre-isolation efficiency times the conditional isolation efficiency. This identity requires the final decision to be a subset of the pre-isolation decision. The hypothesis that pre-isolation efficiency or its data/MC scale factor transfers between Υ and Z requires independent validation.</p>
<p>The Υ reference selects two L3 muons. Nearby muons can share or lose L1 candidates, and the track-isolation algorithm can exclude tracks near other candidates in the same HLT collection. Reference selection can therefore change the isolation distribution. The requirement of an online partner is particularly relevant for events with a missing offline companion.</p>
<p>Before interpreting a difference, extract signal yields in passing and failing categories, treat prompt and nonprompt backgrounds, and compare data with simulation using identical reference filters. Align probe p<sub>T</sub>, η, pileup, offline ID and the offline isolation selection appropriate for the target. Study partner separation, partner p<sub>T</sub> and activity explicitly. For a transfer test, compare the conditional efficiency in simulated Υ events with and without the dimuon reference. Check pre-isolation separately, including L1.</p>
<h2>Selection and reproducibility</h2>
<p>Opposite-sign PF muons with tracker or global status, |η| &lt; 2.4 and p<sub>T</sub> &gt; 3 GeV. Probes have 26 &lt; p<sub>T</sub> &lt; 56 GeV. This check uses loose muons without offline isolation, impact-parameter, promptness, certified-luminosity or W veto cuts. No prescale or kinematic reweighting is applied.</p>
<ul><li><b>Υ</b> &nbsp; Require <code>HLT_Dimuon13_Upsilon</code>, mass 8.5–11.5 GeV and both muons matched to different final-filter candidates. Use the higher-p<sub>T</sub> muon as probe. The trigger applies a dimuon momentum threshold and vertex selection. It has no explicit isolation cut.</li>
<li><b>Z in DoubleMuon</b> &nbsp; Require <code>HLT_Mu30_TkMu11</code>, 81–101 GeV and ΔR ≥ 0.3. Both muons must match the final DZ filter. The tag has p<sub>T</sub> ≥ 33 GeV and must match the 30 GeV L3 filter. No isolated trigger is required on the tag.</li>
<li><b>Z in SingleMuon</b> &nbsp; Use the same mass and separation cuts with a tag of p<sub>T</sub> ≥ 29 GeV matched to IsoMu24 or IsoTkMu24. Both tag assignments can contribute in a two-muon Z event. Probes within an event are correlated.</li>
<li><b>Matching</b> &nbsp; Match within ΔR &lt; 0.1, assigning the object to the nearer offline muon of the pair. Follow the same pre-isolation candidate by index for each single-muon path. At the final stage require the corresponding path to have fired. Combine the two decisions with a logical OR at each stage. A track-isolation-only test uses the HCAL column as denominator.</li></ul>
<details><summary>Object-level consistency checks</summary>
<p>Among reference events the saved filter keys were nested at each step. For each path, having a final object agreed with the HLT decision. The following counts include all trigger objects before offline pair selection.</p>
<div><table><thead><tr><th>Sample</th><th>Path</th><th>Before</th><th>ECAL</th><th>HCAL</th><th>Track</th></tr></thead><tbody>{keys}</tbody></table></div></details>
<details><summary>Filter names for the 2016 menu</summary>
<p>In order, the filters select candidates before isolation, after ECAL isolation, after HCAL isolation and after track isolation. The data were read with CMSSW_16_0_11 from the AOD trigger summary and the unpacked MiniAOD trigger object labels.</p>
{labels}
<h3>Reference filters</h3>
<p>Υ pair &nbsp; <code>hltDisplacedmumuFilterDimuon13Upsilon</code><br>
Z pair &nbsp; <code>hltDiMuonGlb30Trk11DzFiltered0p2</code><br>
Z high-p<sub>T</sub> tag &nbsp; <code>hltL3fL1sMu16orMu25L1f0L2f25L3Filtered30</code></p></details>
<details><summary>CMS input files and runs</summary>{ds}</details>
<footer><p>See the <a href="https://arxiv.org/pdf/2102.04790#page=6">CMS Run 2 muon trigger study, Table 1</a>
for conditional isolation measurements and the CMS lists of <a href="https://opendata.cern.ch/record/cms-30510">MuOnia</a>
and <a href="https://opendata.cern.ch/record/30505">DoubleMuon</a> reference paths.
The online filter definitions were checked against the saved menus and the CMSSW_8_0_36_UL_patch1 GRun configuration.</p>
<p><a href="hlt_isolation.json">Download all counts and filter labels in JSON</a></p></footer></html>"""
(root / "hlt_isolation.html").write_text(page)
