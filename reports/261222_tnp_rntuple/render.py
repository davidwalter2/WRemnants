"""Make the public WMass low-pT pilot report from the validation snapshot."""
import csv
from html import escape
import json
from pathlib import Path

data = json.loads(Path("checks.json").read_text())
labels = {"SingleMuon": "SingleMuon H", "MuOnia": "MuOnia F", "DY": "DY PDFExt"}
modes = {"2": "pT > 2", "1": "pT > 1", "all": "No cut"}
idx = list(labels)
assert set(data) == set(labels)
totals = {row["sample"]: int(row["events"]) for row in csv.DictReader(
    Path("../261220_tnp_audit/costs.csv").open())}
scenarios = {
    "SingleMuon F–H": {"SingleMuon": totals["SingleMuon F–H"]},
    "Z nominal": {"DY": totals["Z nominal"]},
    "Z PDFExt": {"DY": totals["Z PDFExt"]},
    "SingleMuon + Z nominal": {"SingleMuon": totals["SingleMuon F–H"], "DY": totals["Z nominal"]},
    "SingleMuon + both Z samples": {"SingleMuon": totals["SingleMuon F–H"],
                                    "DY": totals["Z nominal"] + totals["Z PDFExt"]},
    "MuOnia F–H": {"MuOnia": totals["MuOnia standard"]},
}
def project(sample_counts, mode, field):
    return sum(v * data[s][mode][field] for s, v in sample_counts.items())

def table(headings, rows):
    h = "".join(f"<th scope='col'>{escape(h)}</th>" for h in headings)
    body = "".join("<tr>" + "".join(f"<td>{escape(str(val))}</td>" for val in row)
                   + "</tr>" for row in rows)
    return f'<div class="wrap"><table><thead><tr>{h}</tr></thead><tbody>{body}</tbody></table></div>'

pilot = []
for sample in idx:
    for k, name in modes.items():
        v = data[sample][k]
        pilot.append((labels[sample], name, f"{v['Track_per_event']:.1f}",
                      f"{v['events_bytes_per_event']/1000:.2f}", f"{v['track_bytes_per_event']/1000:.2f}",
                      f"{v['ip_bytes_per_event']/1000:.2f}", f"{1000*v['TotalLoopCPU_s_per_input']:.0f}",
                      f"{v['file_bytes']/1e6:.2f}"))
psize = table(["Input", "Track cut [GeV]", "Tracks/event", "Events kB/evt", "Track kB/evt",
               "New IP kB/evt", "CPU ms/evt", "File MB"], pilot)
out = []
for name, sc in scenarios.items():
    record = {"sample": name, "events": sum(sc.values())}
    for mode in modes:
        record["event_TB_"+mode] = round(project(sc, mode, "events_bytes_per_event")/1e12, 3)
        record["loop_core_h_"+mode] = round(project(sc, mode, "TotalLoopCPU_s_per_input")/3600)
    out.append(record)
with open("estimates.csv", "w", newline="") as f:
    writer = csv.DictWriter(f, fieldnames=out[0].keys())
    writer.writeheader()
    writer.writerows(out)
pscale = table(["UL16 postVFP", "Events [M]", "2 GeV [TB]", "1 GeV [TB]", "Uncut [TB]", "1 GeV [core-h]"],
               [(v["sample"], f'{v["events"]/1e6:.2f}', *(f'{v["event_TB_"+k]:.2f}' for k in modes),
                 f'{v["loop_core_h_1"]:,}') for v in out])
counts = []
ips = []
for sample in idx:
    ref = data[sample]["1"]
    checks = ref["ip_checks"]
    match = checks["loose_3to5"]
    counts.append([labels[sample], f'{ref["Track_3to8"]:,}', f'{ref["Track_outside24"]:,}',
                   f'{ref["Muon_n"]:,}', ref["Muon_outside24"], checks["below_3"],
                   ref["MergedStandAloneMuon_pt_bins"]["<1"], f'{match["matched"]}/{match["muons"]}'])
    agree = [v for key,v in checks.items() if key.startswith("matched_") and isinstance(v,dict)]
    assert len(agree) == 4
    sa = checks["standalone"].values()
    ips.append([labels[sample], agree[0]["n"], sum(x["nonzero"] for x in agree),
                sum(x["selected"] - x["matched"] for x in sa),
                sum(sum(x["mismatch"].values()) for x in sa),
                *(f'{checks["geometry_"+key]["p99_abs_cm"]*1e4:.3f}' for key in ("dxyPV","dzPV","dxyBS","dzBS"))])
pcounts = table(["Input", "Tracks 3–8", "Tracks |η| > 2.4", "Muons", "Muons |η| > 2.4",
                 "Muons < 3", "Merged SA < 1", "Matched 3–5"], counts)
pips = table(["Input","Inner pairs","IP differences","SA unmatched","SA differences","dxyPV","dzPV","dxyBS","dzBS"],ips)
migrations = []
for sample in idx:
    for row in data[sample]["all"]["ip_checks"]["inner_below_2_for_loose_3to8"]:
        migrations.append((labels[sample], f'{row["Muon_pt"]:.3f}', f'{row["Track_pt"]:.3f}',
                           f'{row["Muon_standalonePt"]:.3f}', f'{row["Muon_eta"]:.3f}',
                           f'{row["Muon_dxybs"]:.4f}', "yes" if row["Muon_highPurity"] else "no"))
pmig = table(["Sample", "Muon pT", "Inner pT", "SA pT", "Muon η", "Muon dxybs [cm]", "High purity"], migrations)
headline = out[4]
previous = [data[s]["2"]["vs_ttree"] for s in idx]
def total(k):
    return sum(r[k] for r in previous)
matched = {k: sum(data[s]["1"]["ip_checks"]["loose_3to5"][k] for s in idx) for k in ("matched","muons")}
by_cut = []
for k, label in modes.items():
    v = [data[s][k]["ip_checks"] for s in idx]
    by_cut.append((label, *(sum(r["loose_3to5"][field] for r in v) for field in ("muons", "matched")),
                   *(sum(r["loose_3to8"][field] for r in v) for field in ("muons", "matched")),
                   sum(r["matched_muons"] for r in v), sum(r["inner_muons"] for r in v)))
pmatch = table(["Track cut [GeV]", "Loose 3–5", "Matched 3–5", "Loose 3–8", "Matched 3–8",
                "All matched", "All with inner track"], by_cut)
trig = ""
if Path("trigger_checks.json").exists():
    diagnostic = json.loads(Path("trigger_checks.json").read_text())
    rows = []
    for name, result in diagnostic.items():
        if "both" in result:
            rows.append((name, result["path"], result["baseline_any"],
                         result["muon"], result["track"],result["both"]))
    mask_counts = table(["MuOnia F path", "Fired", "Standard any", "Test muon", "Test track", "Test both"], rows)
    trig = f"""<h2>Separate 2016 MuOnia trigger test</h2>
    <p>Each row counts events passing that path. The standard configuration keeps no trigger
    object for the eight Track2 events. A separate 1 GeV trial adds the three final mass filters to
    the muon object bits and retains trigger tracks with the same labels. The two objects are
    counted separately. Both legs in the same event do not establish which pair passed.</p>{mask_counts}
    <p>The existing IsoMu24 and IsoTkMu24 object kinematics agree between the two jobs.
    The test uses temporary bits 11–13 and track ID 91. These are local conventions for this study.
    The trigger requires a track. Check for bias in the denominator before measuring efficiency.
    <a href="trigger_checks.json">Trigger checks</a></p>"""
html = f"""<!DOCTYPE html><html lang="en"><head><meta charset="utf-8">
<meta name="viewport" content="width=device-width, initial-scale=1">
<title>WMass | Low-pT T&amp;P RNTuple pilot</title>
<style>
body{{font:16px/1.52 system-ui,sans-serif;color:#162b3c;background:#f5f8fb;margin:0}}
main{{max-width:1060px;margin:auto;padding:2.4rem 4vw 4rem}}
h1,h2{{line-height:1.17;letter-spacing:-.025em}} h1{{font-size:clamp(2rem,4vw,3rem);margin:.5rem 0 1.1rem}}
h2{{font-size:1.34rem;margin-top:2rem}} p{{max-width:90ch}}
.kicker{{font-weight:650;font-size:.86rem;letter-spacing:.06em;color:#116265}}
.note{{background:#e0f2ed;border-left:4px solid #17785f;padding:.85rem 1.1rem}}
.wrap{{overflow:auto}} table{{width:100%;border-collapse:collapse;background:white;font-size:.91rem;font-variant-numeric:tabular-nums}}
td,th{{padding:.53rem .56rem;border-bottom:1px solid #d9e2ea;text-align:right;white-space:nowrap}}
td:first-child,th:first-child{{text-align:left}}th{{background:#193c51;color:#fff}} tr:nth-child(even){{background:#edf3f7}}
code{{font-size:.9em}} a{{color:#005a82}} small{{color:#40586a}}
</style></head><body><main><div class="kicker">CMS WMass · UL16 postVFP · 22 December 2026</div>
<h1>How far to lower the track threshold?</h1>
<p class="note"><b>Keep all reconstructed muons and standalone tracks. Use pT &gt; 1 GeV for general tracks.</b>
For a veto starting at 3 GeV, the 1 GeV choice leaves room to measure migrations and sidebands.
For SingleMuon plus both Z samples, the compressed event payload extrapolates to
<b>{headline['event_TB_1']:.2f} TB</b> at 1 GeV, versus {headline['event_TB_2']:.2f} TB at 2 GeV and
{headline['event_TB_all']:.2f} TB with no cut. No additional |η| selection is needed.</p>
<p><a href="pilot.csv">Pilot CSV</a> · <a href="estimates.csv">Extrapolations</a> · <a href="checks.json">Detailed checks</a> ·
<a href="../261220_tnp_audit/report.html">Sample and replica audit</a></p>
<h2>Nine direct RNTuple jobs</h2>
<p>Each sample uses the same 1,000 input events three times. Only the general-track selection varies.
PAT and NANO run together from AOD or AODSIM. The storage columns measure compressed Events pages.
Track includes its four new impact parameters (IP). New IP sums the four new fields across all five
collections and overlaps with Track. Total file sizes include fixed overhead.</p>
{psize}
<h2>Full input extrapolation</h2>
{pscale}
<p>Decimal kB, MB and TB. The 1 GeV CPU column scales loop CPU on the pilot worker.
The loop figure excludes part of startup. It includes some conditions loading and first-event costs.
It excludes tape recalls, retries and any production safety margin.
They are sensitive to pileup and kinematics in a single file. DY PDFExt stands in for nominal Z.
The Υ Pt5 AODSIM samples were tape-only at the last replica check. No Υ output size was measured.
The <a href="../261220_tnp_audit/costs.csv">earlier capacity estimates</a> include Υ.</p>
<h2>Acceptance at the 1 GeV setting</h2>
{pcounts}
<p>Columns give object counts and pT in GeV. The last column matches loose muons with inner tracks
in 3 ≤ pT &lt; 5 GeV to general tracks by event and TrackExtra key. SA means standalone.
The probe tables have no explicit |η| cut. The standard WRemnants veto keeps |η| &lt; 2.4 at analysis time.
Reconstruction, the separate IsoTrack collection and trigger objects have their own selections.</p>
<h2>Track matching across all 3,000 events</h2>
{pmatch}
<p>At 1 GeV, {matched["matched"]:,} of {matched["muons"]:,} loose muons with an inner track in the 3–5 GeV
bin have a stored track. This bookkeeping check cannot determine the efficiency to reconstruct a muon.
All three modes have the same event IDs and agree for the checked muon and standalone fields and
the shared general-track fields above the common threshold.</p>
<p>Loose muons in 3–8 GeV with inner tracks at or below 2 GeV in the uncut sample are listed below.
The 4.57 GeV SingleMuon candidate had a 1.52 GeV inner track and a different best track.
It fails both high purity and the current |dxybs| &lt; 0.05 cm requirement. A track threshold
can affect matching even when the corresponding muon would fail the veto selection.</p>
{pmig}
<p>The earlier 2 GeV TTree trial used the standard muon selection and had {total("previous_muons"):,} muons.
Matching by event, stored pT, loose ID and both TrackExtra keys found {total("missing_original_muons"):,} missing
and {total("added_muons"):,} additional muons with the new selection. At the same 2 GeV track threshold,
general-track pT and keys and all three standalone pT arrays agree with that trial.</p>
<h2>Impact parameters</h2>
<p>All five collections carry signed distances in cm. The muon uses its best track.
<code>dxyPV</code> and <code>dzPV</code> use the first vertex from the Nano PV source.
<code>dxyBS</code> follows the beam line at track vz. <code>dzBS</code> uses (x0, y0, z0).
Coordinates and slopes are in <code>BeamSpot</code>. Legacy <code>Track_dxy</code> and
<code>Track_dz</code> refer to the origin. Retain <code>Muon_dxybs</code> for the exact existing veto cut.</p>
{pips}
<p>Inner pairs have a matched TrackExtra and an inner best track. Differences count unequal saved
values across the four IP fields. The SA check compares merged rows to their raw or updated source,
including pT. The last four columns show 99th-percentile absolute differences in µm when recomputing
from stored track and reference coordinates at pT ≥ 3 GeV, |η| &lt; 2.4 and transverse separation
below 1.5 mm. Angles and coordinates have finite storage precision. Standalone parameters describe
a local track direction and should not be interpreted as propagated tracker measurements.</p>
{trig}
<h2>Before scaling up</h2>
<p>In WRemnants the veto uses corrected charge and momentum, loose ID, beamspot dxy, and
a configurable standalone threshold. Define the 3 GeV numerator explicitly before measuring it.
The T&amp;P production has no CVH refit. The MuOnia paths need independent validation of tag matching
and probe trigger bias. The nine main trials leave trigger and generator selections unchanged.
DY had the same begin-run LHERunInfoProduct warnings as the previous TTree test.
The RNTuple contains weight columns. This study did not validate the weight values.</p>
<p><small>CMSSW_16_0_11 · WMass/cmssw ad92f0685323 plus low-pT changes · WMassNanoProduction ec0d7c4 plus
low-pT changes · New producer built separately over NanoV15_v1.5 runtime with updated Python · 4 threads/job ·
Inputs cached in worker RAM · No production tag.</small></p></main></body></html>"""
Path("report.html").write_text(html)
