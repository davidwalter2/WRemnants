#!/usr/bin/env python3
"""Render the reviewed December 18 snapshot using the Python standard library."""
from datetime import datetime
import json
from pathlib import Path

data = json.loads(Path(__file__).with_name("snapshot.json").read_text())
central = data["central"]
scans = central["scans"]
legacy = data["legacy_b"]
scan = data["gen_scan"]
prod = data["production"]
cache = datetime.fromisoformat(data["cache_utc"]).strftime("%d %B %Y at %H:%M UTC")
gh = "https://github.com/WMass/WMassNanoProduction"
pr = "https://github.com/WMass/cmssw/pull"
mz = "https://mattermost.web.cern.ch/cms-w-mass/pl"
g, h, mc = (prod[lane] for lane in ("Run2016G", "Run2016H", "MC"))
good_data = sum(v["files"]["finished_events"] for v in (g, h))
good_mc = mc["files"]["finished_events"]
recall = sum(v["blocks"].get("recall", 0) for v in prod.values())
prompt = {k: scans["pt8toInf"][k] + scans["pt0to8"][k] for k in scans["data"]}
assert not prod["Run2016FpostVFP"]["tasks"]
assert data["gensim_sha256"] == "97586ae52823b16aeebdf433d1da8cc97f614862f161f4082e4f58457844b0dd"


def number(n):
    return f"{n:,}"


def row(label, *values):
    return "<tr><th>" + label + "</th>" + "".join(f"<td>{v}</td>" for v in values) + "</tr>"


def sample_row(label, sample):
    d = scans[sample]
    return row(label, *(number(d[k]) for k in ("files", "events", "selected")))


def status_row(label, v, owner):
    jobs = v["jobs"]
    counts = v["blocks"]
    block_split = f'{counts.get("disk", 0)} + {counts["recall"]}' if counts else "MC"
    done = f'{jobs.get("finished", 0):,} / {sum(jobs.values()):,}' if jobs else "No task"
    return row(label, owner, block_split, done, number(jobs.get("failed", 0)) if jobs else "—",
               number(v["files"].get("finished_events", 0)))


def extra(v):
    return sum(n for k, n in v["files"].items() if k.endswith("_events") and k != "finished_events")


def tag_rows():
    return "\n".join(row(f"<code>{tag}</code>", number(v["files"]), number(v["events"]))
                     for tag, v in central["nano"].items() if "Calib" not in tag)


print(f"""<!doctype html>
<html lang="en"><head><meta charset="utf-8"><meta name="viewport" content="width=device-width, initial-scale=1">
<title>J/ψ unfolding inputs · UL16 postVFP</title>
<style>
*{{box-sizing:border-box}}
body{{margin:0;background:#f7f9fc;color:#142b40;font:16px/1.55 system-ui,sans-serif}}
main{{max-width:1020px;margin:auto;padding:2rem clamp(1rem,4vw,3rem) 4rem;background:white}}
h1,h2,h3{{line-height:1.25;letter-spacing:-.025em}} h1{{font-size:clamp(1.9rem,5vw,2.6rem);margin:.45rem 0}}
h2{{font-size:1.5rem;margin:2rem 0 .7rem;border-top:1px solid #bfd0df;padding-top:1.3rem}}
h3{{font-size:1.1rem;margin:1.4rem 0 .4rem}}
p{{margin:.65rem 0}}a{{color:#075ea4;text-underline-offset:3px}}
.top{{font-size:.85rem;font-weight:650;color:#396079;letter-spacing:.07em}}
.lead{{background:#e9f7f3;border-left:4px solid #08776c;padding:1rem 1.2rem}}
.scroll{{overflow-x:auto;margin:.75rem 0}}
table{{width:100%;border-collapse:collapse;font-size:.92rem;font-variant-numeric:tabular-nums}}
th,td{{text-align:right;padding:.6rem;border-bottom:1px solid #dce4eb;white-space:nowrap}}
th:first-child,td:first-child{{text-align:left;white-space:normal}}
thead th{{color:#234b6d;background:#edf3f8}}tbody th{{font-weight:550}}
li{{margin:.55rem 0}}ul,ol{{padding-left:1.35rem}}
code{{font: .89em/1.45 ui-monospace,monospace;overflow-wrap:anywhere;color:#254767}}
.path{{display:block;margin:.4rem 0;background:#f0f4f7;padding:.5rem .8rem}}
.note{{color:#455d72;font-size:.91rem}}summary{{cursor:pointer;font-weight:600;color:#075e95}}
details{{margin:1rem 0}}@media print{{main{{padding:0}}a{{color:inherit}}h2,h3{{break-after:avoid}}tr{{break-inside:avoid}}}}
</style></head><body><main>
<div class="top">CMS · UL2016 POSTVFP · 18 DECEMBER 2026</div>
<h1>J/ψ → μμ unfolding inputs</h1>
<p class="note">Charmonium F, G and H · <a href="{gh}/issues/51">Production #51</a> ·
<a href="https://submit.mit.edu/~pmlugato/alca_prod/">Live monitor</a> ·
<a href="../261210_jpsi/">December 10 inclusive fit</a> · <a href="#paths">Storage paths</a></p>
<p class="lead"><strong>Use the existing central sample to develop the separation.</strong>
The previous fit has {scans['data']['selected']:,} data candidates. A common
<code>TkAlJpsiMuMu</code> response for prompt and displaced production still needs inclusive b → J/ψ X simulation,
a decision on prompt radiation and feed-down, and a validated displacement observable.</p>

<h2>What the existing analysis can use</h2>
<p>The central UL16 ALCARECO has a complete NanoV15 v1p2 conversion. The table compares stored events with
the actual December 10 WRemnants selection. Selected counts are unweighted rows before any background subtraction.</p>
<div class="scroll"><table><thead><tr><th>v1p2 default</th><th>Files</th><th>Stored events</th><th>Selected</th></tr></thead><tbody>
{sample_row("Charmonium F postVFP, G, H", "data")}
{sample_row("Nominal prompt, Pt0to8", "pt0to8")}
{sample_row("Nominal prompt, Pt8toInf", "pt8toInf")}
{row("Nominal prompt, total", *(number(prompt[k]) for k in ("files", "events", "selected")))}
{row("Legacy b → J/ψ X, v3, X stream", number(legacy["files"]), number(legacy["merged_events_20260810"]), "Different skim")}
</tbody></table></div>
<p>There are {central["lumi"]["certified"]:,} certified lumisections with {central["lumi"]["recorded_fb"]:.4f} fb⁻¹
recorded in the central Charmonium sample. Trigger availability and prescales need their own check.
The selection requires <code>HLT_Dimuon20_Jpsi</code>, exactly two high-purity opposite-sign tracks,
p<sub>T</sub>(μ) &gt; 1 GeV, |η| &lt; 2.4 and |d<sub>xy</sub>(beam spot)| &lt; 0.05 cm on each leg,
p<sub>T</sub>(μμ) ≥ 20 GeV, |y| &lt; 2.4 and 2.9 &lt; m(μμ) &lt; 3.3 GeV.</p>
<p>The trigger accepts both production mechanisms. The current response has one J/ψ signal across
six p<sub>T</sub> bins and four |y| bins, with four helicity coefficients in each bin.
<code>JPsiFeedIn</code> accounts for migration from outside the truth region.
Heavy-flavour decays to a real J/ψ also peak in the mass spectrum and need their own response.
The existing <a href="../261210_jpsi/jpsi_unfolded_summary.json">fit summary</a> is inclusive.</p>
<p><strong>Check ancestry even in nominal prompt MC.</strong>
The central Pt8toInf production is documented locally as Pythia with PHOTOS.
In 2,000 events from one v1p2 Pt8toInf file, I found χ<sub>c</sub> and ψ(2S) parents, status-746 muon daughters
and a few J/ψ records with B mesons as immediate parents. The check does not measure the b fraction after selection.
The current truth code matches muons to J/ψ without classifying the J/ψ ancestry.</p>
<p>The legacy inclusive b sample has real HLT simulation in v3. It keeps the older <code>TkAlJpsiX</code> stream.
Its filter requires p<sub>T</sub>(J/ψ) &gt; 6 GeV and both muons above 3.8 GeV. The custom Nano exposes
B⁺ → J/ψ K⁺ vertices. Use it to test displaced shapes only after checking the skim bias.
The two Nano versions, the merged files and the original production represent the same MC.</p>

<h2>What is running in the mZ campaign</h2>
<p><strong>{good_data:,} data and {good_mc:,} prompt MC events</strong> in finished jobs with readable
MuMu headers at the {cache} snapshot. The table counts the submitted disk partitions only for data.</p>
<div class="scroll"><table><thead><tr><th>ALCARECO</th><th>Contact</th><th>Disk + recall blocks</th><th>Finished / jobs</th><th>Failed</th><th>MuMu events</th></tr></thead><tbody>
{status_row("F postVFP", prod["Run2016FpostVFP"], "Havyn")}
{status_row("G", g, "Pietro")}
{status_row("H", h, "Havyn")}
{status_row("Prompt MC v2", mc, "Elisabetta")}
</tbody></table></div>
<p class="note">The monitor cache includes {extra(g):,} more G events and {extra(mc):,} more MC events from jobs
outside the finished set. These have been excluded. Counts check job IDs, directory entries and cached ROOT headers.
They do not certify lumisections, event uniqueness or full file readability.</p>
<p><strong>Data.</strong> The <a href="{gh}/issues/51#issuecomment-7427465134">G submission</a> and
<a href="{gh}/issues/51#issuecomment-7597635130">H validation</a> cover part of the 2016 RAW inputs.
The plan assigns {recall} blocks to recall. I found no corresponding recall jobs in the monitor.
The official Run F postVFP mask uses certified sections of runs 278769, 278801–278805 and 278808, excluding 278770.
Use the MuMu stream once. The X stream overlaps it and the finished pairs have matching event counts.</p>
<p><strong>Prompt MC.</strong> All {mc['tasks']} v2 tasks appear in the monitor. The plan calls for 1.1 billion generated
events and about 150 million stored. The submitted configuration has hard-scatter p<sub>T</sub> ≥ 8 GeV, a J/ψ above 8 GeV
and an opposite-sign final-state muon pair with each p<sub>T</sub> above 0.5 GeV and |η| &lt; 2.5.
The hard processes select direct J/ψ. The decay uses Pythia radiation and omits the requested PHOTOS treatment
and the full χ<sub>c</sub> and ψ(2S) feed-down model. No approved replacement was visible at the audit date.</p>
<p>Both sides use the MuMu path from <a href="{pr}/54">CMSSW #54</a>. The
<a href="{pr}/61">data update</a> changes X. The loose MuMu skim accepts either charge combination
in 2.7–3.4 GeV. A direct ψ(2S) → μμ measurement would require a different mass window.
Production #51 ends at ALCARECO. I found <a href="{gh}/issues/41">review pilots</a>
for the <a href="{pr}/55">new Nano format</a>, with no complete #51 Nano dataset.</p>
<h2>What the mZ group is considering</h2>
<p>On December 16 the group <a href="{mz}/33tx14jxeffupf6mzm7p1bhwfw">requested PHOTOS</a> for resonance
decays and <a href="{mz}/axy14ok443b4xfe61megegag8w">disabling overlapping Pythia radiation</a>.
The discussion also <a href="{mz}/bpgjeoki6byw7e6oasik8jyf3a">proposed prompt feed-down</a>
and shared the <a href="{mz}/eikrectcwpyy5equckc1d7p4jy">W fragments with instructions to remove the hard single-muon filter</a>.
The latter matters because p<sub>T</sub>(μμ) ≥ 20 GeV accepts pairs where neither muon reaches 20 GeV.</p>
<p><strong>Inclusive b → J/ψ X is in preparation.</strong> The December 17 working plan includes MuMu for
displaced dimuons and X for exclusive B studies, with MC truth and a separate HLT stage. It proposes the
CMS <code>BPH-RunIISummer20UL16GEN-00017</code> fragment with the anti-Λ<sub>b</sub> fix and EvtGen PHOTOS.
Verify the radiation settings against the prompt choice. The filter, target, production owner and submission venue
were still open. Dedicated B⁺ → J/ψ K⁺ and other exclusive samples can help B-channel studies. They cannot
supply the inclusive mixture on their own.</p>
<div class="scroll"><table><thead><tr><th>GEN filter study</th><th>J/ψ p<sub>T</sub></th><th>Both μ p<sub>T</sub></th><th>Accepted / generated</th><th>Efficiency</th></tr></thead><tbody>
{row("Original", "&gt; 6 GeV", "&gt; 3.8 GeV", f'{scan["original"]:,} / {scan["generated"]:,}', f'{scan["original"]/scan["generated"]:.2%}')}
{row("Looser test", "&gt; 4 GeV", "&gt; 2.5 GeV", f'{scan["loose"]:,} / {scan["generated"]:,}', f'{scan["loose"]/scan["generated"]:.2%}')}
</tbody></table></div>
<p class="note">Both cuts were evaluated on the same GEN scan with a b ancestor, |η(J/ψ)| &lt; 3 and |η(μ)| &lt; 2.52.
These efficiencies precede HLT, reconstruction and the ALCARECO skim. Even the looser option removes part of
the low-p<sub>T</sub> partner region accepted by the existing analysis.</p>

<h2>Decisions before a two-component unfolding</h2>
<ol>
<li><strong>Preserve angular acceptance.</strong> Check the low-p<sub>T</sub> leg, migrations across the pair threshold
and truth coverage in p<sub>T</sub>, |y| and decay angle before fixing the inclusive b filter.
Use a small full-chain sample to size MC from selected counts in the least populated bins.
The <a href="{gh}/issues/45">W prompt</a> and <a href="{gh}/issues/53">requested W nonprompt</a>
samples use a hard single-muon filter. They are the targets for transferring the corrections.</li>
<li><strong>Keep a lifetime observable.</strong> In a common Nano step, fit the dimuon secondary vertex and retain
the chosen primary vertex, uncertainties and signed pseudo-proper decay length
<em>ℓ = m<sub>J/ψ</sub> (r<sub>SV</sub> − r<sub>PV</sub>)<sub>T</sub> · p<sub>T</sub> / |p<sub>T</sub>|²</em>.
Fit mass and displacement jointly in kinematic bins. Alternatively validate a two-track impact-parameter template.
Check the efficiency of the existing 0.05 cm cut for b decays before imposing it in the fit.</li>
<li><strong>Model triggers and truth separately.</strong> Start with the existing dimuon trigger. Treat any displaced
paths separately because they sculpt lifetime. Check prescales, resolution and primary-vertex assignment.
Trace each matched J/ψ through its ancestors to identify b decays including cascade decays. Retain prompt feed-down
in the prompt component. Verify that pruning preserves ancestry and that the truth definition handles each FSR model.
Save differential truth denominators before the ALCARECO selection or derive an equivalent validated efficiency.</li>
<li><strong>Validate closure.</strong> Compare central and new prompt samples on common certified data and common phase space.
Resolve the radiation and feed-down mismatch before combining corrections. Check prompt and nonprompt injection and recovery
separately, including the effect of missing angular regions. Evaluate W-specific isolation in the W samples.</li>
</ol>

<h2 id="paths">Where to read the samples</h2>
<p>Unless an absolute path is given, the paths below are relative to <code>/ceph/submit/data/group/cms/store/</code>.
Different reconstructions of the same data overlap. Choose one version per analysis.</p>
<h3>Central ALCARECO and complete NanoV15 v1p2</h3>
<code class="path">data/Run2016{{F,G,H}}/Charmonium/ALCARECO/TkAlJpsiMuMu-21Feb2020_UL2016-v1/</code>
<code class="path">mc/RunIISummer20UL16RECO/JPsiToMuMu_{{Pt0to8,Pt8toInf}}-pythia8/ALCARECO/TkAlJpsiMuMu-106X_mcRun2_asymptotic_v13{{-v2,_ext1-v3}}/</code>
<p>Prefer the validated v1p2 outputs or original DBS files. Some older local MC repacks had corruption.
The following tags are under <code>group/zmass/NanoAOD/</code>. Inserting <code>Calib</code> immediately
after <code>TkAlJpsiMuMu</code> selects the calibration variant with the same event totals.</p>
<div class="scroll"><table><thead><tr><th>Nano tag</th><th>Files</th><th>Events</th></tr></thead><tbody>
{tag_rows()}
</tbody></table></div>
<h3>Current ALCARECO campaign</h3>
<code class="path">group/zmass/JpsiAlca_2016PostVFP_full_20261201/</code>
<p>Use <code>Run2016G/pietro/</code>, <code>Run2016H/havyn/</code> and <code>MC/emanca/v2/b001…b014/</code>.
The planned F directory is <code>Run2016FpostVFP/havyn/</code>. Match MuMu files to finished job IDs before use.</p>
<h3>Review samples for Nano development</h3>
<code class="path">group/zmass/NanoAOD/Charmonium/NanoV15JpsiAlcaReviewR3{{,Calib}}DataPostVFP_v1p4/</code>
<code class="path">group/zmass/NanoAOD/JPsiToMuMu_Pt8_Pythia8_UL2016Review/NanoV15JpsiAlcaReviewR3MCPostVFP_v1p3/</code>
<p>In the v1p2 examples I found HLT decisions, primary vertices, track impact parameters and errors, and MC GenPart.
R3 adds relinked muon IDs, L1 decisions and TrigObj. Neither inspected calibration Dimuon table contains a signed
decay length with uncertainty. The R3 pilot predates the final software changes.</p>
<h3>Legacy production and previous fit</h3>
<code class="path">mc/inclusive_btojpsix_2016postvfp_v3_merged/<br>mc/inclusive_btojpsix_2016postvfp_v3_NanoAOD{{,_v2}}/</code>
<code class="path">/ceph/submit/data/user/p/pmlugato/mz/alcareco/full_2016postvfp/charmonium/{{Run2016F_postVFP,Run2016G,Run2016H}}/</code>
<code class="path">data/Run2016{{F,G,H}}/Charmonium/NanoAOD/{{BtoJpsiK,BtoJpsiK_v2}}/</code>
<code class="path">/ceph/submit/data/user/d/david_w/Unfolding/histmaker_results/261210_jpsi/</code>
<p>Legacy X uses an earlier event format. The newer <a href="{pr}/56">B⁺ Nano workflow</a> is specific to
the exclusive channel. The existing fit directory contains the inclusive skims, luminosity, generator reference
and <code>fit_v2</code> response.</p>
<h2>Verification</h2>
<p class="note">Central counts agree with the November 2 DAS comparison, the current WRemnants discovery list and 50 scan
logs. The empty calibration catalogs reported in G and H concern runs with no events in those files.
The legacy b MC total is the August 10 merged ROOT entry count from <code>verify_merge_v3.py</code>.
The Nano v2 job summaries sum to {legacy["nano_summary_sum"]:,}. In three paired examples, the ROOT entries
matched between ALCARECO and Nano (2,552, 2,674 and 2,465) while all three summaries undercounted.
Use ROOT entries for yields. The full Nano event count has not been revalidated.
The new campaign counts join the monitor cache, CRAB job states and output directory listings.
The submitted GEN configuration matches the payload manifest (SHA-256 <code>{data["gensim_sha256"]}</code>).</p>
<p class="note">See <a href="{gh}/pull/31">central Nano production</a>,
<a href="{pr}/51">central Nano content</a>, <a href="{pr}/54">new ALCARECO</a>,
<a href="{pr}/55">new Nano content</a> and <a href="{gh}/issues/51">campaign scope</a>.
The proposed B sample reflects the December 17 working plan and generator scan. It is separate from #53.</p>
</main></body></html>""")
