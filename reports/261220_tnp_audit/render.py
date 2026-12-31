"""Render the audit and the rescalable production estimates. No network access."""
from html import escape
from pathlib import Path
import csv, json

def read(name):
    with open(name) as f:
        return list(csv.DictReader(f))
def table(headers, rows):
    return '<div class="scroll"><table><thead><tr>'+''.join('<th>'+escape(s)+'</th>' for s in headers)+'</tr></thead><tbody>'+''.join('<tr>'+''.join('<td>'+escape(str(c))+'</td>' for c in r)+'</tr>' for r in rows)+'</tbody></table></div>'
def number(x):
    return f'{int(x):,}'
def million(n):
    return f'{int(n)/1e6:,.2f}'
def gb(n):
    return f'{int(n)/1e9:,.2f}'

costs=read("costs.csv")
crows=[[r['sample'],million(r['events']),r['input_TB'],number(r['cpu_h_200ms'])+'–'+number(r['cpu_h_300ms'])] for r in costs]
inv=read('inventory.csv')
low=[r for r in inv if '2017G' in r['product']]
main=[r for r in inv if r["product"]=="UL16 TnP"]
def small(p):
    if "SingleMuon" in p:
        return 'SingleMuon '+p.split('/')[-1][-1]
    if 'DYJets' in p:
        return 'DY PDFExt' if 'PDFExt' in p else 'DY 10–50' if '10to50' in p else 'DY nominal'
    return p.split('/')[-3].split('_')[0]
samples=[[small(r['path']),number(r['files']),gb(r['bytes']),f"{float(r['min_track_pt_GeV']):.4f}",number(r['muons_3_to_8'])] for r in main]
lp=[[r['location'], ('DY PDFExt' if 'DYJets' in r['path'] else 'SingleMuon')+' '+r['path'].split('/')[-2][-2:],number(r['files']),gb(r['bytes'])] for r in low]
pilot=json.loads(Path('pilot.json').read_text())
for r in pilot:
    r.pop("source",None)
with open('pilot.csv','w', newline='') as out:
    w=csv.DictWriter(out,fieldnames=list(dict.fromkeys(k for r in pilot for k in r)))
    w.writeheader()
    w.writerows(pilot)
pmap={(r['sample'],r['selection']):r for r in pilot}
prows=[]
for r in pilot:
    if r["sample"]=="mini_timed": continue
    n=r['events']
    cnt=sum(r.get(k,[0,0,0])[2] for k in ['Track_pt','PF_pt','Lost_pt'])
    prows.append([r['sample'] if r['sample']!='DY' else 'DY PDFExt',r['selection']+' GeV',number(cnt),f"{r['loop_cpu']*1000/n:.1f}",f"{r['compressed']/n:.0f}",f"{r['rss']/1000:.2f}"])
mrows=[]
mini_cost=0
for r in pilot:
    if r['sample']!='mini_timed':
        continue
    name=r['selection']
    events={'DY':96424820,'SingleMuon':336430392}[name]
    rate=r['loop_cpu']/r['events']
    mini_cost+=events*rate/3600
    mrows.append([name+' nominal' if name=='DY' else name, number(r["PF_pt"][2]),number(r["Lost_pt"][2]),number(r["Muon_pt"][2]),f"{rate*1000:.2f}",f"{events*rate/3600:,.0f}"])
def payload(s,n):
    r=pmap[s,'2']
    return r['compressed']/r['events']*n
sizeSM=payload('SingleMuon',336462917)
sizeZ=payload('DY',96395066)
sizePDF=payload('DY',297384562)
sizeMu=payload('MuOnia',75419916)
options=''.join(f'<option value="{x["events"]}"'+(' selected' if i==3 else '')+'>'+escape(x['sample'])+'</option>' for i,x in enumerate(costs))
jobs=read('timing.csv')
def metrics(pattern):
    rows=[j for j in jobs if pattern in j['group']]
    ev=sum(int(j['events']) for j in rows)
    cpu=sum(float(j['TotalJobCPU']) for j in rows)
    slots=sum(float(j['NumberOfThreads'])*float(j['TotalJobTime']) for j in rows)
    return [len(rows),number(ev),f"{cpu/ev:.3f}",f"{slots/ev:.3f}",f"{cpu/slots:.0%}"]
hrows=[[name]+metrics(pattern) for name,pattern in [('SingleMuon F','Run2016F'),('SingleMuon G','Run2016G'),('SingleMuon H','Run2016H'),('DY nominal','230925_163232'),('DY PDFExt','230926_085410'),('DY 10–50','230924_060451')]]
yp=read("regeneration.csv")
yrows=[[x["tag"][-3:],x["merged_files"],number(x['events']),x['timed_jobs'],f"{float(x['through_aodsim_estimated_slot_h']):,.0f}"] for x in yp]
page=f"""<!doctype html>
<html lang="en"><head><meta charset="utf-8"><meta name="viewport" content="width=device-width, initial-scale=1">
<title>WMass | Tag-and-probe down to 3 GeV</title>
<style>
:root{{--navy:#14314b;--blue:#005c86;--teal:#006b5d}}
body{{max-width:61rem;margin:auto;padding:2rem 1.2rem 4rem;font:16px/1.55 system-ui,sans-serif;color:var(--navy);background:white}}
p,li{{max-width:84ch}}a{{color:var(--blue);text-underline-offset:3px}}h1{{font-size:clamp(1.9rem,5vw,2.75rem);line-height:1.1;letter-spacing:-.04em;margin:.4em 0}}
h2{{margin:1.7em 0 .4em;padding-top:1em;border-top:2px solid #dae4e9;letter-spacing:-.02em}}h3{{margin:1.4em 0 .3em}}
header,small{{color:#466177}}header{{font-weight:700;letter-spacing:.08em;font-size:.85rem}}
nav{{display:flex;gap:1rem;flex-wrap:wrap;margin-top:1.4rem}}.box{{padding:1.2rem;border-left:4px solid var(--teal);background:#eef8f5;margin:1.25rem 0}}
.scroll{{overflow:auto;margin:1em 0}}table{{border-collapse:collapse;width:100%;font-variant-numeric:tabular-nums;font-size:.925rem}}
th,td{{padding:.55rem .7rem;text-align:right;white-space:nowrap}}td{{border-bottom:1px solid #dfe8ed}}th{{background:var(--navy);color:white}}td:first-child,th:first-child{{text-align:left}}tr:nth-child(even){{background:#f4f7fa}}
code{{font-size:.88em;background:#edf2f6;overflow-wrap:anywhere}}.inputs{{display:flex;gap:.7rem;flex-wrap:wrap}}label{{display:grid;font-size:.85rem;gap:.3rem}}input,select{{font:inherit;padding:.5em;background:white;border:1px solid #789;border-radius:4px}}input{{width:7em}}output{{display:block;margin-top:1rem;font-weight:bold;color:#005547}}.cost tr:nth-child(4),.cost tr:nth-child(5),.cost tr:nth-child(13),.cost tr:nth-child(14){{background:#ddf1eb;font-weight:600}}
@media print{{nav,.inputs,output{{display:none}}.scroll{{overflow:visible}}table{{font-size:8pt}}body{{font-size:10pt}}h2,h3{{break-after:avoid}}tr{{break-inside:avoid}}}}
</style></head><body>
<header>CMS · WMASS &nbsp; / &nbsp; UL2016 POSTVFP &nbsp; / &nbsp; 20 DEC 2026</header>
<h1>Muon tag-and-probe down to 3 GeV</h1>
<p><b>The archived TnP Nano cannot supply the failing track probes.</b> Its general tracks start at 15 GeV. The later 8 GeV selection also misses the threshold. Both samples already contain some low-pT muons. Counting only muons would hide failures.</p>
<div class="box"><b>Start with a tag in SingleMuon and a track probe in the Υ mass window.</b> Use MiniAOD to test the probability that a reconstructed track satisfies the loose companion veto. Validate the denominator against AOD before using it for scale factors. For the original WMass tracking and reconstruction split, run PAT + NANO from AOD or AODSIM. Existing AOD is sufficient for that production. No RAW re-reconstruction is needed for these official parents.</div>
<nav><a href="#choice">Measurement</a><a href="#inventory">Inventory</a><a href="#cost">CPU budget</a><a href="#tests">Pilot results</a><a href="#private">Private Υ</a><a href="#evidence">Evidence</a></nav>
<h2 id="choice">Which efficiency can we measure?</h2>
<p>The target here is <code>hasLowMassDimuon</code> in WRemnants. It looks for a different opposite-sign loose muon with ordinary pT &gt; 3 GeV, |η| &lt; 2.4, |Δdz| &lt; 0.2 cm, ΔR &lt; 1 and pair mass below 12 GeV. The separate <code>select_veto_muons</code> uses corrected momentum, a valid refit and global or tracker requirements. Extending that veto would also require reviewing the refit threshold and standalone selection.</p>
<ul>
<li><b>Track to loose muon.</b> Fit the tag–track resonance peak in pass and fail categories. Keep probes below 3 GeV for migrations. Use charged packed PF candidates and lost tracks with track details, the track pT and direction, and a consistent vertex definition. Resolve duplicates and ambiguous links to slimmed muons, especially at small ΔR. The <a href="https://cmstrackingpog.github.io/trackingvertexing/01-The%20five%20basic%20track%20variables/index.html">CMS tracking guide</a> describes the packed collections. The UL lost-track pass-through is above 2 GeV. The MiniAOD pilot below tests content and speed only.</li>
<li><b>Full efficiency.</b> A track denominator omits muons without a track. The WMass producer uses generalTracks, both standalone collections, their merge and original TrackExtra keys. Sampled MiniAOD lacks these independent collections. Displaced standalone tracks and muon-associated extras do not replace them. AOD restores them. Check standalone acceptance and momentum resolution at 3 GeV, where even a standalone probe can be missing. An event veto also depends on the pair cuts, multiple companions and fakes. Validate the transfer to the event selection in simulation.</li>
<li><b>Configuration.</b> Write general tracks with pT &gt; 2 GeV, as tested here. The 15 GeV standalone exception in the PAT and final muon selection adds otherwise excluded candidates. Review it for standalone-only or non-loose intermediate categories and keep the linked selector consistent. The standalone track tables themselves are uncut. Preserve <code>Track_extraIdx</code> and <code>Muon_innerTrackExtraIdx</code>. Check the tag trigger objects, pair kinematics, preselection and generator content before production.</li>
</ul>
<h3>Trigger and kinematic coverage</h3>
<p>A high-pT SingleMuon tag avoids a requirement on the companion. Use Z events for the high-pT overlap. A Z peak cannot populate the close, low-mass veto selection. The Υ peak can, especially for boosted tags. For example, at pT = 3 GeV and ΔR &lt; 1 the approximate minimum tag pT for Υ(1S) is 27.5 GeV from the massless two-body formula. Check the tag turn-on and isolation bias in this topology.</p>
<p>The two dimuon paths in <code>scripts/histmakers/upsilon_dy.py</code> select the second muon. A candidate for conditional ID in MuOnia is <code>HLT_Mu7p5_Track2_Upsilon</code>. It fired in {pmap['MuOnia','2']['trigger'].get('HLT_Mu7p5_Track2_Upsilon',0)} of the 1,000 pilot events. The 2016 menu requires an online track with pT ≥ 2 GeV, p ≥ 3.5 GeV and at least 8 hits. At 3 GeV, p ≥ 3.5 GeV alone disfavors |η| below about 0.57. Verify run coverage, prescales, tag and probe matching and the online turn-on. Neither this path nor the two-muon paths give unbiased tracking efficiency.</p>
<h2 id="inventory">Where the samples are</h2>
<p><b>CERN EOS</b> · <code>/eos/cms/store/cmst3/group/wmass/w-mass-13TeV/NanoAOD_TnP_v9/Tnp_NanoV9/TNP_newIso/</code></p>
<p>10,867 non-failed ROOT paths, 609.90 GB. The last two columns use the first file in each directory and up to 20,000 events per file. Every checked 2016 sample had zero general tracks in [3, 8) GeV.</p>
{table(['2016 postVFP','Files','GB','Min track pT (GeV)','Muons in [3,8)'],samples)}
<p>SingleMuon lives under <code>SingleMuon/NanoV9DataPostVFP/Run2016{{F,G,H}}</code>. MC uses <code>&lt;primary&gt;/NanoV9MCTagAndProbePostVFP/&lt;timestamp&gt;</code>. H includes 57 recovery filenames and has 1,725 log archives for 1,781 ROOT files. Verify unique events and lumisections before merging. The neighboring <code>AODs/</code> contains 175 ROOT files (876 GB) of unverified coverage. It is excluded from the TnP inventory total.</p>
<p><b>SubMIT</b> · No corresponding 13 TeV postVFP TnP production appeared in the checked shared catalogs. No Υ or MuOnia TnP production appeared in the shared CERN or MIT trees. The regular WMass v9 samples under <code>/scratch/submit/cms/wmass/NanoAOD</code>, v15 under <code>/ceph/submit/data/group/cms/store/group/zmass/NanoAOD</code> and the v1p2 TkAlΥ skims have different content. The latter select already reconstructed candidate pairs. For the UL16 MultiResonanceFilter MC the matching catalog search found ALCARECO only. Use alternative MC for unselected probes.</p>
<h3>Separate 2017G 5.02 TeV low-pileup campaigns</h3>
{table(['Location','Tag','Files','GB'],lp)}
<p>EOS uses <code>w-mass-13TeV/TnPLowPU/</code> and SubMIT uses <code>/ceph/submit/data/group/cms/store/wmass/lowPU_TnP/</code>. These have an 8 GeV track threshold in the checked files. Treat versions as alternatives. The MIT data listing contains 16 fewer files than EOS version 1. Counts alone do not establish completeness. The <a href="inventory.csv">full inventory</a> includes exact directory and example paths.</p>
"""
page+=f"""
<h2 id="cost">Full AOD production budget</h2>
<p><b>Plan for 24,000–36,000 CPU-hours</b> for nominal Z→μμ and SingleMuon, or <b>41,000–61,000</b> including PDFExt. The standard MuOnia plus official Υ Pt5 base campaign adds <b>6,700–10,000 CPU-hours</b>. Some rows are combinations. Use the combined rows once and choose one MuOnia reconstruction.</p>
<div class="cost">{table(['Dataset or combination','Million inputs','Input TB','CPU-hours'],crows)}</div>
<p>DBS counts are before certification, trigger or skim cuts. Nominal Z means MiNNLO H2ErratumFix. The budget uses 0.20 CPU-s/input based on the production logs below, with a 50% planning allowance up to 0.30 for site, sample and release variation. The upper end is a scenario, not a confidence limit. The Υ estimate uses the high-pileup MC rate. It has no dedicated Υ AOD timing. Retries, queueing and tape delays are separate.</p>
<div class="box"><b>Rescale a production</b>
<div class="inputs">
<label>Scope<select id="scope">{options}</select></label>
<label>CPU ms/event<input id="ms" type="number" value="200" min="1" step="1"></label>
<label>Allocated cores<input id="cores" type="number" value="1000" min="1"></label>
<label>CPU use (%)<input id="eff" type="number" value="60" min="1" max="100"></label>
</div><output id="result"></output><small>Wall time assumes continuous allocation. The 60% example is adjustable. Historical utilization varies substantially.</small></div>
<h3>Disk access is the first constraint</h3>
<ul>
<li>SingleMuon F and G WMass AOD and nominal DY AODSIM have only tape listings, about 61.6 TB combined. H has distributed disk fragments. No single disk site showed all files. Check block coverage before recall. PDFExt has a complete disk listing at T1_ES_PIC_Disk. A small PDFExt subset can test the MC workflow without a nominal DY recall.</li>
<li>MuOnia 21Feb2020 UL AOD F/G/H has disk listings at FNAL or Budapest. The 31Aug2023 WMass reprocessing is tape-only. Its event count and reconstruction differ. Choose it if matching the WMass conditions matters. The standard UL sample suffices for an initial workflow check.</li>
<li>Official CP5 Pt5 EvtGen Υ(1S,2S,3S) AODSIM, the three extensions and the alternative YnS are tape-only. The three base samples have complete MiniAODv2 disk listings at CIEMAT. The 2016 SingleMuon, MuOnia and DY MiniAOD datasets also have disk listings. Counts differ slightly between tiers. <a href="parents.csv">Exact DAS names, files, events, bytes and sites</a> are provided.</li>
<li>The official GEN configurations select a central onium (pT above 7 GeV, |η| within 1.4) and an opposite-sign dimuon pair in 8.6–11.4 GeV. There is no explicit 5 GeV cut on each leg. Check turn-on, angular coverage and the number of usable asymmetric pairs before expanding to ext1.</li>
</ul>
<h2 id="tests">What the timing measurements show</h2>
<h3>Production data from the archived 2016 TnP files</h3>
{table(['Campaign','Jobs','Inputs','CPU s/event','Core s/event','CPU use'],hrows)}
<p>150 CRAB FrameworkJobReports covering 12,337,016 inputs sampled with seed 2016, 25 per row. CPU is summed TotalJobCPU divided by total input events. Core time uses eight threads times TotalJobTime. Input and output counts agreed in all sampled jobs. The SingleMuon aggregate is 0.203 CPU-s/event. Scaling the F/G/H and nominal DY rows separately gives about 24,900 CPU-hours and 114,600 occupied core-hours with the old I/O performance. H dominates the difference. Avoid budgeting wall time from CPU alone.</p>
<h3>Paired threshold tests on submit82</h3>
<p>One file each from Run2016H WMass SingleMuon, UL16 PDFExt DY and Run2016F standard MuOnia. The two cuts used the same 1,000 event IDs per sample. The tests used the WMass NanoV15 TnP scripts in CMSSW_16_0_11 with TTree output, four threads, input cached in RAM and only the general-track threshold and documentation changed for the comparison. CPU uses TotalLoopCPU, excluding about 19 seconds of startup per job. The track count includes all charges before tag selection.</p>
{table(['Input','Track cut','Tracks 3–5','CPU ms/event','Event bytes','RSS GB'],prows)}
<p>Lowering the cut cost about 1–2% more CPU in these tests. Small differences at this level can be timing noise. Keeping more tracks has a larger storage cost. Scaling compressed Events baskets from the 2 GeV trials gives about <b>{(sizeSM+sizeZ)/1e12:.2f} TB</b> for SingleMuon + nominal Z, another {sizePDF/1e12:.2f} TB for PDFExt and {sizeMu/1e9:.0f} GB for standard MuOnia. These indicative payload sizes exclude fixed metadata. Pileup, file sizes, MC weights and compression affect them. The same submit82 CPU rates imply about {(336462917*.112783+96395066*.103867)/3600:,.0f} CPU-hours for the main pair on comparable hardware, excluding input staging. Use the grid budget for distributed production.</p>
<h3>What a minimal MiniAOD extraction costs</h3>
<p>3,000 events each from Run2016H WMass MiniAODv2 and nominal UL16 DY MiniAODSIM. A small four-thread CMSSW job writes PF and lost-track candidates with details and track pT &gt; 2, slimmed muon kinematics and loose ID, plus trigger decisions. Counts below are entries at 3 ≤ pT &lt; 5 GeV before matching. The samples are independent of the AOD trials.</p>
{table(['MiniAOD input','PF tracks','Lost tracks','Muons','CPU ms/event','Full sample CPU-h'],mrows)}
<p>The extrapolation is <b>{mini_cost:,.0f} CPU-hours</b> for the stripped-down SingleMuon + nominal DY extraction on similar hardware. Applying the same data and MC rates to standard MuOnia plus the official base Υ MiniAOD samples gives about 140 CPU-hours, or about 95 for MuOnia plus the private Υ. These are processing scales for reading and writing columns. They exclude staging, production-quality track and trigger matching, ID validation, weights and fitting. The tested MiniAOD does not carry the original independent probe tables.</p>
<h2 id="private">The private single-muon-filtered Υ samples</h2>
<p>For boosted tags the 261117 MuFilterPt20 production requires one muon above 20 GeV within |η| &lt; 2.5. The second leg can be soft. The ordinary v9 Nano is present on SubMIT. The merge records list 95 MiniAOD files (430 GB) uploaded to <code>/store/user/dwalter/MC_Production/261117_UpsilonToMuMu_Y{{1,2,3}}S/mini_merged/</code> at T2_US_MIT. Live XRootD and WebDAV checks returned permission errors. The uploads are documented, but current readability is unconfirmed.</p>
{table(['State','Mini files','Events','Timed jobs','Slot-hours to AODSIM'],yrows)}
<p>The job removed <code>reco.root</code> after producing MiniAOD. Without a separate AODSIM archive, recreating this specific sample for a full TnP requires repeating generation through reconstruction. A one-core timing sum over 9,447 usable job logs, scaled to all 10,191,337 accepted events, gives <b>71,103 slot-hours</b> to AODSIM. Add roughly 566–849 CPU-hours for TnP and run it before deleting the temporary AODSIM. These units differ, so do not sum them without a utilization assumption.</p>
<p>As a cross-check, 9,500 successful Condor jobs through the old MiniAOD and ordinary Nano stages used 66,878 CPU-hours and 73,421 slot-hours. The recorded CPU total including repeat attempts reached 130,514 hours, mostly associated with disk quota holds. That repeat work is excluded from the estimate.</p>
<h2 id="evidence">Evidence and limits</h2>
<p><a href="inventory.csv">Inventory</a> · <a href="parents.csv">DAS parents</a> · <a href="costs.csv">Cost scenarios</a> · <a href="timing.csv">CRAB timing sample</a> · <a href="pilot.csv">Pilot measurements</a></p>
<p>Shared WMass and ZMass catalogs were inspected on SubMIT and CERN EOS. This is a directory and representative content audit, without exhaustive checks of personal areas, per-file integrity, duplicate events or luminosity coverage. No full production or recall was requested.</p>
<p>Implementation references include <code>wremnants/production/include/utils.hpp</code>, <code>muon_selections.py</code>, WMass CMSSW <code>PhysicsTools/NanoAOD/python/generalTracks_cff.py</code> and <code>nanoTP_cff.py</code>, plus UL <code>packedPFCandidates_cfi.py</code> and <code>lostTracks_cfi.py</code>. The historical track threshold changed in commits 1299f145fc9 and 66c769e6ce4. The 2016 HLT cross-check used CMSSW_8_0_36_UL_patch1, menu 25ns15e33_v4. See also the <a href="https://twiki.cern.ch/twiki/bin/view/CMSPublic/WorkBookMuonAnalysis">CMS muon analysis guide</a>.</p>
<p><small>Reproducible audit sources and snapshots in WRemnants • reports/261220_tnp_audit. Data volumes use decimal units. Pilot CSV array fields give the total count, minimum pT and 3–5 GeV count in that order.</small></p>
"""
page+="""
<script>
function updateCosts(){
  const field = id => Number(document.getElementById(id).value)
  const cpu = field('scope')*field('ms')/3600000
  const slots = cpu*100/field('eff')
  const fmt = value => value.toLocaleString('en-US',{maximumFractionDigits:1})
  document.getElementById('result').textContent = cpu>0 && field('cores')>0 && field('eff')>0 && field('eff')<=100 ?
  fmt(cpu)+' CPU-hours · '+fmt(slots)+' allocated core-hours · '+fmt(slots/field('cores')/24)+' days' :
  'Enter positive values and CPU use up to 100%.'
}
document.querySelectorAll('input,select').forEach(x=>x.addEventListener('input',updateCosts))
updateCosts()
</script></body></html>
"""
Path("report.html").write_text(page)
