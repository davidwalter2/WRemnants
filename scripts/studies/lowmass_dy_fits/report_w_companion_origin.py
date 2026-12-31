"""Build the origin tables, pileup check and paired cut comparison from the W study."""
import argparse
import csv
import hashlib
import html
import shutil
from pathlib import Path
import numpy as np
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import mplhep as hep
from wums import plot_tools, output_tools

hep.style.use(hep.style.ROOT)
HERE=Path(__file__).resolve()
parser=argparse.ArgumentParser(description=__doc__)
parser.add_argument("--base",required=True)
args=parser.parse_args()
base=Path(args.base)
out=base/"plots"
out.mkdir(exist_ok=True)
counts={}
files=[base/"counts.csv"]
if (base/"high.csv").exists():
    files.append(base/"high.csv")
for path in files:
    for row in csv.DictReader(path.open()):
        counts[row["sample"],row["category"]]=np.array([float(row[k]) for k in ("raw","weighted","variance")])

def c(key,g="W"):
    return counts[g,key]

def y(key,g="W"):
    return c(key,g)[1]

def fraction(a,b):
    p=a[1]/b[1]
    e=np.sqrt((1-p)**2*a[2]+p*p*max(b[2]-a[2],0))/b[1]
    return p*100,e*100

def ratio(a,b,digits=2):
    p,e=fraction(a,b)
    return f"{p:.{digits}f} ± {e:.{digits}f}"

def amount(a):
    return f"{a[1]:,.0f} ± {np.sqrt(a[2]):,.0f}"

def write(name,rows):
    with (out/(name+".csv")).open("w") as f:
        w=csv.DictWriter(f,fieldnames=rows[0])
        w.writeheader()
        w.writerows(rows)

def save(fig,name):
    plot_tools.save_pdf_and_png(str(out),name,fig=fig)
    meta={f.name:hashlib.sha256(f.read_bytes()).hexdigest() for f in files}
    meta.update({p.name:p.read_text() for p in HERE.parent.glob("*w_companion_origin.*") if p.suffix in (".py",".hpp",".sh")})
    output_tools.write_logfile(str(out),name,args=args,wd=str(HERE.parents[3]),meta_info=meta)
    plt.close(fig)

def table(headers,rows):
    return ('<div class="scroll"><table><thead><tr>'+''.join(f'<th>{h}</th>' for h in headers)+
        '</tr></thead><tbody>'+''.join('<tr>'+''.join(f'<td>{x}</td>' for x in r)+'</tr>' for r in rows)+'</tbody></table></div>')

def pic(name,alt):
    return f'<figure><a href="{name}.pdf"><img loading="lazy" src="{name}.png" alt="{alt}"></a><figcaption>{alt} · <a href="{name}.pdf">PDF</a> · <a href="{name}.log">log</a></figcaption></figure>'

def pair(figures):
    return '<div class="pair">'+''.join(pic(*f) for f in figures)+'</div>'

channels={"W":"W inclusive","Wdirect":"W → μν","Wtau":"W → τ → μ","DY":"DY below 10","Y":"Υ(1S–3S)","DYhigh":"DY 10–50"}
flow=[]
for g,label in channels.items():
    a,s,p,r,f=[c(k,g) for k in ("all","standard","afterStandard","rejected","survive")]
    np.testing.assert_allclose(a,s+r+f)
    np.testing.assert_allclose(p,r+f)
    np.testing.assert_allclose(r,c("cut_baseline",g))
    flow.append([label,f"{a[0]:,.0f}",f"{a[1]:,.0f}",amount(s),ratio(s,a,4),amount(r),ratio(r,p,4),f"{f[1]:,.0f}"])
origins={"c":"Charm","b":"Bottom incl. cascades","unmatched":"Unmatched","promptPair":"Extra prompt pair","onium":"Quarkonium",
         "otherPrompt":"Other prompt","secondary":"Other secondary","tau":"Prompt τ","gamma":"Explicit γ parent","Z":"Explicit Z parent","light":"π or K"}
def cause(stage,z):
    if z=="promptPair": return c(stage+"_extraPair_prompt")
    if z=="otherPrompt": return c(stage+"_prompt")-c(stage+"_extraPair_prompt")
    return c(stage+"_"+z)
originRows=[]
originCSV=[]
for z,label in origins.items():
    a,s,p,r=[c(k+"_"+z) for k in ("has","firesStandard","post","firesLow")]
    s0,r0=cause("standard",z),cause("rejected",z)
    originRows.append([label,f"{a[1]:,.0f}",ratio(s,a) if a[1]>0 else "—",f"{p[1]:,.0f}",ratio(r,p) if p[1]>0 else "—",
                       f"{s0[1]:,.0f} ({100*s0[1]/y('standard'):.1f}%)",f"{r0[1]:,.0f} ({100*r0[1]/y('rejected'):.1f}%)"])
    originCSV.append(dict(origin=z,initial=a[1],standard_fired=s[1],after_standard=p[1],low_fired=r[1],
                     standard_attributed=s0[1],standard_stat=s0[2]**.5,standard_raw=int(s0[0]),
                     low_attributed=r0[1],low_stat=r0[2]**.5,low_raw=int(r0[0])))
for stage in ("standard","rejected"):
    np.testing.assert_allclose(sum(cause(stage,z) for z in origins),c(stage))
write("origin",originCSV)

# Estimate the broad unmatched contribution with a local density in |delta dz|.
purows=[]
for k in ("near","middle","far"):
    a=c("standardPU_tail")
    b=c("standardPU_"+k)
    s=a+.3*b
    s[2]=a[2]+.69*b[2]  # tail includes the sideband
    r=c("side_"+k)*.2
    r[2]*=.2
    purows.append([{"near":"0.3–1.3","middle":"0.5–1.5","far":"1.3–2.3"}[k],amount(s),
                   f"{100*s[1]/y('standard'):.1f}%",amount(r),f"{100*r[1]/y('rejected'):.1f}%"])
fig,axes=plt.subplots(1,3,figsize=(14,4.7))
fig.subplots_adjust(wspace=.38)
rates=[]
for i,(stage,title) in enumerate([("standard","Standard veto"),("noDz","Low mass before Δdz cut"),("rejected","Low mass after Δdz cut")]):
    ax=axes[i]
    for k,color,marker in [("unmatched","#535f70","o"),("matched","#007b60","s")]:
        xs=[]; ys=[]; es=[]
        for j in range(2,8):
            a=c(f"pu{j}_{stage}_{k}")
            b=c(f"pu{j}_"+("all" if not i else "post"))
            val,e=fraction(a,b)
            rates.append(dict(stage=stage,source=k,pu_low=5*j,pu_high=5*j+5,per_million=val*1e4,stat=e*1e4))
            xs.append(j*5+2.5)
            ys.append(1e4*val)
            es.append(1e4*e)
        ax.errorbar(xs,ys,xerr=2.5,yerr=es,color=color,fmt=marker,ms=5,label=k.capitalize(),capsize=2)
    ax.set(xlim=(10,40),ylim=(0,max(300,ax.get_ylim()[1]*1.22)))
    ax.tick_params(labelsize=12)
    ax.set_title(title,fontsize=15)
    ax.set_xlabel("Mean pileup",fontsize=15)
    ax.grid(axis="y",alpha=.2)
axes[0].set_ylabel("Events per million W tags",fontsize=15)
axes[0].legend(loc="lower right",fontsize=11)
fig.text(.125,.99,"CMS Simulation",fontsize=16,fontweight="bold")
fig.text(.9,.99,"2016 postVFP (13 TeV)",ha="right",fontsize=15)
write("pileup",rates)
save(fig,"pileup")

cuts={
    "dxy0.05":"|dxy| < 0.05 cm","dxy0.02":"|dxy| < 0.02 cm","dz0.1":"|Δdz| < 0.1 cm",
    "dzsig3":"|Δdz| significance < 3","iso3outside":"I < 3 outside cone","iso2outside":"I < 2 outside cone",
    "dxy0.05_iso3outside":"|dxy| < 0.05 cm + I < 3 outside cone",
    "dxy0.03_iso2outside":"|dxy| < 0.03 cm + I < 2 outside cone",
    "iso1":"I < 1 everywhere","dr0.8":"ΔR < 0.8","m11":"mμμ < 11 GeV","pt3.5":"pT > 3.5 GeV"}
cutrows=[]
scan=[]
for cut in [*cuts,*sorted(k[4:] for g,k in counts if g=="W" and k.startswith("cut_") and k[4:] not in cuts)]:
    if cut in ("SS","no_dz","baseline"): continue
    row=dict(cut=cut)
    parts=[]
    for g in ("W","DY","Y","DYhigh"):
        recovered=c("recover_"+cut,g)
        np.testing.assert_allclose(c("cut_"+cut,g)+recovered,c("rejected",g),rtol=1e-6,atol=1e-5)
        p,e=fraction(recovered,c("rejected",g))
        row.update({g:recovered[1],g+"_stat":recovered[2]**.5,g+"_pct":p,g+"_pct_stat":e})
        parts.append(recovered)
    bg=sum(parts[1:])
    row.update(bg=bg[1],bg_stat=bg[2]**.5)
    scan.append(row)
    if cut in cuts:
        cutrows.append([html.escape(cuts[cut]),amount(parts[0]),ratio(parts[0],c("rejected"),1),
                        *[f"{a[1]:,.0f}" for a in parts[1:]],amount(bg)])
write("cuts",scan)
fig,ax=plt.subplots(figsize=(10.5,6.8))
hep.cms.label("",data=False,loc=0,ax=ax,rlabel=r"16.8 fb$^{-1}$ (13 TeV)",fontsize=15)
for r in scan:
    if r["bg"]>33000: continue
    ax.errorbar(r["bg"]/1000,r["W"]/1000,xerr=r["bg_stat"]/1000,yerr=r["W_stat"]/1000,
                fmt="o",color="#8397a6",ms=4,elinewidth=1.1)
for key,txt,offset in [("iso2outside","Iso < 2 outside cone",(9,-9)),("dxy0.05_iso3outside","|dxy| < 0.05 cm + iso < 3 outside",(8,-6)),
                       ("dxy0.03_iso2outside","|dxy| < 0.03 cm + iso < 2 outside",(9,-2)),("m11","Mass < 11 GeV",(7,-5)),
                       ("dr0.8","ΔR < 0.8",(-38,-19)),("dz0.1","|Δdz| < 0.1 cm",(5,-9)),("iso1","Iso < 1 everywhere",(-60,12))]:
    r=next(x for x in scan if x["cut"]==key)
    x=r["bg"]/1000; y0=r["W"]/1000
    ax.scatter(x,y0,s=39,color="#007b60",zorder=4)
    ax.annotate(txt,(x,y0),xytext=offset,textcoords="offset points",fontsize=11)
ax.set(xlim=(0,33.5),ylim=(0,22.5))
ax.tick_params(labelsize=13)
ax.grid(alpha=.18)
ax.set_xlabel("Additional DY below 50 GeV + Υ [thousands]",fontsize=16)
ax.set_ylabel("Recovered W events [thousands]",fontsize=16)
save(fig,"cuts")

# Include exact, event-level charge and cut comparisons alongside the spectra.
checks = {"sameSign": "cut_SS", "restored_iso2outside": "recover_iso2outside",
          "restored_dxy0.05_iso3outside": "recover_dxy0.05_iso3outside"}
for key, total in checks.items():
    np.testing.assert_allclose(sum(c(key+"_"+z) for z in origins), c(total))
charge_rows=[]
for z,label in origins.items():
    r=cause("rejected",z)
    ss,iso,combined=[c(k+"_"+z) for k in checks]
    if r[0]+ss[0]>0:
        charge_rows.append([label,*map(amount,[r,ss,iso,combined])])
charge_rows.append(["All W",amount(c("rejected")),*[amount(c(k)) for k in checks.values()]])
for f in [*files,base/"spectra.csv"]:
    shutil.copyfile(f,out/f.name)

observables={"mass":"Dimuon mass","dr":"ΔR","dz":"|Δdz|","pt":"Companion pT",
             "eta":"Companion η","iso":"Companion relative isolation",
             "dxy":"Companion |dxy| to the beam spot","dzsig":"|Δdz| significance"}
gallery=[]
for stage,label,detail in [
        ("rejected","Rejected by the low-mass veto","Opposite-sign pairs satisfying the full veto after the standard veto."),
        ("loose","Before the low-mass cuts","Loose opposite-sign companions after the standard veto, before the mass, ΔR and |Δdz| cuts."),
        ("standard","Rejected by the standard veto","Either sign. The second muon satisfies the standard veto criteria.")]:
    gallery.append(f'<h3 id="{stage}">{label}</h3><p>{detail}</p>')
    series=[]
    for key,title in observables.items():
        series.append((stage+"/"+key,title+" · W by origin"))
        if stage!="standard":
            series.append((stage+"/"+key+"_compare",title+" · normalized shapes"))
    gallery.append(pair(series))

def share(a,b):
    return f"{100*y(a)/y(b):.1f}%"

css="""
*{box-sizing:border-box}body{margin:0;background:#f5f7f9;color:#192f41;font:16px/1.55 system-ui,sans-serif}
main{max-width:1360px;margin:auto;padding:24px 3vw 60px}
header,section{background:white;padding:clamp(16px,2.5vw,34px);margin-bottom:20px;border:1px solid #dce5eb;border-radius:10px}
h1,h2,h3{line-height:1.2;letter-spacing:-.02em;margin:0 0 .7em}h1{font-size:clamp(28px,3.4vw,44px)}
h2{font-size:26px}h3{margin-top:1.4em;font-size:21px}p,li{max-width:95ch}
a{color:#006781;text-underline-offset:3px}a:hover{color:#92332f}
.kicker{font-size:13px;text-transform:uppercase;letter-spacing:.08em;font-weight:650;color:#006d66;margin-bottom:10px}
nav{display:flex;flex-wrap:wrap;gap:6px 20px;font-weight:600}
.scroll{overflow:auto;margin:18px 0}table{font-size:14px;min-width:100%;border-collapse:collapse;font-variant-numeric:tabular-nums}
th,td{padding:8px 11px;text-align:right;border-bottom:1px solid #dde4ea}
th{background:#e4eff2;color:#153f53;line-height:1.33}td{white-space:nowrap}td:first-child,th:first-child{text-align:left}
tbody tr:nth-child(even){background:#f6f9fb}tbody tr:hover{background:#eef8f4}
figure{margin:12px 0 6px;min-width:0;text-align:center}img{width:100%;max-width:1100px}figcaption{color:#42566b;font-size:14px}
.pair{display:grid;grid-template-columns:1fr 1fr;gap:12px 22px}
.note{border-left:4px solid #00796b;background:#eef9f6;padding:12px 16px}
small{color:#42566b}code{overflow-wrap:anywhere}
@media(max-width:820px){.pair{grid-template-columns:1fr}main{padding:10px}body{font-size:15px}}
"""
doc=f"""<!doctype html>
<html lang="en"><head><meta charset="utf-8"><meta name="viewport" content="width=device-width,initial-scale=1">
<title>Companion muons in W events · 2016 postVFP</title><style>{css}</style></head>
<body><main><header>
<div class="kicker">CMS simulation · W mass · 2016 postVFP · 16.809 fb⁻¹ · 13 TeV</div>
<h1>Which companion muons veto W events?</h1>
<p><strong>Charm accounts for {share("standard_c","standard")} of standard second-muon veto losses.</strong>
The low-mass veto removes a further {y("rejected"):,.0f} W events, of which {share("rejected_unmatched","rejected")} have no generator match.
The broad |Δdz| component consistent with pileup accounts for about {purows[0][-1]} of all low-mass losses.</p>
<p class="note">A candidate for a data check is to require companion relative isolation below 2 only at ΔR ≥ 0.4.
This recovers {share("recover_iso2outside","rejected")} of low-mass W losses, with about 3,100 additional DY and Υ events.
The production selection is unchanged.</p>
<nav><a href="#flow">Event counts</a><a href="#origin">Origins</a><a href="#pileup">Pileup</a>
<a href="#cuts">Cut scan</a><a href="#charge">Charge check</a><a href="#distributions">Distributions</a>
<a href="#method">Method &amp; files</a></nav></header>
<section id="flow"><h2>Sequential event rejection</h2>
<p>The standard veto acts first. Its rate uses all selected tags. The low-mass rate uses only events that passed the standard veto.
Apart from the raw tag count, entries are weighted to the indicated luminosity. Uncertainties are from simulation statistics only.</p>
{table(["Sample","Raw tags","Before both","Standard loss","Standard %","Additional low-mass loss","Low-mass %","Survive both"],flow)}
<p>The two W subsamples make up the inclusive row. Of {int(c("all")[0]):,} simulated W tags,
{int(c("any")[0]):,} have a candidate, including {int(c("multi")[0]):,} with more than one.
The standard veto rejects {int(c("standard")[0]):,} events, including {int(c("mask3")[0]):,} that also satisfy the low-mass veto.
Another {int(c("rejected")[0]):,} events fail only the low-mass veto.</p></section>
<section id="origin"><h2>Companion origin and rejection probability</h2>
<p>Read across a row to see how often that source fires each veto. The first two denominators are events with a companion of that origin before and after the standard veto.
A candidate is a standard veto muon or a loose muon of either sign with pT &gt; 3 GeV and |η| &lt; 2.4, excluding the tag. Events with several origins enter each relevant denominator once.</p>
{table(["Origin","Before both","Standard fires (%)","After standard","Low mass fires (%)","Standard loss (share)","Low-mass loss (share)"],originRows)}
<p>The last two columns assign each lost event once to the highest-pT companion firing that veto.
All veto decisions consider every candidate. Charm and bottom label the ancestry of a reconstructed muon in inclusive W simulation.
Bottom includes cascade decays through charm. The labels do not measure associated-production cross sections.</p>
<p><strong>Extra prompt pairs.</strong> A prompt companion has another opposite-sign final-state generator muon distinct from the tag, either sharing its first non-muon mother or itself prompt.
Of {int(c("rejected_extraPair_prompt")[0])} such simulated low-mass losses, {int(c("rejected_promptWPair_OS")[0])} have a shared W mother.
This topology is compatible with W + γ* → μμ radiation. No explicit photon mother survived in this sample.
Pruned ancestry prevents a unique Wγ* assignment, so the extra-pair category is a proxy.</p>
{pair([("standard/mass","Standard veto · either sign"),("rejected/mass","Additional low-mass veto · opposite sign")])}
</section>
<section id="pileup"><h2>How much is compatible with pileup?</h2>
<p>The NanoAOD sample lacks a per-muon pileup truth label. An unmatched muon can also be a decay in flight, a misidentified track or a missed generator match.
Before the |Δdz| cut, the unmatched low-mass rate rises from {rates[12]["per_million"]:,.0f} to {rates[17]["per_million"]:,.0f} per million W tags as mean interactions rise from 10–15 to 35–40.
This dependence is much weaker after the cut.</p>
{pic("pileup","Weighted rates per million W tags entering each veto stage")}
{pair([("noDz/dz","Low-mass candidates before the |Δdz| requirement"),("noDz/dz_compare","Vertex separation in W, low-mass DY and Υ")])}
<p>Keeping the mass and cone cuts but removing |Δdz| &lt; 0.2 cm would veto {y("cut_no_dz"):,.0f} W events.
To estimate the broad component in the signal window, use the density of unmatched companions in each 1 cm sideband and extrapolate it over 0.2 cm.
Exclude events already vetoed by a signal-window companion. For the standard veto, count the unmatched tail above 0.3 cm and extrapolate its density into the first 0.3 cm.</p>
{table(["|Δdz| sideband (cm)","Standard estimate","Share of standard loss","Low-mass estimate","Share of low-mass loss"],purows)}
<p>The estimates are included in the unmatched row. They assume a locally flat broad component and can include displaced tracks unrelated to pileup.
The sideband spread tests the choice of interval only. The remaining unmatched core has no reliable truth assignment.</p></section>
"""
doc+=f"""<section id="cuts"><h2>Which changes preserve W events?</h2>
<p>The standard veto stays fixed. Each row adds requirements to a companion that would otherwise trigger the low-mass veto.
An event returns to the selection only if no companion still passes all veto requirements.
The table shows changes relative to the current selection. The W percentage uses current low-mass losses as its denominator.</p>
{pic("cuts","Higher points recover more W events. Moving right admits more DY and Υ. The full scan is available as CSV.")}
<p><strong>Isolation outside the cone.</strong> Use the vertex-agnostic PF relative isolation I in a cone of radius 0.4.
The tag can affect I when it is inside this cone. For the rows marked “outside cone”, a pair passes the isolation requirement when ΔR &lt; 0.4 or I is below the indicated threshold.
A |dxy| requirement always applies at every ΔR and uses the beam spot.</p>
{table(["New veto condition","W recovered","% recovered","Added DY &lt;10","Added Υ","Added DY 10–50","Added DY + Υ"],cutrows)}
<p>The I &lt; 2 condition outside the cone recovers {amount(c("recover_iso2outside"))} W events.
A more conservative option combines |dxy| &lt; 0.05 cm with I &lt; 3 outside the cone.
Lowering the mass ceiling to 11 GeV lets in {y("recover_m11","DYhigh"):,.0f} events from DY at 10–50 GeV alone.
Tightening ΔR to 0.8 admits {y("recover_dr0.8","Y"):,.0f} additional Υ events.</p>
<p>Only the simulated DY and Υ samples enter the background totals. The differences use the same events for both selections.
These counts do not determine the best W mass uncertainty. Check the isolation tails in data, other backgrounds and template shifts before changing the selection.</p>
{pair([("inside/iso_compare","Tag inside the cone · normalized shapes"),("outside/iso_compare","Tag outside the cone · normalized shapes"),
       ("inside/iso","Tag inside the cone · W origins"),("outside/iso","Tag outside the cone · W origins")])}
<small>Each cone region takes its highest-pT qualifying companion. An event with both kinds of companion can enter both plots. The scan uses the full event.</small>
</section>
<section id="charge"><h2>Charge correlation and recovered W events</h2>
<p>Repeat the low-mass selection after the standard veto with a same-sign companion as a control.
The two charge selections run independently. The last two columns use only the opposite-sign selection and identify the companion responsible for the original rejection.</p>
{table(["W companion","Opposite sign","Same sign","Recovered with I &lt; 2 outside","Recovered with |dxy| &lt; 0.05 cm and I &lt; 3 outside"],charge_rows)}
<p>Unmatched yields are similar for the two signs. Charm has a large opposite-sign excess.
The correlation is even stronger for standard veto losses, where {share("standard_c_OS","standard_c")} of charm and {share("standard_b_OS","standard_b")} of bottom companions are opposite-sign.
A data control region using same-sign companions should account for the heavy-flavour composition.
A complementary check would use Z → μμ tags with an extra muon to compare |Δdz| and isolation versus pileup in data and simulation.</p>
</section>
<section id="distributions"><h2>Reconstructed distributions</h2>
<nav><a href="#rejected">Low-mass losses</a><a href="#loose">Loose opposite-sign pairs</a><a href="#standard">Standard losses</a></nav>
<p>Each stack counts an event once, using the highest raw-pT companion that satisfies the indicated stage.
Black markers show the simulated W sum with statistical errors. Overlays compare unit-area shapes for inclusive W, DY below 10 GeV and Υ(1S–3S).
Histograms are divided by bin width. Long tails use compressed axes, with overflow in the last bin except for η. Click any plot for the PDF.</p>
{''.join(gallery)}
</section>
<section id="method"><h2>Selection, checks and files</h2>
<ul>
<li>2016 postVFP NanoAOD v9. Both W charges, including W → τν, with LHE W mass above 50 GeV. The highest corrected-pT good, trigger-matched isolated tag is selected before the vetoes.
The tag has 26 ≤ pT &lt; 58 GeV, |η| &lt; 2.4, relative isolation &lt; 0.15 and mT ≥ 40 GeV.
The nominal W event filters and tag corrections are retained. The study counts reconstructed companions without the veto scale factor or simulated loss of a second muon in a detector hole.</li>
<li>The standard veto tests an additional muon of either sign with the production loose global, high-purity track, |dxy| &lt; 0.05 cm, standalone matching and hit requirements, pT &gt; 15 GeV and |η| &lt; 2.4.</li>
<li>The low-mass veto tests a loose opposite-sign companion with raw pT &gt; 3 GeV and |η| &lt; 2.4.
The same pair must have mμμ &lt; 12 GeV, ΔR &lt; 1 and |Δdz| &lt; 0.2 cm.
The dz significance uses the two reported dz errors added in quadrature.</li>
<li>Muon_genPartIdx, Muon_genPartFlav and the GenPart mother chain determine companion origin.
The study checks event veto bits against the WRemnants definitions and weighted counts and variances against the nominal histogram.
The file limits per sample are 160 for direct W, 40 for W → τν, 100 for each DY slice below 10 GeV and 320 for DY at 10–50 GeV.
All available Υ(1S, 2S, 3S) files are included.</li>
</ul>
<p>WRemnants simulation at <code>464905d6</code>. Reproduction scripts are under <code>scripts/studies/lowmass_dy_fits/*w_companion_origin*</code>. Each figure has a provenance log.</p>
<nav><a href="origin.csv">Origin counts</a><a href="cuts.csv">Full cut scan</a><a href="pileup.csv">Pileup rates</a>
<a href="counts.csv">Event counters</a><a href="high.csv">DY 10–50 counters</a><a href="spectra.csv">Binned spectra</a>
<a href="./">Plot browser</a><a href="#flow">Back to counts</a></nav></section></main></body></html>"""
(out/"report.html").write_text(doc,encoding="utf-8")
