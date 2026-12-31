#!/usr/bin/env python3
"""Report selected DY 2--10 GeV NanoMuon diagnostics without changing inputs.

Run only after the producer has closed its HDF5 file. Weighted subset fractions
use Cov(subset,total)=sumw2(subset); raw counts are an independent audit.
"""
import argparse
import csv
import html
import json
from pathlib import Path

import h5py
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import mplhep as hep
import numpy as np
from wums import ioutils, output_tools, plot_tools

from reco_diagnostics import CATEGORIES, FAILURE_BITS, OBJECT_CATEGORIES, PARTNER_MATCH, REGIONS, TRUTH_STATUS

hep.style.use(hep.style.ROOT)
REPO = Path(__file__).resolve().parents[3]
SAMPLE = "Zmumu2to10_2016PostVFP"
SHORT = ["Bx", "B", "D (SR)", "Ax", "A", "C"]
FAIL_HISTS = ["failRawPt", "failCorrectedPt", "failCorrectedCharge", "failCorrectedEta",
              "failLooseId", "failDxy", "failGlobal", "failHighPurity", "failStaPt",
              "failStaHits", "failStaDR", "failRecoCategory"]
CATEGORY_SHORT = ["No tag truth association", "Ambiguous / absent prompt OS pair", "Multiple direct matches",
                  "Direct partner passes original veto", "Direct partner in raw acceptance, fails veto",
                  "Direct partner below raw pT cut", "Direct partner outside raw eta cut",
                  "No direct match, gen pT < 3", "No direct match, gen pT 3–15",
                  "No direct match, gen pT > 15", "No direct match, gen |eta| ≥ 2.4"]


def fraction(a, va, total, vtotal):
    """Uncertainty of a weighted subset / total, including shared events."""
    a, va, total, vtotal = np.broadcast_arrays(a, va, total, vtotal)
    with np.errstate(divide="ignore", invalid="ignore"):
        f = np.where(total != 0, a / total, np.nan)
        variance = ((1 - f) ** 2 * va + f ** 2 * (vtotal - va)) / total ** 2
    # The difference is nonnegative for disjoint event bins; tolerate rounding.
    scale = np.maximum(np.abs(vtotal), 1.)
    if np.any(va - vtotal > 1.e-8 * scale):
        raise ValueError("Subset sumw2 exceeds denominator sumw2")
    return f, np.sqrt(np.maximum(variance, 0))


class Histograms:
    def __init__(self, result):
        self.result = result
        self.cache = {}

    def get(self, name):
        name = name if name.startswith("reco_") or name == "nominal" else "reco_" + name
        if name not in self.cache:
            self.cache[name] = self.result["output"][name].get()
        return self.cache[name]

    def project(self, name, keep=("region",), selections=None):
        """Keep regular bins, sum all flow bins on removed axes unless selected.

        Selections use regular-bin indices, with -1 for underflow and size for
        overflow. This avoids dropping unresolved truth sentinels from totals.
        """
        h = self.get(name)
        names = list(h.axes.name)
        vals, vars_ = h.values(flow=True), h.variances(flow=True)
        selections = selections or {}
        for i, axis in enumerate(h.axes):
            indices = selections.get(axis.name)
            if indices is None and axis.name in keep:
                indices = range(axis.size)
            if indices is not None:
                offset = int(axis.traits.underflow)
                positions = np.asarray(list(indices), dtype=int) + offset
                if np.any(positions < 0) or np.any(positions >= vals.shape[i]):
                    raise ValueError(f"Invalid bins for {name}/{axis.name}")
                vals, vars_ = np.take(vals, positions, axis=i), np.take(vars_, positions, axis=i)
        removed = tuple(i for i, name in enumerate(names) if name not in keep)
        vals, vars_ = vals.sum(axis=removed), vars_.sum(axis=removed)
        remaining = [name for name in names if name in keep]
        order = [remaining.index(name) for name in keep]
        return np.transpose(vals, order), np.transpose(vars_, order)


def clean_json(value):
    if isinstance(value, dict):
        return {k: clean_json(v) for k, v in value.items()}
    if isinstance(value, (list, tuple, np.ndarray)):
        return [clean_json(v) for v in value]
    if isinstance(value, (float, np.floating)):
        return float(value) if np.isfinite(value) else None
    if isinstance(value, np.integer):
        return int(value)
    return value


def write_csv(path, rows):
    if rows:
        with path.open("w", newline="") as stream:
            writer = csv.DictWriter(stream, list(rows[0]))
            writer.writeheader()
            writer.writerows(rows)


def table(headers, rows, text=False):
    esc = lambda value: html.escape(str(value))
    style=' style="text-align:left;vertical-align:top"' if text else ''
    return '<div class="tablewrap"><table><thead><tr>' + ''.join(f'<th{style}>{esc(x)}</th>' for x in headers) + '</tr></thead><tbody>' + ''.join(
        '<tr>' + ''.join(f'<td{style}>{esc(x)}</td>' for x in row) + '</tr>' for row in rows) + '</tbody></table></div>'


def pct(value, error):
    if not np.isfinite(value):
        return "—"
    decimals = 2
    if np.isfinite(error) and error>0:
        decimals = max(2,min(6,1-int(np.floor(np.log10(100*error)))))
    return f"{100*value:.{decimals}f} ± {100*error:.{decimals}f}%"


def save(fig, name, args):
    fig.savefig(args.outdir / (name + ".pdf"), bbox_inches="tight")
    fig.savefig(args.outdir / (name + ".png"), bbox_inches="tight", dpi=140)
    output_tools.write_logfile(str(args.outdir), name, args=log_args(args), wd=str(REPO))
    plt.close(fig)


def log_args(args):
    return argparse.Namespace(**{k: str(v) if isinstance(v, Path) else v for k, v in vars(args).items()})


def figure(name, caption):
    return f'<figure><a href="{name}.pdf"><img src="{name}.png" alt="{html.escape(caption)}"></a><figcaption>{html.escape(caption)} · <a href="{name}.pdf">PDF</a> · <a href="{name}.log">provenance</a></figcaption></figure>'


def make_tables(hists, total, vtotal, norm):
    rows, arrays = {}, {}
    for name, axis, labels in [("direct_category", "category", CATEGORIES),
                               ("candidate_category", "category", CATEGORIES),
                               ("truth_status", "truth", TRUTH_STATUS),
                               ("object_category", "object_category", OBJECT_CATEGORIES)]:
        values, variance = hists.project(name, ("region", axis))
        raw, _ = hists.project(name + "_raw", ("region", axis))
        if not np.allclose(values.sum(axis=1), total, rtol=1e-10, atol=1e-8):
            raise ValueError(f"Exclusive categories do not close: {name}")
        frac, err = fraction(values, variance, total[:, None], vtotal[:, None])
        arrays[name] = (frac, err)
        rows[name] = [dict(region=SHORT[r], category=label, weighted_yield=values[r,c]*norm,
                           weighted_yield_error=np.sqrt(variance[r,c])*norm,
                           fraction=frac[r,c], fraction_error=err[r,c], raw_events=int(round(raw[r,c])))
                      for r in range(6) for c,label in enumerate(labels)]
    return rows, arrays


def accepted_veto_failures(hists):
    """Optional detail-pass histograms; use exact raw acceptance, not a proxy."""
    names = ["veto_failure_mask_in_acceptance", "veto_failure_mask_in_acceptance_failed"]
    if not all("reco_"+name in hists.result["output"] for name in names):
        return [], []
    records, counts = [], []
    for name, population, expected_categories in [
            (names[0], "All unique direct partners in raw acceptance", None),
            (names[1], "Unique direct partners in raw acceptance failing original veto", [4])]:
        den,vden=hists.project(name)
        if expected_categories is not None:
            expected,vexpected=hists.project("direct_category",selections={"category":expected_categories})
            if not np.allclose(den,expected,rtol=1e-10,atol=1e-7) or not np.allclose(vden,vexpected,rtol=1e-10,atol=1e-7):
                raise ValueError("Acceptance-conditioned failure histogram does not close to exclusive categories")
        rawden,_=hists.project(name+"_raw")
        for r in range(6):
            counts.append(dict(region=SHORT[r],population=population,denominator_sumw=den[r],
                               denominator_sumw2=vden[r],denominator_raw=int(round(rawden[r]))))
        nmask=hists.get(name).axes["failure_mask"].size
        for bit,label in enumerate(FAILURE_BITS):
            selection={"failure_mask":[mask for mask in range(nmask) if mask & (1<<bit)]}
            num,vnum=hists.project(name,selections=selection)
            rawnum,_=hists.project(name+"_raw",selections=selection)
            f,e=fraction(num,vnum,den,vden)
            for r in range(6):
                records.append(dict(region=SHORT[r],population=population,failure=label,
                                    fraction=f[r],fraction_error=e[r],numerator_raw=int(round(rawnum[r])),
                                    denominator_raw=int(round(rawden[r]))))
    return records,counts


def mini_event_id(event):
    return f'{event["run"]}:{event["lumi"]}:{event["event"]}'


def mini_direction_figure(probe, args):
    """Compare stored direction parameters; draw no detector trajectories."""
    lookup={mini_event_id(e):e for e in probe["events"]}
    fig,axs=plt.subplots(1,2,figsize=(13,7.2))
    fig.subplots_adjust(left=.08,right=.97,bottom=.33,top=.82,wspace=.25)
    summaries=[]
    for ax,event_id,case_label in zip(axs,["1:40725:557","1:271413:40"],["Case A","Case B"]):
        event=lookup[event_id]
        muon_index=event["cross_leg_track_component_candidates"][0]["muon_index"]
        muon=next(m for m in event["muon_track_components"] if m["muon_index"]==muon_index)
        minus=next(g for g in event["gen_muons"] if g["charge"]==-1)
        genplus=next(g for g in event["gen_muons"] if g["charge"]==1)
        specs=[("Gen μ−",minus,"*","black",190), ("Gen μ+",genplus,"*","#777777",190)]
        specs += [(label,muon["tracks"][name],marker,color,70) for name,label,marker,color in [
            ("innerTrack","Inner","o","#3366cc"),("globalTrack","Global","s","#dd8800"),
            ("outerTrack","Outer","^","#cc2244")]]
        positions=[]
        for label,obj,marker,color,size in specs:
            x=obj["eta"]-minus["eta"]
            y=(obj["phi"]-minus["phi"]+np.pi)%(2*np.pi)-np.pi
            positions.append((x,y))
            ax.scatter(x,y,s=size,marker=marker,color=color,edgecolor="white",linewidth=.5,
                       label=f'{label}: q={obj["charge"]:+d}, pT={obj["pt"]:.2f} GeV',zorder=5)
        ax.axhline(0,color=".75",linewidth=.7)
        ax.axvline(0,color=".75",linewidth=.7)
        ax.grid(alpha=.2)
        ax.set_aspect("equal",adjustable="box")
        ax.set_xlim(-.047,.008)
        ax.set_ylim(-.021,.025)
        ax.set_xlabel(r"$\eta - \eta(\mathrm{gen}\;\mu^-)$",fontsize=13)
        ax.set_ylabel(r"wrapped $\phi - \phi(\mathrm{gen}\;\mu^-)$",fontsize=13)
        ax.tick_params(labelsize=11)
        ax.set_title(f'{case_label}: components of one stored MiniMuon',fontsize=13)
        ax.legend(loc="upper center",bbox_to_anchor=(.5,-.19),frameon=False,fontsize=10)
        inset=ax.inset_axes([.62,.62,.35,.32])
        for (label,obj,marker,color,size),(x,y) in zip(specs,positions):
            if label in ("Gen μ−","Inner","Global"):
                inset.scatter(x,y,s=size*.5,marker=marker,color=color,edgecolor="white",linewidth=.4,zorder=5)
        inset.set_xlim(-.0017,.0017)
        inset.set_ylim(-.00085,.00085)
        inset.tick_params(labelsize=7)
        inset.set_title("Zoom near gen μ−",fontsize=8)
        inset.grid(alpha=.2)
        inner,outer=muon["tracks"]["innerTrack"],muon["tracks"]["outerTrack"]
        summaries.append(dict(case=case_label,
                              gen_minus_pt=minus["pt"],gen_plus_pt=genplus["pt"],
                              inner_pt=inner["pt"],inner_charge=inner["charge"],
                              outer_pt=outer["pt"],outer_charge=outer["charge"],
                              inner_dr_to_gen_minus=next(c["deltaR"] for c in inner["gen_comparisons"] if c["same_charge"]),
                              outer_dr_to_gen_plus=next(c["deltaR"] for c in outer["gen_comparisons"] if c["same_charge"])))
    fig.suptitle("One stored muon: inner/global and outer components follow opposite generator legs",fontsize=15,y=.96)
    fig.text(.5,.91,"Targeted examples; stored track direction parameters, not detector trajectories",ha="center",fontsize=12)
    fig.text(.5,.018,"Consistent with component cross-association; no shared-hit or tracker-merging conclusion",ha="center",fontsize=11)
    save(fig,"miniaod_track_direction_examples",args)
    return summaries


def mini_probe_section(probe,args,audit_rows):
    events=probe["events"]
    failures=[e for e in events if e.get("status")!="ok" or any(v!="ok" for v in e.get("product_status",{}).values())]
    if failures:
        raise ValueError("MiniAOD summary contains failed event or product reads")
    summaries=mini_direction_figure(probe,args)
    write_csv(args.outdir / "miniaod_direction_examples.csv",summaries)
    lookup={mini_event_id(e):e for e in events}
    cases=[]
    for key,case_label in zip(["1:320429:537","1:320404:449","1:320433:874","1:319357:27"],
                              ["Soft-track case 1","Soft-track case 2","Soft-track case 3","Hard-track case"]):
        e=lookup[key]
        partner=next(g for g in e["gen_muons"] if g["role"]=="partner")
        candidates=e["legs"]["partner"]["compatible_charged_candidates_with_track_details"]
        candidate=min(candidates,key=lambda c:c["deltaR"])
        cases.append([case_label,f'gen partner {partner["pt"]:.3f} GeV',
                      f'Charged PF candidate {candidate["pt"]:.3f} GeV, ΔR={candidate["deltaR"]:.5f}; no compatible MiniMuon',
                      'Stored charged-track information exists despite the absent Nano/MiniMuon association.'])
    cases += [["Storage-pruning case","Nano storage pruning",
               "Gen partner 8.893 GeV; MiniMuon 7.908 GeV is standalone-only, with 26 outer-track hits; inner/global refs absent; all five Nano storage ID flags false.",
               "The MiniMuon fails the exact Nano storage cut and has no raw Nano counterpart; supports storage pruning, not merging."],
              ["Close controls 1 and 2","Very close positive controls",
               "Gen-pair ΔR = 0.00455 and 0.00779; each event retains two MiniMuons with available inner, global and outer track parameter sets.",
               "Close separation alone does not imply that two tracker tracks have merged; stored refs do not expose shared-hit truth."],
              ["Cases A and B","Opposite-leg components",
               "The same MiniMuon has negative-charge inner/global components near gen μ− and a positive-charge outer component near gen μ+ (figure below).",
               "Consistent with cross-association of muon-system and tracker components; does not prove tracker-hit merging."],
              ["Role-reversal case","Charge-blind association changes the role labels",
               "Raw Nano index labels the +144.97 GeV generator muon as tag. The selected inner track is −50.79 GeV near the −50.59 GeV leg; its +131.66 GeV outer track is near the index-defined tag.",
               "Index-defined tag/partner roles differ from the selected inner-track interpretation; inspect both gen legs before claiming a physically missing partner."]]
    tag_rows=[r for r in audit_rows if r["audit"].startswith("Tag:")]
    sections=['<h2>Targeted MiniAOD investigation: storage, tracks and component associations</h2>',
              f'<p>All {len(events)} deliberately selected event reads and their slimmedMuons, packedPFCandidates and lostTracks product reads succeeded. These examples target soft/absent partners, rare hard-partner association failures and very close controls. This is not a random or complete physics subsample: do not turn case counts into efficiencies or merging rates.</p>',
              '<p>Compatibility requires the same charge, ΔR&lt;0.1 and relative pT difference&lt;0.5; it is a kinematic comparison, not truth matching of detector hits. Charged candidates are identified by collection/index and are not counted repeatedly across cones; packed and lost collections are not summed into an asserted number of physical tracks. “Available track details” means retained information, and absence of those details does not prove that no track was reconstructed.</p>',
              table(["Illustrative case","Category","Observed stored objects","Interpretation"],cases,text=True),
              figure("miniaod_track_direction_examples","The two panels compare stored Track.eta()/phi() direction parameters relative to gen μ−. Inner/global/outer are components of the same numbered MiniMuon; markers are not hit locations or propagated trajectories. Insets separate the closely spaced inner/global directions. Charge and pT provide independent compatibility information."),
              '<p><a href="miniaod_direction_examples.csv">Direction-example numerical summary</a> · <a href="miniaod_probe_summary.json">Reduced scientific summary and read-status counts</a>. Complete event records remain in the analysis directory; public examples use anonymous case labels.</p>',
              '<h3>Tag charge and index-defined roles in the full selected sample</h3>',
              table(["Region","Raw tag-charge disagreements / resolved pairs","Weighted fraction"],[[r["region"],f'{r["numerator_raw"]}/{r["denominator_raw"]}',pct(r["fraction"],r["fraction_error"])] for r in tag_rows]),
              '<p>The only raw tag-charge disagreement is in SR; the role-reversal example demonstrates why its charge-blind Nano generator index can assign the roles differently from the selected corrected/inner-track leg. The primary full-sample fractions above therefore remain explicitly Nano-index association rates, not physical probabilities that the other generator muon left no reconstruction. Both generator legs and all stored components must be checked for that stronger interpretation.</p>',
              '<p>Some targeted hard-partner cases have no compatible stored charged candidate. Because MiniAOD filters muons and tracks and lacks generalTracks, these absences do not establish detector merging. The observed opposite-leg components support a concrete cross-association mechanism in particular examples; a shared-hit truth study would require additional information.</p>']
    public_summary=dict(scope=probe["scope"],targeted_event_count=len(events),successful_event_reads=len(events),
                        failed_event_reads=0,compatibility=probe["compatibility"],limitations=probe["limitations"],
                        cases=[dict(zip(["case","category","observation","interpretation"],row)) for row in cases],
                        direction_examples=summaries)
    role_path=args.probe_json.with_name("miniaod_tag_role_audit.json")
    if role_path.is_file():
        role=json.loads(role_path.read_text())
        safe_tables={key:role["tables"][key] for key in ["all_hard_missing","raw_tag_charge_mismatch","assigned_tag_gen_pt_le15"]}
        public_summary["hard_partner_role_audit"]={"selection":role["selection"],"tables":safe_tables}
        all_hard=next(r for r in safe_tables["all_hard_missing"] if r["region"]=="all_six")
        soft_tag=next(r for r in safe_tables["assigned_tag_gen_pt_le15"] if r["region"]=="all_six")
        mismatched=next(r for r in safe_tables["raw_tag_charge_mismatch"] if r["region"]=="all_six")
        sections.append(f'<p><b>Hard-partner robustness check:</b> among all {all_hard["raw"]} raw events with an index-defined partner above 15 GeV inside eta acceptance and no direct association, {soft_tag["raw"]} have an assigned generator tag at or below 15 GeV. Both generated legs therefore remain above 15 GeV in this sample, including the role-reversal case. The {mismatched["raw"]} charge-disagreement event contributes {mismatched["expected_data_yield"]:.3f} ± {mismatched["expected_data_yield_mc_error"]:.3f} expected events, compared with {all_hard["expected_data_yield"]:.2f} ± {all_hard["expected_data_yield_mc_error"]:.2f} for the full hard-partner subset. This preserves its hard/soft classification while leaving the object-association interpretation qualified.</p>')
    (args.outdir / "miniaod_probe_summary.json").write_text(json.dumps(public_summary,indent=2)+"\n")
    return sections


def one_muon_section(hists,total,vtotal,args):
    """Conditional diagnostics for exactly one literal stored NanoMuon."""
    if "reco_oneMuon_events" not in hists.result["output"]:
        return [],{}
    den,vden=hists.project("oneMuon_events")
    rawden,_=hists.project("oneMuon_events_raw")
    expected,vexpected=hists.project("nMuon",selections={"count":[1]})
    if not np.allclose(den,expected,rtol=1e-10,atol=1e-7) or not np.allclose(vden,vexpected,rtol=1e-10,atol=1e-7):
        raise ValueError("Exactly-one-NanoMuon diagnostic denominator does not close")
    occurrence,occerr=fraction(den,vden,total,vtotal)
    ptaxis=hists.get("oneMuon_partner_pt").axes["partner_pt"]
    edges=np.asarray(ptaxis.edges)
    selections=[("gen pT < 3 GeV (all eta)",[i for i in range(ptaxis.size) if edges[i+1]<=3]),
                ("3 <= gen pT < 15 GeV (all eta)",[i for i in range(ptaxis.size) if edges[i]>=3 and edges[i+1]<=15]),
                ("gen pT >= 15 GeV (all eta)",[i for i in range(ptaxis.size+1) if i==ptaxis.size or edges[i]>=15]),
                ("Unresolved generator partner",[-1])]
    records=[]
    for label,bins in selections:
        num,vnum=hists.project("oneMuon_partner_pt",selections={"partner_pt":bins})
        rawnum,_=hists.project("oneMuon_partner_pt_raw",selections={"partner_pt":bins})
        f,e=fraction(num,vnum,den,vden)
        for r in range(6):
            records.append(dict(region=SHORT[r],category=label,fraction=f[r],fraction_error=e[r],
                                numerator_raw=int(round(rawnum[r])),denominator_raw=int(round(rawden[r]))))
    outside,voutside=hists.project("oneMuon_direct_category",selections={"category":[10]})
    of,oe=fraction(outside,voutside,den,vden)
    for r in range(6):
        records.append(dict(region=SHORT[r],category="Resolved gen partner |eta| >= 2.4 (overlaps pT rows)",
                            fraction=of[r],fraction_error=oe[r],numerator_raw=int(round(hists.project("oneMuon_direct_category_raw",selections={"category":[10]})[0][r])),
                            denominator_raw=int(round(rawden[r]))))
    exclusive=[]
    exclusive_definitions=[("Gen pT < 3, |eta| < 2.4",[7]),
                           ("3 <= gen pT <= 15, |eta| < 2.4",[8]),
                           ("Gen pT > 15, |eta| < 2.4",[9]),
                           ("Gen |eta| >= 2.4, any pT",[10]),
                           ("Unresolved generator partner",[0,1])]
    for label,categories in exclusive_definitions:
        num,vnum=hists.project("oneMuon_direct_category",selections={"category":categories})
        rawnum,_=hists.project("oneMuon_direct_category_raw",selections={"category":categories})
        f,e=fraction(num,vnum,den,vden)
        for r in range(6):
            exclusive.append(dict(region=SHORT[r],category=label,fraction=f[r],fraction_error=e[r],
                                  numerator_raw=int(round(rawnum[r])),denominator_raw=int(round(rawden[r]))))
    section=['<h2>Exactly one stored NanoMuon: is the other generator muon soft?</h2>',
             '<p>This is a literal NanoMuon multiplicity selection, independent of truth matching. Every fraction below conditions on nMuon=1 in that region. The pT rows include all generator eta and partition the denominator together with unresolved truth. The separate outside-eta row overlaps the pT rows. A stored-NanoMuon count is not a count of all reconstructed detector tracks.</p>',
             table(["Region","Raw nMuon=1 events","Fraction of all selected weighted events"],[[SHORT[r],int(rawden[r]),pct(occurrence[r],occerr[r])] for r in range(6)]),
             table(["Conditional category",*SHORT],[[label,*[pct(row["fraction"],row["fraction_error"])+f' ({row["numerator_raw"]}/{row["denominator_raw"]})' for row in records if row["category"]==label]] for label in dict.fromkeys(row["category"] for row in records)]),
             '<p>The binned pT convention is [0,3), [3,15), [15,∞), while the earlier strict accepted-pair curves use pT&gt;3 and pT&gt;15. The distinction at a threshold is retained rather than assuming no event lies exactly on it. <a href="one_muon_conditional.csv">Conditional fractions and raw counts CSV</a></p>',
             '<h3>Exclusive acceptance-and-momentum breakdown within nMuon=1</h3>',
             '<p>These five categories partition exactly-one-NanoMuon events without overlap. Here the hard accepted category uses the strict gen-pT&gt;15 cut; the 3–15 category includes equality at 15 GeV. Unlike the preceding all-eta pT fractions, the first three rows require |gen η|&lt;2.4.</p>',
             table(["Exclusive conditional category",*SHORT],[[label,*[pct(row["fraction"],row["fraction_error"])+f' ({row["numerator_raw"]}/{row["denominator_raw"]})' for row in exclusive if row["category"]==label]] for label,_ in exclusive_definitions]),
             '<p><a href="one_muon_exclusive.csv">Exclusive conditional categories CSV</a></p>']
    distrows=[]
    for name,axis,xlabel,xmax in [("oneMuon_partner_pt","partner_pt",r"Partner generator $p_T$ [GeV]",100),
                                 ("oneMuon_pair_dr","pair_dr",r"Generator-pair $\Delta R$",5)]:
        values,variances=hists.project(name,("region",axis))
        f,e=fraction(values,variances,den[:,None],vden[:,None])
        bin_edges=np.asarray(hists.get(name).axes[axis].edges)
        widths=np.diff(bin_edges);centers=(bin_edges[1:]+bin_edges[:-1])/2
        fig,axs=plt.subplots(2,3,figsize=(14,8),sharex=True,sharey=True)
        for r,ax in enumerate(axs.flat):
            ax.stairs(f[r]/widths,bin_edges,color="C0")
            ax.errorbar(centers,f[r]/widths,yerr=e[r]/widths,fmt="none",color="C0")
            ax.set_title(REGIONS[r],fontsize=12)
            ax.set_xscale("symlog",linthresh=1 if axis=="partner_pt" else .02)
            ax.set_xlim(0,xmax)
            ax.set_xlabel(xlabel,fontsize=12)
            ax.set_ylabel("Fraction of nMuon=1 events / bin width",fontsize=10)
            for i in range(len(widths)):
                distrows.append(dict(distribution=name,region=SHORT[r],low=bin_edges[i],high=bin_edges[i+1],
                                     fraction=f[r,i],fraction_error=e[r,i]))
        fig.suptitle("DY 2–10 GeV: exactly one stored NanoMuon",fontsize=15)
        fig.tight_layout()
        save(fig,name,args)
        section.append(figure(name,"Denominator: all selected events with exactly one stored NanoMuon in the region, including unresolved truth. Physical bins only are plotted; all bins and unresolved counts are retained in the tables/CSV."))
    section.append('<p><a href="one_muon_distributions.csv">Conditional kinematic bins</a></p>')
    return section,{"one_muon_conditional":records,"one_muon_exclusive":exclusive,"one_muon_distributions":distrows}


def categorical_plot(arrays, name, args, pilot_label):
    f, e = arrays[name]
    fig, axs = plt.subplots(1, 2, figsize=(14, 7), sharey=True)
    for ax, region in zip(axs, [2, 5]):
        y = np.arange(len(CATEGORY_SHORT))
        ax.errorbar(100*f[region], y, xerr=100*e[region], fmt="o", capsize=3, color="C0")
        ax.set_title(REGIONS[region], fontsize=14)
        ax.set_yticks(y, CATEGORY_SHORT, fontsize=11)
        ax.set_xlabel("Fraction of selected weighted DY [%]", fontsize=12)
        ax.set_xlim(left=0)
        ax.grid(axis="x", alpha=.25)
    axs[0].invert_yaxis()
    fig.suptitle("DY 2–10 GeV: exclusive direct-index association categories" + pilot_label, fontsize=15)
    fig.tight_layout()
    save(fig, name, args)


def distributions(hists, args, pilot_label):
    outputs, rows = [], []
    for name, axis, xlabel, xmax in [("partner_pt", "partner_pt", r"Partner generator $p_T$ [GeV]", 100),
                                    ("pair_dr", "pair_dr", r"Generator-pair $\Delta R$", 5)]:
        values, variance = hists.project(name, ("region", axis))
        h = hists.get(name)
        nbins = h.axes[axis].size
        # Resolved truth denominator includes physical overflow, never sentinel underflow.
        den, vden = hists.project(name, selections={axis: range(nbins + int(h.axes[axis].traits.overflow))})
        frac, err = fraction(values, variance, den[:, None], vden[:, None])
        edges = np.asarray(h.axes[axis].edges)
        width = np.diff(edges)
        centers = (edges[1:] + edges[:-1])/2
        fig, axs = plt.subplots(2, 3, figsize=(14, 8), sharex=True, sharey=True)
        for r, ax in enumerate(axs.flat):
            ax.stairs(frac[r]/width, edges, color="C0")
            ax.errorbar(centers, frac[r]/width, yerr=err[r]/width, fmt="none", color="C0")
            ax.set_title(REGIONS[r], fontsize=12)
            ax.set_xscale("symlog", linthresh=1 if axis=="partner_pt" else .02)
            ax.set_xlim(0, xmax)
            ax.set_ylim(bottom=0)
            ax.set_xlabel(xlabel, fontsize=12)
            ax.set_ylabel("Weighted fraction / bin width", fontsize=11)
            for i in range(nbins):
                rows.append(dict(distribution=name, region=SHORT[r], low=edges[i], high=edges[i+1],
                                 fraction=frac[r,i], fraction_error=err[r,i],
                                 density=frac[r,i]/width[i], density_error=err[r,i]/width[i]))
        fig.suptitle("DY 2–10 GeV: resolved prompt OS pairs" + pilot_label, fontsize=15)
        fig.tight_layout()
        save(fig, name, args)
        outputs.append(figure(name, "Resolved truth pairs only; denominator includes overflow. The displayed x range is cropped; CSV retains all bins."))
    return outputs, rows


def association_plots(hists, args, pilot_label):
    plots, rows, integrated = [], [], []
    definitions = [("No direct index", [0,3,4,5,6], "C0", "o"),
                   ("No direct or tight compatible nearest geometry", [0,4,5,6], "C1", "s"),
                   ("No direct or any charge-aware geometry", [0], "C2", "^")]
    for threshold in (3, 15):
        name = f"pair_dr_pt{threshold}_accepted"
        values, variances = hists.project(name, ("region", "pair_dr", "match"))
        raw, _ = hists.project(name + "_raw", ("region", "pair_dr", "match"))
        edges = np.asarray(hists.get(name).axes["pair_dr"].edges)
        x = (edges[:-1]+edges[1:])/2
        den, vden = values.sum(axis=-1), variances.sum(axis=-1)
        full_den, full_vden = hists.project(name)
        full_raw_den, _ = hists.project(name + "_raw")
        fig, axs = plt.subplots(2, 3, figsize=(15, 9), sharex=True, sharey=True)
        ymax = .08
        ymin = 0.
        for definition, matches, color, marker in definitions:
            num, vnum = values[:,:,matches].sum(axis=-1), variances[:,:,matches].sum(axis=-1)
            frac, err = fraction(num, vnum, den, vden)
            if np.any(np.isfinite(frac+err)):
                ymax = max(ymax, float(np.nanmax(frac+err))*1.15)
                ymin = min(ymin, float(np.nanmin(frac-err))*1.15)
            full_num, full_vnum = hists.project(name, selections={"match":matches})
            full_raw_num, _ = hists.project(name + "_raw", selections={"match":matches})
            fi, ei = fraction(full_num, full_vnum, full_den, full_vden)
            for r, ax in enumerate(axs.flat):
                ax.errorbar(x, frac[r], yerr=err[r], fmt=marker+"-", color=color,
                            markersize=3, linewidth=1, capsize=2, label=definition)
                integrated.append(dict(region=SHORT[r], partner_pt_min_GeV=threshold,
                                       definition=definition, fraction=fi[r], fraction_error=ei[r],
                                       denominator_sumw=full_den[r], denominator_sumw2=full_vden[r],
                                       numerator_raw=int(round(full_raw_num[r])), denominator_raw=int(round(full_raw_den[r])),
                                       raw_zero_count_upper95=(1-.05**(1/full_raw_den[r])) if full_raw_num[r]==0 and full_raw_den[r]>0 else None))
                for i in range(len(x)):
                    rows.append(dict(region=SHORT[r], partner_pt_min_GeV=threshold, definition=definition,
                                     dr_low=edges[i], dr_high=edges[i+1], fraction=frac[r,i],
                                     fraction_error=err[r,i], denominator_sumw=den[r,i],
                                     denominator_sumw2=vden[r,i], numerator_raw=int(round(raw[r,i,matches].sum())),
                                     denominator_raw=int(round(raw[r,i].sum())),
                                     raw_zero_count_upper95=(1-.05**(1/raw[r,i].sum())) if raw[r,i,matches].sum()==0 and raw[r,i].sum()>0 else None))
        for r, ax in enumerate(axs.flat):
            ax.set_title(REGIONS[r], fontsize=12)
            ax.set_xscale("symlog", linthresh=.02)
            ax.set_xlim(0, 5)
            ax.set_ylim(min(-.03*ymax,ymin), ymax)
            ax.set_xlabel(r"Generator-pair $\Delta R$", fontsize=12)
            ax.set_ylabel("No associated stored partner / accepted pairs", fontsize=10)
            ax.grid(alpha=.2)
        handles, labels = axs[0,0].get_legend_handles_labels()
        fig.legend(handles, labels, loc="lower center", ncol=1, fontsize=11)
        fig.suptitle(f"DY 2–10 GeV: partner gen pT > {threshold} GeV, |eta| < {args.veto_eta:g}" + pilot_label, fontsize=15)
        fig.tight_layout(rect=[0,.11,1,.96])
        output_name=f"no_association_vs_dr_pt{threshold}"
        save(fig, output_name, args)
        plots.append(figure(output_name, "Association probabilities, not detector reconstruction efficiencies. Tight compatible nearest geometry: same charge, ΔR<0.1 and |pT(reco)/pT(gen)−1|<0.5 for the nearest candidate. A farther compatible candidate can be hidden by a nearer incompatible one. Any geometry: same charge and ΔR<0.3; the selected tag is excluded."))
    return plots, rows, integrated


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--input", type=Path, required=True)
    parser.add_argument("--reference", type=Path, required=True)
    parser.add_argument("--outdir", type=Path, required=True)
    parser.add_argument("--pilot", action="store_true")
    parser.add_argument("--probe-json", type=Path)
    args = parser.parse_args()
    args.outdir.mkdir(parents=True, exist_ok=True)
    with h5py.File(args.input, "r") as fin, h5py.File(args.reference, "r") as fref:
        result = ioutils.pickle_load_h5py(fin[SAMPLE])
        ref = ioutils.pickle_load_h5py(fref[SAMPLE])
        meta = ioutils.pickle_load_h5py(fin["meta_info"])
        source_meta = ioutils.pickle_load_h5py(fref["meta_info"])
        saved_args = meta["args"]
        if not isinstance(saved_args, dict):
            saved_args = vars(saved_args)
        if not saved_args.get("noScaleToData", False):
            raise ValueError("Diagnostics require --noScaleToData so _raw histograms are literal counts")
        args.veto_eta = saved_args["vetoRecoEta"]
        args.veto_pt = saved_args["vetoRecoPt"]
        if args.veto_pt != 15 or args.veto_eta != 2.4:
            raise ValueError("Update category display labels for nonstandard veto thresholds")
        lumi = float(ioutils.pickle_load_h5py(fref["SingleMuon_2016PostVFP"])["lumi"])
        norm = float(result["dataset"]["xsec"]) / result["weight_sum"] * lumi * 1000
        refnorm = float(ref["dataset"]["xsec"]) / ref["weight_sum"] * lumi * 1000
        hists = Histograms(result)
        total, vtotal = hists.project("events")
        raw, rawvar = hists.project("events_raw")
        if not (np.allclose(raw, rawvar) and np.allclose(raw, np.round(raw))):
            raise ValueError("Raw count / sumw2 audit failed")
        nominal = result["output"]["nominal"].get().project("relIso", "mt")
        old_nominal = ref["output"]["nominal"].get().project("relIso", "mt")
        nominal_values = nominal.values().reshape(6)
        if not np.allclose(total, nominal_values, rtol=1e-10, atol=1e-7):
            raise ValueError("Diagnostics fail internal nominal yield closure")
        filepaths, refpaths = result["dataset"]["filepaths"], ref["dataset"]["filepaths"]
        full_input_match = set(filepaths) == set(refpaths)
        if not args.pilot and not full_input_match:
            raise ValueError("Full report requires the same source file list; use --pilot for a subset")
        closure = [dict(region=SHORT[r], raw_events=int(round(raw[r])), replay_yield=total[r]*norm,
                        replay_error=np.sqrt(vtotal[r])*norm, source_yield=old_nominal.values().reshape(6)[r]*refnorm,
                        relative_difference=total[r]*norm/(old_nominal.values().reshape(6)[r]*refnorm)-1,
                        internal_relative_difference=total[r]/nominal_values[r]-1) for r in range(6)]
        rows, arrays = make_tables(hists, total, vtotal, norm)
        rows["closure"] = closure
        cvh_values, cvh_vars = hists.project("category_cvh_leak", ("region", "flag"))
        cvh_raw, _ = hists.project("category_cvh_leak_raw", ("region", "flag"))
        cvhf, cvhe = fraction(cvh_values[:,1], cvh_vars[:,1], total, vtotal)
        rows["cvh_promotion"] = [dict(region=SHORT[r], weighted_fraction=cvhf[r], fraction_error=cvhe[r],
                                      raw_promoted_events=int(round(cvh_raw[r,1])), raw_selected_events=int(round(raw[r]))) for r in range(6)]
        object_rows = []
        for field in ["nMuon", "nExtraTracker", "nExtraGlobal", "nExtraPF", "nExtraRawInAcc",
                      "nExtraRawOutEta", "nExtraRawLowPt", "nClosebyOS", "nClosebySS"]:
            axis = hists.get(field).axes["count"]
            bins = [("0",[0]),("1",[1]),("2",[2]),("≥3",list(range(3,axis.size+1)))]
            for label, selected in bins:
                values, variance = hists.project(field, selections={"count":selected})
                counts, _ = hists.project(field+"_raw", selections={"count":selected})
                frac, error = fraction(values, variance, total, vtotal)
                for r in range(6):
                    object_rows.append(dict(region=SHORT[r], object_quantity=field, count=label,
                                            weighted_fraction=frac[r], fraction_error=error[r], raw_events=int(round(counts[r]))))
        rows["object_counts"] = object_rows
        failure_rows = []
        for match_label, matches in [("Direct index", [1,2]), ("Geometry only", [3,4,5,6])]:
            den, vden = hists.project("candidate_pass_veto", selections={"match":matches})
            for field, label in zip(FAIL_HISTS, FAILURE_BITS):
                num, vnum = hists.project(field, selections={"match":matches,"flag":[1]})
                f,e = fraction(num, vnum, den,vden)
                for r in range(6):
                    failure_rows.append(dict(region=SHORT[r], association=match_label, failure=label,
                                             fraction=f[r], fraction_error=e[r], denominator_sumw=den[r]))
        rows["veto_failures"] = failure_rows
        accepted_failures,accepted_counts=accepted_veto_failures(hists)
        if accepted_failures:
            rows["veto_failures_in_acceptance"]=accepted_failures
            rows["veto_failure_acceptance_denominators"]=accepted_counts
        audit_rows = []
        for field, description in [("tag_charge_flip","Tag: reco/gen charge differs"),
                                    ("candidate_charge_flip","Partner candidate: reco/gen charge differs"),
                                    ("candidate_cvh_leak","Partner candidate is CVH-promoted veto muon"),
                                    ("candidate_pass_veto","Partner candidate passes original veto")]:
            den,vden=hists.project(field)
            num,vnum=hists.project(field,selections={"flag":[1]})
            f,e=fraction(num,vnum,den,vden)
            numerator,_=hists.project(field+"_raw",selections={"flag":[1]})
            denominator,_=hists.project(field+"_raw")
            for r in range(6):
                audit_rows.append(dict(region=SHORT[r],audit=description,fraction=f[r],fraction_error=e[r],
                                       numerator_raw=int(round(numerator[r])),denominator_raw=int(round(denominator[r]))))
        rows["association_audits"]=audit_rows
        # Partner-match denominator is resolved truth, excluding missing-partner sentinel underflow.
        ptaxis = hists.get("partner_pt_pair_dr").axes["partner_pt"]
        resolved_match, resolved_var = hists.project("partner_pt_pair_dr", ("region","match"),
                                                    {"partner_pt":range(ptaxis.size+1)})
        resolved_raw,_ = hists.project("partner_pt_pair_dr_raw", ("region","match"),
                                      {"partner_pt":range(ptaxis.size+1)})
        mf,me = fraction(resolved_match,resolved_var,resolved_match.sum(axis=1)[:,None],resolved_var.sum(axis=1)[:,None])
        rows["partner_matches"] = [dict(region=SHORT[r],association=label,fraction=mf[r,m],fraction_error=me[r,m],
                                        raw_events=int(round(resolved_raw[r,m]))) for r in range(6) for m,label in enumerate(PARTNER_MATCH)]
        pilot_label = f" — PILOT {len(filepaths)}/{len(refpaths)} files" if args.pilot else ""
        categorical_plot(arrays, "direct_category", args, pilot_label)
        distribution_figs, rows["distributions"] = distributions(hists,args,pilot_label)
        association_figs, rows["association_by_dr"], rows["association_integrated"] = association_plots(hists,args,pilot_label)
        one_muon_html,one_muon_tables=one_muon_section(hists,total,vtotal,args)
        rows.update(one_muon_tables)
        provenance = dict(input=str(args.input), reference=str(args.reference), dataset=SAMPLE,
                          input_files=len(filepaths), source_files=len(refpaths), input_file_list=filepaths,
                          input_events=int(result["event_count"]), source_events=int(ref["event_count"]),
                          identical_input_file_list=full_input_match, pilot=args.pilot, data_lumi_fb=lumi,
                          xsec_pb=result["dataset"]["xsec"], weight_sum=result["weight_sum"],
                          source_weight_sum=ref["weight_sum"], normalization=norm, source_normalization=refnorm,
                          command=meta["command"], source_command=source_meta["command"], histogram_args=saved_args,
                          fraction_variance="((1-f)^2*sumw2_subset + f^2*(sumw2_total-sumw2_subset))/sumw_total^2")
        payload = {"provenance":provenance, "tables":rows}
        probe = json.loads(args.probe_json.read_text()) if args.probe_json and args.probe_json.is_file() else None
        if probe:
            payload["miniaod_probe"] = dict(scope=probe["scope"],targeted_event_count=probe["event_count"],
                                             compatibility=probe["compatibility"],limitations=probe["limitations"],
                                             public_summary="miniaod_probe_summary.json")
        (args.outdir / "reconstruction_diagnostics.json").write_text(json.dumps(clean_json(payload),indent=2)+"\n")
        for name, records in rows.items():
            write_csv(args.outdir / (name+".csv"),records)
        title = "Selected DY 2–10 GeV muon reconstruction diagnostics" + pilot_label
        sections = [f"<h1>{html.escape(title)}</h1>"]
        if args.pilot:
            sections.append('<p class="notice"><b>PILOT ONLY.</b> This report covers '+str(len(filepaths))+' of '+str(len(refpaths))+' files. Fractions are preliminary and must not be interpreted as full-sample results. Source-yield differences below are sampling fluctuations, not a full closure test.</p>')
        cf,ce=arrays["direct_category"]
        hard=next(row for row in rows["association_integrated"] if row["region"]=="D (SR)" and row["partner_pt_min_GeV"]==15 and row["definition"]=="No direct index")
        sections.append('<p><b>Signal-region result:</b> '+pct(cf[2,5],ce[2,5])+' of the selected weighted background has a directly associated stored partner below the raw veto-pT threshold; '+pct(cf[2,7],ce[2,7])+' has no direct partner association and a generator partner below 3 GeV inside eta acceptance. Conditional on a generator partner above 15 GeV and |η|&lt;2.4, the no-direct-association probability is '+pct(hard["fraction"],hard["fraction_error"])+f' ({hard["numerator_raw"]}/{hard["denominator_raw"]} raw). These are distinct denominators and association categories, not a detector merging rate.</p>')
        sections += [f'<p>{int(result["event_count"]):,} input events; {int(raw.sum()):,} selected events. Weighted yields are normalized independently to {lumi:.8f} fb⁻¹ using the saved cross section and sum of generator weights. All six regions use the original W-background selection, both charges, |η| &lt; 2.4, and 26 &lt; pT &lt; 56 GeV. No upper isolation cut is applied in Ax/A/C.</p>',
                     '<p><a href="reconstruction_diagnostics.json">All values, definitions and provenance (JSON)</a> · <a href="report.log">Report provenance</a> · <a href="../report.html">Parent report</a></p>',
                     '<h2>Interpretation and uncertainty definition</h2>',
                     '<p>These are diagnostics of selected events and stored NanoMuon associations, not measurements of detector reconstruction efficiency. A missing stored partner does not prove a lost track or merged muons. Nano production retains any PAT muon with raw pT &gt; 15 GeV, or raw pT &gt; 3 GeV with a loose/soft/soft-MVA/high-pT ID; absence below 15 GeV can therefore reflect ID pruning. IsoTracks are also filtered and are not an inclusive track collection.</p>',
                     '<p>A resolved truth pair requires exactly two prompt stable opposite-sign generator muons. The tag uses the stored generator index, with a charge-aware geometric fallback if necessary. Direct partner matching uses Muon_genPartIdx; its production matcher is charge-blind and resolves ambiguities one-to-one. Our independent geometric audit is charge-aware and excludes the selected tag. Close generator pairs alone do not establish merging. Direct and geometric-only associations are reported separately; unresolved and ambiguous truth cases remain in the all-selected denominator.</p>',
                     '<p>All quoted fraction errors are MC statistical errors from event sumw2, including numerator–denominator covariance: Var(A/T) = [(1−f)² Var(A) + f²(Var(T)−Var(A))]/T². Raw event counts are auxiliary and do not replace weighted yields. Histogram underflow entries for absent truth are included in all-selected totals and excluded only from explicitly resolved-pair distributions. Raw counts have been checked against their sumw2.</p>',
                     '<h2>Six-region yields and closure</h2>',
                     table(["Region", "Raw selected", "Replay expected yield", "Original expected yield", "Relative change"],
                           [[r["region"],f'{r["raw_events"]:,}',f'{r["replay_yield"]:,.3f} ± {r["replay_error"]:,.3f}',f'{r["source_yield"]:,.3f}',f'{100*r["relative_difference"]:+.5f}%'] for r in closure]),
                     '<p>Internal diagnostic-versus-nominal yields agree to numerical precision. '+('The full source file list is identical.' if full_input_match else 'This is a subset of the source file list.')+' <a href="closure.csv">Closure CSV</a></p>']
        for name, labels, caption in [("direct_category",CATEGORIES,"Exclusive direct-index association categories"),
                                      ("candidate_category",CATEGORIES,"Exclusive categories after allowing geometric-only candidates"),
                                      ("truth_status",TRUTH_STATUS,"Truth-pair and tag-association status"),
                                      ("object_category",OBJECT_CATEGORIES,"Stored NanoMuon multiplicity: independent of truth matching")]:
            f,e=arrays[name]
            sections += [f'<h2>{caption}</h2>',table(["Category",*SHORT], [[label,*[pct(f[r,c],e[r,c]) for r in range(6)]] for c,label in enumerate(labels)]),f'<p><a href="{name}.csv">Yields, errors and raw counts CSV</a></p>']
            if name=="direct_category":
                sections.append('<p>Here “stored partner” means a direct generator-index match. “No stored match” means no direct-index match and can include a geometric-only candidate. The 11 categories are exhaustive and exclusive; each region sums to 100%.</p>')
                sections.append('<p>In the category labels, “cut” means raw pT &gt; 15 GeV and |raw η| &lt; 2.4. The actual veto also requires corrected pT &gt; 15 GeV, standalone pT &gt; 15 GeV, |dxyBS| &lt; 0.05 cm, at least one valid standalone hit, standalone/corrected ΔR &lt; 0.3, loose ID, global-muon status, high-purity tracking, and valid corrected charge. The saved producer arguments in the JSON specify the full selection.</p>')
                sections.append(figure("direct_category","Selected-event fractions; direct-index association only. SR and high-mT nonisolated region are shown, with all six regions tabulated."))
            if name=="candidate_category":
                sections.append('<p>In this table only, “stored partner” includes a charge-aware geometric candidate within ΔR&lt;0.3 when no direct index is present. A geometric candidate is an association hypothesis. See the next table for matching mode and pT compatibility.</p>')
        sections += ['<h2>Partner associations among resolved truth pairs</h2>',
                     table(["Association",*SHORT], [[label,*[pct(mf[r,m],me[r,m]) for r in range(6)]] for m,label in enumerate(PARTNER_MATCH)]),
                     '<p><a href="partner_matches.csv">Matching CSV</a></p>',
                     '<h2>Literal stored object counts</h2>',
                     '<p>These counts use all NanoMuon objects, independently of any truth association. Each cell shows the weighted selected-event fraction, followed by the literal raw event count.</p>',
                     table(["nMuon",*SHORT],[[label,*[pct(row["weighted_fraction"],row["fraction_error"])+f' (N={row["raw_events"]:,})' for row in object_rows if row["object_quantity"]=="nMuon" and row["count"]==label]] for label in ["0","1","2","≥3"]]),
                     '<p><a href="object_counts.csv">All object-count distributions (tracker/global/PF/acceptance/nearby OS and SS)</a></p>',
                     '<h2>CVH veto promotion is a separate mechanism</h2>',
                     '<p>The nominal CVH inefficiency branch can remove a stored veto muon with probability weight 1−SF. This promotes a dilepton event into the one-veto-muon selection. Such events are not evidence for a missing stored muon. Raw branch-event counts can be much larger than their weighted yield fraction.</p>',
                     table(["Region","Weighted promoted fraction","Raw promoted / all selected"],[[SHORT[r],pct(cvhf[r],cvhe[r]),f'{int(cvh_raw[r,1]):,} / {int(raw[r]):,}'] for r in range(6)]),
                     '<p><a href="cvh_promotion.csv">CVH promotion CSV</a></p>',
                     *one_muon_html,'<h2>Partner kinematics and angular separation</h2>',*distribution_figs,
                     '<p><a href="distributions.csv">All kinematic bins and errors</a></p>',
                     '<h2>Association probability versus separation at fixed acceptance</h2>',
                     '<p>The pT&gt;3 and pT&gt;15 GeV selections both require |gen η|&lt;2.4. Comparing these removes the most obvious softness/acceptance difference; it does not turn an association failure into proof of detector merging. Each ΔR bin has its own accepted-pair denominator. Empty bins are omitted. Errors are propagated MC estimates: zero observed failures can give zero propagated error but do not establish zero true probability. Signed MC weights can produce negative estimates in sparse bins; their full unconstrained error intervals are retained. CSV files retain raw numerator/denominator counts and, for 0/N, the one-sided 95% raw-binomial bound 1−0.05^(1/N); this bound describes unweighted counts, not the weighted probability.</p>',
                     table(["Gen partner pT", "Association requirement",*SHORT],
                           [[f'>{threshold} GeV',definition,*[
                               pct(row["fraction"],row["fraction_error"])+f' ({row["numerator_raw"]}/{row["denominator_raw"]})'
                               for row in rows["association_integrated"] if row["partner_pt_min_GeV"]==threshold and row["definition"]==definition]]
                            for threshold in (3,15) for definition in ("No direct index","No direct or any charge-aware geometry")]),
                     '<p>Numbers in parentheses are raw failure / accepted-pair counts. The weighted fractions above use all physical ΔR, including overflow.</p>',
                     *association_figs,'<p><a href="association_by_dr.csv">Binned probabilities and denominator counts</a> · <a href="association_integrated.csv">Six-region integrated probabilities</a></p>',
                     '<h2>Charge and candidate audits</h2>',
                     table(["Audit",*SHORT],[[description,*[pct(row["fraction"],row["fraction_error"])+f' ({row["numerator_raw"]}/{row["denominator_raw"]})' for row in audit_rows if row["audit"]==description]] for description in dict.fromkeys(row["audit"] for row in audit_rows)]),
                     '<p>The tag denominator is resolved truth pairs; the partner denominator is events with a stored direct or geometric candidate. Parentheses give raw counts. <a href="association_audits.csv">Audit CSV</a></p>',
                     '<h2>Overlapping veto-failure diagnostics</h2>',
                     '<p>Each fraction uses all stored partner candidates of the stated association type in that region as denominator, including soft partners. Failure flags overlap and must not be added. Raw pT is diagnostic because the veto uses corrected pT. Global-muon status is an actual requirement in this default global-only veto; it would only be diagnostic in the optional tracker-or-global configuration. The configured reconstruction-category flag combines the relevant requirements.</p>']
        for match_label in ["Direct index","Geometry only"]:
            sections.append(f'<h3>{match_label}</h3>')
            sections.append(table(["Failure flag",*SHORT],[[label,*[pct(row["fraction"],row["fraction_error"]) for row in failure_rows if row["association"]==match_label and row["failure"]==label]] for label in FAILURE_BITS]))
        if accepted_failures:
            sections += ['<h2>Why hard stored partners inside acceptance fail the veto</h2>',
                         '<p>This restricted table removes soft and out-of-acceptance partners: it requires a unique direct-index partner with raw pT&gt;15 GeV and |raw η|&lt;2.4, then conditions on failing the original veto. Its denominator closes exactly to the exclusive “stored partner in raw acceptance, fails original veto” category. Flags overlap and must not be summed; missing or invalid standalone information can trigger several flags, so “standalone pT≤15” does not necessarily mean a valid measured low standalone momentum. Raw pT failure is zero by construction. An additional CSV denominator retains the passing-veto partners, including the CVH-promoted cases.</p>',
                         table(["Failure flag",*SHORT],[[label,*[pct(row["fraction"],row["fraction_error"])+f' ({row["numerator_raw"]}/{row["denominator_raw"]})' for row in accepted_failures if row["population"].endswith("failing original veto") and row["failure"]==label]] for label in FAILURE_BITS]),
                         '<p><a href="veto_failures_in_acceptance.csv">Restricted failure fractions and raw counts</a> · <a href="veto_failure_acceptance_denominators.csv">Both denominator definitions</a></p>']
        sections += ['<p><a href="veto_failures.csv">Veto flags CSV</a></p>','<h2>Inputs and reproducibility</h2>',
                     '<p>Input: <code>'+html.escape(str(args.input))+'</code><br>Reference: <code>'+html.escape(str(args.reference))+'</code><br>Source script: <code>'+html.escape(str(Path(__file__).resolve()))+'</code></p>',
                     '<details><summary>Replay producer command</summary><pre>'+html.escape(meta["command"])+'</pre></details>',
                     '<p>No detector-level merging conclusion is drawn from this NanoAOD study. A MiniAOD object audit can test storage and matching alternatives; a general-track study requires a data tier that retains those tracks.</p>']
        sections.append('<p>Nano storage definition: <code>/work/submit/david_w/261009_lowmassDYMM_production/nano/CMSSW_10_6_26/src/PhysicsTools/NanoAOD/python/muons_cff.py:50–54</code>. The actual MiniAOD product inventory contains slimmedMuons, packedPFCandidates, lostTracks and prunedGenParticles, but no generalTracks collection. MiniAOD muon storage is itself filtered (CMSSW_10_6_25, <code>PhysicsTools/PatAlgos/python/slimming/miniAOD_tools.py:129</code>: pT&gt;5, or PF-muon, or pT&gt;3 with global/standalone/matches/RPC-loose criteria). Thus even a MiniAOD absence must be interpreted with its storage selection.</p>')
        if probe:
            sections += mini_probe_section(probe,args,audit_rows)
        document = '<!doctype html><html><head><meta charset="utf-8"><meta name="robots" content="noindex,nofollow"><meta name="viewport" content="width=device-width,initial-scale=1"><title>'+html.escape(title)+'</title><style>body{font:16px system-ui,sans-serif;max-width:1500px;margin:2em auto;padding:0 1em;color:#202124}p{line-height:1.5}table{border-collapse:collapse;font-size:14px}th,td{padding:.55em;border:1px solid #ccc;text-align:right}th:first-child,td:first-child{text-align:left}.tablewrap{overflow-x:auto}figure{margin:1.5em 0}img{max-width:100%}figcaption{font-size:14px}.notice{background:#fff1ce;padding:1em}code,pre{font-size:12px;overflow-wrap:anywhere;white-space:pre-wrap}</style></head><body>'+'\n'.join(sections)+'</body></html>'
        (args.outdir / "report.html").write_text(document)
        output_tools.write_logfile(str(args.outdir),"report",args=log_args(args),wd=str(REPO))
        print(json.dumps(dict(report=str(args.outdir / "report.html"), files=len(filepaths), selected_raw=int(raw.sum()), internal_closure=True, full_file_list_match=full_input_match)))


if __name__ == "__main__":
    main()
