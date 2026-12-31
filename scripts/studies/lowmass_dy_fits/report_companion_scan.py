#!/usr/bin/env python3
"""Render the six-region companion-veto working point from the scan tables."""
import argparse
import html
from pathlib import Path
import pandas as pd

from run_companion_scan import REGIONS
from summarize_companion_scan import DY, CHARM, BOTTOM, W, Z

NAMES = {**dict(zip(DY, ["DY μμ, threshold–2", "DY μμ, 2–10", "DY μμ, 10–50"])),
         "JPsiToMuMu":"J/ψ","Psi2SToMuMu":"ψ(2S)", "Ztautau10to50":"DY ττ, 10–50",
         "Wplusmunu":"W⁺ → μν","Wminusmunu":"W⁻ → μν", "Wplustaunu":"W⁺ → τν",
         "Wminustaunu":"W⁻ → τν","Zmumu":"Z → μμ","Ztautau":"Z → ττ",
         **{b:f"Υ({i}S)" for i,b in enumerate(BOTTOM,1)}}


def table(headers, rows):
    def cells(tag, values):
        return "".join(f"<{tag}>{html.escape(str(v))}</{tag}>" for v in values)
    return ("<table><thead><tr>"+cells("th", headers)+"</tr></thead><tbody>" +
            "".join("<tr>"+cells("td", r)+"</tr>" for r in rows)+"</tbody></table>")


def main():
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("outdir",type=Path)
    p.add_argument("--lumi",type=float,required=True)
    args = p.parse_args()
    d = args.outdir
    scan = pd.read_csv(d/"scan.csv")
    wp = scan.query("chosen == 1").set_index(["process","region"])
    dr, mass = wp.iloc[0][["dr","mass"]]
    def process_table(names, fmt):
        rows = []
        for name in names:
            if name in wp.index.get_level_values(0):
                rows.append([NAMES.get(name,name), *[fmt(wp.loc[name,r]) for r in REGIONS]])
        return table(["Process", *REGIONS], rows)
    def percent(x):
        return f"{100*x.rejected_fraction:.2f} ± {100*x.fraction_error:.2f}"
    def counts(x):
        return f"{x.raw_rejected:,.0f} / {x.raw_selected:,.0f}"
    def yields(x):
        return f"{x.rejected_yield:,.0f} ± {x.rejected_yield_error:,.0f}"

    names = [*DY, "Ztautau10to50", *CHARM,*BOTTOM,*W,*Z]
    grouped = ["DY<10", "Quarkonia", "DY<10 + quarkonia","DY<50 + quarkonia","W","Z","W+Z"]
    points = [(dr,mass),(.3,12.),(.6,12.),(.8,11.),(1.,11.),(float("inf"),mass),(float("inf"),12.),(float("inf"),float("inf"))]
    rows = []
    for x,y in dict.fromkeys(points):
        v = scan[(scan.region=="D") & (scan.dr==x) & (scan.mass==y)].set_index("process")
        rows.append([f"{x:g}",f"{y:g}",*[percent(v.loc[k]) for k in
                    [*DY[:2],"Charmonium","Bottomonium","W+Z"]]])
    roc = table(["ΔR <", "mμμ < [GeV]","DY μμ <2","DY μμ 2–10","Charmonium","Bottomonium","W+Z"],rows)
    sr = scan[scan.region == "D"].pivot(index=["dr","mass"], columns="process", values="rejected_fraction")
    budget_rows = []
    for budget in (.1, .25, .5, 1.):
        eligible = sr[sr["W+Z"] <= budget/100].sort_values(
            ["DY<50 + quarkonia","W+Z"], ascending=[False,True])
        if len(eligible):
            (x,y), best = next(eligible.iterrows())
            budget_rows.append([f"{budget:g}",f"{x:g}",f"{y:g}",
                                *[f"{100*best[k]:.2f}" for k in
                                  ["DY<50 + quarkonia","DY<10","Quarkonia","Zmumu10to50","W+Z"]]])
    budgets = table(["Maximum W+Z loss [%]","ΔR <","mμμ < [GeV]","Combined [%]",
                     "DY <10 [%]","Quarkonia [%]","DY 10–50 [%]","W+Z [%]"], budget_rows)
    target = wp.loc["DY<10 + quarkonia", "D"]
    signal = wp.loc["W+Z", "D"]
    page = f"""<!DOCTYPE html><html lang="en"><meta charset="utf-8"><meta name="viewport" content="width=device-width,initial-scale=1">
<title>Companion-muon veto in the W mass selection</title>
<style>body{{font:16px/1.5 system-ui;color:#1b2935;max-width:1250px;margin:36px auto;padding:0 16px}}
h1,h2{{line-height:1.2}}table{{border-collapse:collapse;font-size:.92rem;margin:1rem 0 2rem}}
td,th{{padding:6px 12px;border-bottom:1px solid #ddd;text-align:right;white-space:nowrap}}
td:first-child,th:first-child{{text-align:left}} th{{background:#eff3f5}}section{{overflow-x:auto}}img{{max-width:100%}}
a{{color:#135d86}}</style>
<h1>Companion-muon veto in the W mass selection</h1>
<p>2016 post-VFP MC · four files per process · {args.lumi:.3f} fb⁻¹ · 9 December 2026</p>
<p><strong>Scan working point: ΔR &lt; {dr:g} and mμμ &lt; {mass:g} GeV.</strong>
In the isolated high-mT region this rejects {target.rejected_fraction:.2%} of DY μμ below 10 GeV plus quarkonia, or {target.rejected_yield:,.0f} expected events. The W/Z cost is {signal.rejected_fraction:.3%}, or {signal.rejected_yield:,.0f} expected events.</p>
<p>Among tested cuts, this minimizes the nominal W+Z loss in the isolated high-mT region while keeping at least 95% of the no-cone, 12 GeV rejection in each of DY below 2 GeV, DY 2–10 GeV, charmonium and bottomonium. This choice protects the Υ contribution even when a narrower cone removes most of the lower-mass pairs. The 95% requirement is an analysis choice. Adjacent cut points share events, and the reported MC errors treat the chosen cut as fixed. Optimizing the expected mW uncertainty would also require the fit templates and the veto-model uncertainties.</p>
<section><h2>Rejection in the six fit regions</h2>
<p>Bx, B and D have relative isolation &lt;0.15. Ax, A and C have relative isolation ≥0.15. Within each triplet the mT intervals are [0,20), [20,40) and [40,∞) GeV. D is the signal region. Entries are percent of selected events rejected ± one MC statistical standard error.</p>
{process_table(grouped,percent)}
{process_table(names,percent)}</section>
<section><h2>Signal-region cut comparison</h2>{roc}
<h3>If the objective includes DY through 50 GeV</h3><p>These points maximize the expected number of rejected DY μμ (threshold to 50 GeV) plus quarkonia events, subject to illustrative limits on the signal-region W+Z loss. The optimization uses central MC estimates.</p>{budgets}</section>
<a href="companion_scan_sr.pdf"><img width="770" alt="Signal-region cut scan" src="companion_scan_sr.png"></a>
<section><h2>Sampled MC counts</h2><p>Rejected / selected events, counted once per event regardless of partner multiplicity. Each group adds the raw counts across its input files. The percentages above include the signed nominal weights and relative process normalizations. In region A, the single rejected Z→ττ event has negative weight. Its signed estimate is retained in the tables.</p>
{process_table(grouped+names,counts)}</section>
<section><h2>Expected number rejected at {args.lumi:.3f} fb⁻¹</h2>
<p>Each sample is normalized using its generator weight sum over the files processed, dataset cross section and filter efficiency where applicable. Errors use the sum of squared weights with normalization held fixed. Sparse regions can fluctuate substantially. For zero observed rejections, the displayed sum-of-squares error is zero. The approximate 95% counting upper bound is 3/N for N unweighted, independent events.</p>{process_table(grouped+names,yields)}</section>
<h2>Selection and normalization</h2>
<p>The study books histograms on the December 7 low-mass DY production version of the nominal mw dataframe. The tag uses the histmaker calibration, identification, trigger, isolation observable and nominal fit acceptance. The tag pT fit range is 26–56 GeV. The usual second-veto-muon and other event filters still apply. For the additional veto, any distinct opposite-sign Muon with Muon_looseId, Muon_pt &gt;3 GeV and |Muon_eta| &lt;2.4 qualifies if it meets both cuts with the selected tag. The partner's pT, η, φ and charge are the standard NanoAOD KF columns. Per cone the minimum eligible pair mass enforces the same-pair condition. Total weighted event counts in each region were checked against the nominal template. W and Z include direct and τ channels above 50 GeV LHE boson mass. DY mass labels denote generator sample ranges. The three DY μμ samples use the production continuum vacuum-polarization and threshold configuration. Quarkonia use the dataset cross sections, including their production filters and dimuon branching fractions.</p>
<h2>Measuring the data-to-simulation correction</h2>
<p><strong>W/Z signal loss.</strong> In high-purity Z→μμ data and MC, tag one Z leg, use the other as the W-like selected muon and exclude both Z legs from the companion search. Remove the tag from the visible recoil for W-like mT, and apply the W tag requirements to the tested leg, including trigger matching. Apply the ordinary extra-muon veto to the remaining objects as in the W selection. Measure the fraction with a qualifying OS companion in all six regions after subtracting non-Z background. For a vtx-agnostic isolation check, retain the production definition and account for any contribution from the removed Z leg. Match the tag pT, η, recoil, pileup and nearby activity to the corresponding W region. Check W/Z transfer in simulation, including correlated secondary pairs as well as accidental overlaps. Also check same-sign pairs and the dependence on charge, η and pT. The correction to the retained yield is (1 − f<sub>data</sub>)/(1 − f<sub>MC</sub>). Apply a resolved difference with an uncertainty, or propagate the measured limit if consistent with unity. Check differential shape effects before using a single factor.</p>
<p><strong>Real dimuon backgrounds.</strong> Use an independently triggered tag plus track probes in J/ψ and Υ data and simulation. Simultaneous fits to the pass/fail tag–track mass peaks measure the conditional loose-KF-muon efficiency versus probe pT near 3 GeV, |η|, ΔR and activity. Check tracking losses separately because track probes require a reconstructed track. In the actual W selection, use the vetoed sample as a control region. Fit its mass spectrum for the resonances and continuum with combinatorial/nonprompt controls, in bins of region and tag pT. Multiply fitted tagged yields by the corresponding simulated retained/rejected ratios after efficiency corrections. Vary the parent pT spectrum, polarization, threshold migration and close-pair trigger/isolation response to cover transfer to unseen partners. Apply accidental-companion corrections consistently to signal and control templates. Closure on independent data control bins and on simulated pseudo-data tests the transfer. The scan uses simulation only. <a href="https://cms-results.web.cern.ch/cms-results/public-results/publications/MUO-10-004/index.html">CMS low-pT tag-and-probe measurement</a></p>
<p><a href="regional_optima.csv">Separate regional optima under the 95% rule</a> · <a href="working_point.csv">Working point, counts and yields</a> · <a href="scan.csv.gz">Full scan CSV (gzip)</a> · <a href="input_manifest.json">Input files and normalization</a> · <a href="companion_scan_sr.pdf">Cut comparison PDF</a></p>
</html>"""
    (d/"report.html").write_text(page)


if __name__ == "__main__":
    main()
