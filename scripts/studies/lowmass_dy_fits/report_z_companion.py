"""Render the KF companion-veto control measurement and its mass-window check."""
import argparse
import html
import json
import math
from pathlib import Path

import numpy as np
import pandas as pd


def fraction(f, p, vf, vp):
    n = f + p
    return f/n, math.sqrt(p*p*vf + f*f*vp)/n**2


def ratio(x, ex, y, ey):
    return x/y, math.hypot(ex/y, x*ey/y**2)


def measure(frame, lo, hi):
    frame = frame[(frame.low >= lo) & (frame.high <= hi)]
    pnames = frame.process.astype(str)
    masks = {"data":pnames.str.startswith(("SingleMuon", "data", "Data")),
             "signal": pnames.str.match(r"^Zmumu(_2016PostVFP)?$")}
    masks["background"] = ~(masks["data"] | masks["signal"])
    vals = {}
    for name,mask in masks.items():
        g = frame[mask].groupby("category")[["yield","variance"]].sum()
        vals[name] = g.loc[["fail","pass"], :].to_numpy()
    data = vals["data"]
    bg = vals["background"]
    sig = vals["signal"]
    def efficiency(a): return fraction(a[0,0],a[1,0],a[0,1],a[1,1])
    def sub(scale):
        out = data.copy()
        out[:,0] -= scale*bg[:,0]
        out[:,1] += scale**2*bg[:,1]
        return efficiency(out)
    fdata, edata = sub(1.)
    fmc, emc = efficiency(sig)
    rf, erf = ratio(fdata,edata,fmc,emc)
    sf, esf = ratio(1.-fdata,edata,1.-fmc,emc)
    return dict(low=lo, high=hi, data_fail=data[0,0], data_pass=data[1,0],
                sig_fail=sig[0,0],sig_pass=sig[1,0], bkg_fail=bg[0,0], bkg_pass=bg[1,0],
                fdata=fdata, edata=edata, fmc=fmc, emc=emc, reject_ratio=rf, reject_ratio_error=erf,
                survival_sf=sf, survival_sf_error=esf, bkg_up=sub(1.3)[0], bkg_down=sub(.7)[0])


def table(heads,rows):
    def row(tag,elements):
        return '<tr>'+''.join(f'<{tag}>{html.escape(str(s))}</{tag}>' for s in elements)+'</tr>'
    return '<div class="scroll"><table><thead>'+row('th',heads)+'</thead><tbody>'+''.join(row('td',r) for r in rows)+'</tbody></table></div>'


def render(folder, lumi, selection, extra, max_dz=None, figures_only=False):
    native = pd.read_csv(folder/'zcomp_bins.csv')
    z = native[native.observable == 'zmass']
    results = pd.DataFrame([dict(charge=charge,**measure(z[z.charge == charge],low,high))
                            for charge in ('plus','minus') for low,high in ((60,120),(80,100))])
    results["window"] = results.apply(lambda r: f"m(Z) {int(r.low)}–{int(r.high)}", axis=1)
    ptframe = native[native.observable == 'tagpt']
    if len(ptframe):
        ptr = pd.DataFrame([dict(charge=c, window="tag pT 26–56", **measure(ptframe[ptframe.charge == c],26,56))
                            for c in ("plus","minus")])
        results = pd.concat([results,ptr],ignore_index=True)
        intervals = ptframe[["low","high"]].drop_duplicates().sort_values("low")
        pt_rows = [dict(charge=c, **measure(ptframe[ptframe.charge == c],lo,hi))
                   for c in ("plus","minus") for lo,hi in intervals.itertuples(index=False)
                   if np.isfinite(lo) and np.isfinite(hi)]
        pd.DataFrame(pt_rows).to_csv(folder/"tag_pt_dependence.csv",index=False)
    results.to_csv(folder/'z_peak_check.csv',index=False)
    def leg(row): return 'μ+' if row.charge=='plus' else 'μ−'
    def pm(x,dx,n): return f'{x:.{n}f} ± {dx:.{n}f}'
    pt_check = ""
    if len(ptframe) and figures_only:
        pt_check = ('<details><summary>Efficiency versus tested-leg pT</summary>' +
                    table(['Tested leg','pT [GeV]','Data − bkg fail [%]','Z MC fail [%]','Survival data / MC'],
                          [[('μ+' if r['charge']=='plus' else 'μ−'),f"{r['low']:g}–{r['high']:g}",
                            pm(100*r['fdata'],100*r['edata'],3),pm(100*r['fmc'],100*r['emc'],3),
                            pm(r['survival_sf'],r['survival_sf_error'],6)] for r in pt_rows]) + '</details>')
    tbl=table(['Tested leg','Window [GeV]','Data − bkg fail [%]','Z MC fail [%]',
               'Fail data / MC','Survival data / MC'],
              [[leg(r),r.window,pm(100*r.fdata,100*r.edata,3),pm(100*r.fmc,100*r.emc,3),
               pm(r.reject_ratio,r.reject_ratio_error,3),pm(r.survival_sf,r.survival_sf_error,6)] for r in results.itertuples()])
    counts=table(['Tested leg','Data pass','Z MC pass','Other MC pass','Data fail','Z MC fail','Other MC fail'],
                 [[leg(r),f'{r.data_pass:,.0f}',f'{r.sig_pass:,.0f}',f'{r.bkg_pass:,.1f}',f'{r.data_fail:,.0f}',
                   f'{r.sig_fail:,.1f}',f'{r.bkg_fail:,.1f}'] for r in results.query('low == 60').itertuples()])
    # Locate where a veto-rate difference occurs, using the passing Z yield
    # to remove the inclusive data/MC normalization from the signal template.
    pair_rows = []
    failures = native[(native.observable == "pairmass") & (native.category == "fail")]
    for r in results.query("low == 60").itertuples():
        k = (r.data_pass-r.bkg_pass)/r.sig_pass
        for lo,hi in ((0,2),(2,4),(4,8),(8,10.5),(10.5,12)):
            interval = failures[(failures.charge == r.charge) & (failures.low >= lo) & (failures.high <= hi)]
            data_mask = interval.process.str.startswith(("SingleMuon","Data","data"))
            sig_mask = interval.process.str.match(r"^Zmumu(_2016PostVFP)?$")
            def sums(mask):
                return interval.loc[mask,["yield","variance"]].sum().to_numpy()
            data,vd = sums(data_mask)
            sig,vs = sums(sig_mask)
            bkg,vb = sums(~(data_mask | sig_mask))
            pred = k*sig+bkg
            pair_rows.append(dict(charge=r.charge, low=lo,high=hi, data=data,dy_at_pass_norm=k*sig,
                                  other_mc=bkg,excess=data-pred,stat_fixed_norm=math.sqrt(vd+k*k*vs+vb)))
    pd.DataFrame(pair_rows).to_csv(folder/"pair_mass_control.csv",index=False)
    pair_check = ""
    if figures_only:
        pair_check = ('<details><summary>Yield by companion mass for failing legs</summary>'
                      '<p>The DY normalization is taken from the background-subtracted pass yield of the same charge. '
                      'The excess is data minus that DY prediction and the other simulated contributions. '
                      'Uncertainties hold the pass normalization fixed.</p>' +
                      table(['Tested leg','Pair mass [GeV]','Data','DY at pass normalization','Other MC','Excess'],
                            [[('μ+' if r['charge']=='plus' else 'μ−'),f"{r['low']:g}–{r['high']:g}",f"{r['data']:,.0f}",
                              f"{r['dy_at_pass_norm']:,.1f}",f"{r['other_mc']:,.1f}",
                              pm(r['excess'],r['stat_fixed_norm'],1)] for r in pair_rows]) + '</details>')
    qcd = z[(z.category == "fail") & z.process.str.startswith("QCD")].groupby("charge").raw.sum()
    qcd_check = (f'The multijet simulation has {qcd.plus:,} positive and {qcd.minus:,} negative '
                 'unweighted failing legs in this mass window.') if {"plus","minus"} <= set(qcd.index) else ""
    def gallery(obs):
        def figure(q,cat):
            name=f'zcomp_{q}_{cat}_{obs}'
            return f'<figure><a href="{name}.pdf"><img src="{name}.png" alt="{q}, {cat}, {obs}"></a><figcaption>μ{"+" if q=="plus" else "−"} · veto {cat} · <a href="{name}.pdf">PDF</a> · <a href="{name}.log">Plot log</a></figcaption></figure>'
        return '<section class="gallery">'+''.join(figure(q,cat) for q in ('plus','minus') for cat in ('pass','fail'))+'</section>'
    checks=json.loads((folder/"z_template_check.json").read_text()) if (folder/"z_template_check.json").is_file() else None
    inclusive = results.query("low == 60").set_index("charge")
    check_text = ""
    if checks:
        diagnostics = []
        for q in ("plus","minus"):
            r = inclusive.loc[q]
            fit = checks["checks"]["5_GeV"][q]
            coarse = checks["checks"]["peak_and_two_sidebands"][q]["survival_SF"]
            diagnostic = fit["survival_SF"]
            scale_up, scale_down = ((1-r[x])/(1-r.fmc) for x in ("bkg_up","bkg_down"))
            diagnostics.append(["μ+" if q == "plus" else "μ−",
                                f"{min(scale_up,scale_down):.6f}–{max(scale_up,scale_down):.6f}",
                                pm(diagnostic["value"], diagnostic["stat"], 6),
                                pm(coarse["value"], coarse["stat"], 6),
                                f"{fit['pass']['chi2']:.1f} / {fit['pass']['ndf']}",
                                f"{fit['fail']['chi2']:.1f} / {fit['fail']['ndf']}"])
        check_text = ('<h2>Background sensitivity</h2><p>The range varies all simulated backgrounds by ±30%. '
                      'The two template fits float the pole-DY and combined background yields independently in '
                      'veto-pass and veto-fail samples. The fits use 5 GeV bins or the three Z-mass intervals '
                      '60–80, 80–100 and 100–120 GeV. Fit uncertainties include data and template statistics. '
                      'The goodness of fit in the 5 GeV binning indicates the sensitivity to mass-shape modeling.</p>'
                      + table(["Tested leg","Survival SF, background range","Survival SF, 5 GeV fit",
                               "Survival SF, 3-bin fit","Pass χ²/ndf","Fail χ²/ndf"], diagnostics))
        if figures_only:
            peak = results.query("low == 80").set_index("charge")
            shifts = [(peak.loc[q,"survival_sf"] - inclusive.loc[q,"survival_sf"],
                       checks["checks"]["5_GeV"][q]["survival_SF"]["value"] - inclusive.loc[q,"survival_sf"])
                      for q in ("plus","minus")]
            check_text += (f'<p>Relative to nominal subtraction in 60–120 GeV, the narrow mass window shifts '
                           f'the positive and negative survival factors by {shifts[0][0]:+.6f} and {shifts[1][0]:+.6f}. '
                           f'The corresponding shifts from the 5 GeV template fit are {shifts[0][1]:+.6f} and '
                           f'{shifts[1][1]:+.6f}. These shifts measure the sensitivity to the signal extraction.</p>')
    if max_dz is None:
        dz_title = dz_pair = dz_definition = ""
        mw_report = "../261209_KF_companion_veto/report.html"
    else:
        dz_title = f" · |Δdz| &lt;{max_dz:.2f} cm"
        dz_pair = f" and |Δdz| &lt;{max_dz:.2f} cm"
        dz_definition = (" The two signed <code>Muon_dz</code> values use the standard best tracks at the "
                         "same first reconstructed primary vertex. Each companion must pass the track, "
                         "angular and mass requirements on the same pair.")
        mw_report = "../261210_KF_companion_dz/report.html"
    if figures_only:
        links = (f'<a href="{mw_report}">Six-region W study</a> · '
                 '<a href="../261209_Z_KF_companion_mt/report.html">Efficiency versus W-like mT, isolation and pair charge</a>')
        if max_dz is not None:
            links += ' · <a href="report_no_dz.html">Measurement before the Δdz cut</a>'
    else:
        links = ('<a href="zcomp_bins.csv">Binned data and MC</a> · <a href="z_peak_check.csv">Efficiency and narrow-peak check</a> · '
                 '<a href="tag_pt_dependence.csv">Veto efficiency by tested-leg pT</a> · '
                 '<a href="pair_mass_control.csv">Failing companion-mass intervals</a> · '
                 '<a href="z_template_check.json">Mass-template diagnostics</a>')
    outcome = " ".join(
        f"The {'positive' if q == 'plus' else 'negative'} leg has a veto-survival data/MC ratio of "
        f"{pm(inclusive.loc[q,'survival_sf'],inclusive.loc[q,'survival_sf_error'],6)}."
        for q in ("plus","minus"))
    page=f'''<!doctype html><html lang="en"><meta charset="utf-8"><meta name="viewport" content="width=device-width,initial-scale=1">
<title>Loose-muon veto in Z→μμ data</title>
<style>body{{max-width:1200px;margin:2.3rem auto;padding:0 18px;color:#182735;font:16px/1.5 system-ui}}
h1,h2{{line-height:1.15}}section.gallery{{display:grid;grid-template-columns:repeat(2,minmax(0,1fr));gap:1rem}}
figure{{margin:0 0 1rem}}img{{width:100%;height:auto}}figcaption{{text-align:center}}.scroll{{overflow-x:auto}}
td,th{{white-space:nowrap;text-align:right;padding:7px 12px;border-bottom:1px solid #d7dee2}}
td:first-child,th:first-child{{text-align:left}}table{{border-collapse:collapse}}th{{background:#edf3f5}}a{{color:#155777}}
@media(max-width:700px){{section.gallery{{grid-template-columns:1fr}}}}</style>
<h1>Loose-muon veto in Z→μμ data</h1>
<p>2016 post-VFP · {lumi:.3f} fb⁻¹ · m(companion, tested leg) &lt;12 GeV and ΔR &lt;1.0{dz_title}</p>
<h2>Does simulation reproduce the veto?</h2><p>{outcome}</p>
<p>Each fraction uses the number of failing legs divided by all eligible legs of that charge. We subtract the predicted backgrounds separately from the passing and failing data before comparing with Z→μμ simulation. The survival factor is (1−f<sub>data</sub>)/(1−f<sub>MC</sub>). Uncertainties include data and MC counting statistics. The 80–100 GeV window checks the dependence on the composition of the Z mass tails.</p>
{tbl}{pt_check}{check_text}<p>Absolute yields for 60–120 GeV follow. Both charge samples can contain the same event.</p>{counts}
<p>{html.escape(extra)} {qcd_check} The plotted Z group includes dimuon and ditau Drell–Yan. The efficiency table treats only the pole dimuon sample as signal.</p>
<h2>Z-candidate mass</h2><p>Both selected Z muons enter this mass. Each charge is tested independently. A failing leg has at least one additional qualifying companion. All other eligible legs pass.</p>{gallery('zmass')}
<h2>Tested-leg and companion mass</h2><p>These spectra use the lowest pair mass among qualifying opposite-sign KF companions within ΔR &lt;1{dz_pair}. A passing leg with no such companion contributes to the Z-mass pass spectrum only.</p>{gallery('pairmass')}{pair_check}
<h2>Selection</h2><p>{html.escape(selection)}</p>
<p>The companion search excludes both Z muon indices. It uses standard Muon_pt, Muon_eta, Muon_phi and Muon_charge, requiring Muon_looseId, pT &gt;3 GeV and |η| &lt;2.4.{dz_definition} Trigger matching and relative isolation apply to the tested charge. The Z mass is reconstructed using the analysis-calibrated Z legs.</p>
<p>The measured factors apply to the selected Z control sample. A W application requires a transfer check as a function of tested-leg pT, η and nearby activity. The earlier mw scan gives the expected rejection for this working point in all six mT–isolation regions.</p>
<p>{links}</p></html>'''
    (folder/'report.html').write_text(page)
    print(results.to_string(index=False))


if __name__ == '__main__':
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument('outdir',type=Path)
    p.add_argument('--lumi',type=float,required=True)
    p.add_argument('--selection', required=True)
    p.add_argument('--note',default='')
    p.add_argument('--max-dz', type=float, help='Companion longitudinal impact-parameter difference limit in cm')
    p.add_argument('--figures-only', action='store_true', help='Link the published figures and reports')
    a=p.parse_args()
    render(a.outdir,a.lumi,a.selection,a.note,a.max_dz,a.figures_only)
