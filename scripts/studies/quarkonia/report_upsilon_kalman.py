"""Publish the scale and resolution calibration and its observed joint-fit validation."""
import argparse
import html
import json
import shutil
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import mplhep as hep
import numpy as np
from wums import output_tools, plot_tools

from plot_upsilon_unfolding import REPO, source_diff
from wremnants.upsilon_quantiles import MASS_EDGES


def mass_projection(r):
    p = r["projections"]["abs_y_mass_bin"]
    keys = np.asarray(p["group_values"])
    regions = np.unique(keys[:,:2], axis=0)
    ratios = []
    for low, high in regions:
        select = (keys[:,0] == low) & (keys[:,1] == high)
        np.testing.assert_array_equal(keys[select,2], np.arange(len(MASS_EDGES)-1))
        ratios.append(100 * (np.asarray(p["postfit"])[select] / np.asarray(p["data"])[select] - 1))
    return regions, np.array(ratios)


def goodness_plot(full, holdout, args):
    hep.style.use(hep.style.ROOT)
    fig, axes = plt.subplots(2,3,figsize=(13,6.7),sharey=True,sharex=True, layout="constrained")
    for row, (results, label) in enumerate([(full, "Full sample"), (holdout, "Held-out half")]):
        for key, color, name in [("baseline","#8c3a20","Original response"),("calibrated","#185781","Calibrated response")]:
            regions, curves = mass_projection(results[key])
            for col, (region, curve) in enumerate(zip(regions, curves)):
                ax = axes[row,col]
                ax.stairs(curve, MASS_EDGES, baseline=None, lw=1.9, label=name, color=color)
                ax.axhline(0, color="0.25", lw=.5)
                if row == 0:
                    ax.set_title(rf"${region[0]:g}\leq |Y|<{region[1]:g}$", fontsize=16)
        axes[row,0].set_ylabel(label+"\n(Model / data − 1) [%]", fontsize=13)
    axes[0,2].legend(fontsize=10,loc="lower right")
    for ax in axes.flat:
        ax.set_xlim(8.8,10.8)
        ax.set_xticks([9,9.5,10,10.5])
        ax.tick_params(labelsize=12)
    fig.supxlabel(r"Reconstructed $m_{\mu\mu}$ [GeV]", fontsize=17)
    name="joint_mass_residuals"
    plot_tools.save_pdf_and_png(str(args.outdir),name,fig)
    output_tools.write_logfile(str(args.outdir),name,args=argparse.Namespace(**{k:str(v) for k,v in vars(args).items()}),
                               wd=str(REPO),meta_info={"git_diff":source_diff([Path(__file__)])})
    plt.close(fig)


def table(head, rows):
    h = "".join(f"<th>{html.escape(col)}</th>" for col in head)
    body = "".join("<tr>"+"".join(f"<td>{html.escape(str(c))}</td>" for c in row)+"</tr>" for row in rows)
    return f'<div class="scroll"><table><thead><tr>{h}</tr></thead><tbody>{body}</tbody></table></div>'


def figure(stem, alt):
    return f'<a href="{stem}.pdf"><img src="{stem}.png" alt="{alt}"></a>'


def main():
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument("study",type=Path,help="directory containing the payload, calibration plots and fit comparisons")
    p.add_argument("outdir",type=Path)
    p.add_argument("--track-fit",type=Path)
    p.add_argument("--high-purity-response",type=Path)
    p.add_argument("--track-transfer",type=Path)
    args=p.parse_args()
    args.outdir.mkdir(parents=True,exist_ok=True)
    payload=json.loads((args.study/"kalman_mass_response.json").read_text())
    full,hold=(json.loads((args.study/file).read_text()) for file in ("full_fit_comparison.json","holdout_fit_comparison.json"))
    for name in ("kalman_mass_response.json","full_fit_comparison.json","holdout_fit_comparison.json"):
        shutil.copy2(args.study/name,args.outdir/name)
    for path in (args.study/"plots").glob("kalman_mass_*.*"):
        shutil.copy2(path,args.outdir/path.name)
    goodness_plot(full,hold,args)
    page=['''<!doctype html><html lang="en"><meta charset="utf-8"><meta name="viewport" content="width=device-width">
<title>Kalman scale and resolution in the Υ unfolding</title><style>
body{font:16px/1.55 system-ui,sans-serif;max-width:70rem;margin:2rem auto;padding:0 1.2rem}
img{width:min(100%,52rem)}table{border-collapse:collapse}th,td{padding:.25rem .65rem;border-bottom:1px solid #ccc;text-align:right}
td:first-child,th:first-child{text-align:left}.scroll{overflow-x:auto}a{color:#155681}
</style><main><h1>Kalman scale and resolution in the Υ unfolding</h1>
<p>The 2016 post-VFP MuOnia fit uses the ordinary Kalman momenta. For each truth-matched resonance, the corrected reconstructed mass is
<i>M</i>(1 + <i>s</i>) + <i>r</i>(<i>m</i> − <i>M</i>), where <i>M</i> is its pole mass. The shift <i>s</i> and width ratio <i>r</i> depend
on reconstructed dimuon rapidity and transverse momentum. The central calibration comes from the Υ(1S) peak.</p>''']
    v=np.array(payload["parameters"])
    err=np.sqrt(np.diag(payload["covariance"])).reshape(v.shape)
    cells=[]
    for iy,(yl,yh) in enumerate(zip(payload["abs_y_edges"][:-1],payload["abs_y_edges"][1:])):
        for ip,(lo,hi) in enumerate(zip(payload["pt_edges_GeV"][:-1],payload["pt_edges_GeV"][1:])):
            shift,width=v[iy,ip]
            es,ew=err[iy,ip]
            cells.append([f"{yl:g}–{yh:g}",f"{lo:g}–{hi:g}" if hi is not None else f"≥{lo:g}",
                          f"{1000*shift:+.3f} ± {1000*es:.3f}",f"{width:.3f} ± {ew:.3f}"])
    page += [table(["Reco |Y|","Reco dimuon pT [GeV]","Mass shift [‰]","Width ratio"],cells),
             figure("kalman_mass_calibration","Mass shift and width ratio in nine detector cells"),
             '''<p>The fine-mass likelihood conditions on the count in each 200 MeV mass interval within each calibration cell.
The 18-dimensional covariance includes data statistics, finite signal simulation, and the changes from alternative continuum and mass-window fits.
Two additional nuisances allow resonance-dependent shifts and widths for Υ(2S) and Υ(3S). Their sizes come from refits of the calibration half.
The discrepancy seen when transferring the central calibration to the excited states motivated their inclusion.</p>
<p><a href="kalman_mass_response.json">Full correction payload, covariance and transfer variations</a> ·
<a href="kalman_mass_calibration.csv">Parameter table with uncertainty components</a></p>''',
             '<h2>Observed unfolding</h2>']
    rows=[]
    for label,result in [("Full sample",full),("Held-out half",hold)]:
        for title,key in [("original","baseline"),("calibrated","calibrated")]:
            r=result[key]
            rows.append([label,title,f'{r["deviance"]:,.1f}',f'{r["ndof"]:,}',f'{r["projections"]["mass_bin"]["postfit_poisson_deviance"]:,.1f}'])
    page += [table(["MuOnia data","Response","Saturated deviance","Degrees of freedom","Mass projection deviance"],rows),
             figure("joint_mass_residuals","Postfit dimuon mass residual before and after calibration for each rapidity region"),
             '''<p>The observed Rabbit fits use the same BB-lite gamma treatment, generator binning, backgrounds, prefiring, luminosity and DY theory model.
The correction acts on the reconstructed mass of matched Υ events. Each migrated event is assigned its angular bin using the frozen lookup in the destination mass bin.
The measured helicity response and its variations migrate with the event. The baseline and calibrated full fits use the archived selection before the two-track high-purity cut.</p>
<p>The full-sample result includes the half used to calibrate. The held-out comparison uses the other half of the counts, half the expected exposure and the full MC sample.
The table’s mass-projection diagnostic sums detector bins before evaluating the Poisson deviance.</p>
<p><a href="full_fit_comparison.json">Full fit, closure, pulls and unfolded uncertainties</a> ·
<a href="holdout_fit_comparison.json">Held-out fit and projected residuals</a></p>''',
             figure("kalman_mass_holdout","Independent fine-mass checks on the three resonances"),
             '<p><a href="kalman_mass_holdout.json">Fine-mass validation numbers</a> · <a href="kalman_mass_holdout.csv">Validation by rapidity, momentum and resonance</a></p>']
    page.append('<h2>Calibration contribution to unfolded uncertainties</h2><p>Entries are medians over generator bins with pT ≥ 20 GeV. They use the reduction in fitted covariance obtained by fixing the 20 calibration coordinates jointly. The rate contribution is relative to the fitted rate. Angular coefficients use absolute units.</p>')
    contribution = np.asarray(full["calibration_error_component"])[:,1:]
    rates = np.asarray(full["unfolded_calibrated"])[:,1:,: ,0]
    rows = []
    for i,name in enumerate(["Υ(1S)","Υ(2S)","Υ(3S)","DY"]):
        rows.append([name,f'{np.median(100*contribution[i,:,:,0]/rates[i]):.3f}%',
                     *[f'{x:.4f}' for x in np.median(contribution[i,:,:,1:],axis=(0,1))]])
    page.append(table(["Process","σUL","A₀","A₁","A₂"],rows))
    if args.track_fit:
        track=json.loads(args.track_fit.read_text())
        shutil.copy2(args.track_fit,args.outdir/"kalman_track_response.json")
        rows=[]
        for i,name in enumerate(track["names"]):
            factor=100 if name.startswith("resolution") else 1000
            rows.append([name, f'{factor*track["values"][i]:+.3f}',f'{factor*np.sqrt(track["covariance"][i][i]):.3f}',"%" if factor==100 else "‰"])
        v=track["validation"][1]
        page += ['''<h2>Independent high-purity track study</h2><p>A separate fit uses the freshly processed high-purity MuOnia and matched Υ(1S) samples.
The model changes each reconstructed track pT at fixed direction and stretches its residual about the matched post-FSR generator pT.
Opposite-sign pair classes separate the two track |η| bands, momentum imbalance, and dimuon pT.
With i set by track |η| in [0, 0.8, 1.4, 2.4], the multiplicative scale is 1 + scaleᵢ + q × curvatureᵢ × pT/20 + scale_pt_slope × (pT − 12)/20.
The fractional resolution change multiplies the reconstructed-minus-generator momentum residual. Momenta in the formula are in GeV.</p>''',
                 table(["Parameter","Central value","Total error","Unit"],rows),
                 f'<p>On the held-out half, the weighted residual sum changes from {v["baseline"]:,.0f} to {v["corrected"]:,.0f} over {v["observations"]:,} mass and topology bins. Each topology has free signal normalization and continuum. These numbers condition on the original selected pairs. The joint fits above use the dimuon correction. The track fit has its own data- and MC-statistical and line-shape covariance.</p>',
                 '<p><a href="kalman_track_response.json">Track-response parameters, covariance, formula and validation</a></p>']
        if args.track_transfer:
            shutil.copy2(args.track_transfer,args.outdir/"high_purity_track_transfer.json")
            tests=json.loads(args.track_transfer.read_text())["comparisons"]
            a,b=tests["nominal"],tests["track_corrected"]
            page.append(f'<p>The independent high-purity Υ(2S)/Υ(3S) fine-mass deviance changes from {a["fixed_deviance"]:,.1f} to {b["fixed_deviance"]:,.1f} for {b["ndof"]} degrees of freedom with the track parameters fixed. <a href="high_purity_track_transfer.json">Excited-state transfer test</a></p>')
    if args.high_purity_response:
        fresh = json.loads(args.high_purity_response.read_text())
        s,r = np.asarray(fresh["parameters"])[0,0]
        se,re = np.sqrt(np.diag(fresh["covariance"]))[:2]
        ndata = fresh["inputs"]["training_events"]+fresh["inputs"]["validation_events"]
        shutil.copy2(args.high_purity_response,args.outdir/"kalman_mass_response_highPurity.json")
        page += ['<h2>Dimuon calibration for the high-purity selection</h2>',
                 f'<p>Repeating the dimuon calibration on {ndata:,} newly selected candidates gives a central-barrel 13–20 GeV Υ(1S) shift of {1000*9.4603*s:+.2f} ± {1000*9.4603*se:.2f} MeV and a width ratio of {r:.3f} ± {re:.3f}. This payload is for processing with the high-purity requirement on both legs.</p>',
                 '<p><a href="kalman_mass_response_highPurity.json">High-purity dimuon calibration, covariance and transfer variations</a></p>']
        fresh_err=np.sqrt(np.diag(fresh["covariance"])).reshape(3,3,2)
        new_cells=[]
        for iy,(yl,yh) in enumerate(zip(fresh["abs_y_edges"][:-1],fresh["abs_y_edges"][1:])):
            for ip,(lo,hi) in enumerate(zip(fresh["pt_edges_GeV"][:-1],fresh["pt_edges_GeV"][1:])):
                s,r=fresh["parameters"][iy][ip]
                es,er=fresh_err[iy,ip]
                new_cells.append([f"{yl:g}–{yh:g}",f"{lo:g}–{hi:g}" if hi is not None else f"≥{lo:g}",
                                  f"{1000*s:+.3f} ± {1000*es:.3f}",f"{r:.3f} ± {er:.3f}"])
        page.append(table(["Reco |Y|","Reco dimuon pT [GeV]","Mass shift [‰]","Width ratio"],new_cells))
    page.append("</main></html>")
    (args.outdir/"calibration.html").write_text("\n".join(page))


if __name__=="__main__":
    main()
