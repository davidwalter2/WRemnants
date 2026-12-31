"""Report expected populations and precision in the two-bin barrel |Y| unfolding."""
import argparse
import csv
import json
from hashlib import sha256
from pathlib import Path

import h5py
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.lines import Line2D
import mplhep as hep
import numpy as np
from wums import output_tools, plot_tools

from plot_upsilon_unfolding import REPO, source_diff
from report_upsilon_phi_split import interval, table
from scan_upsilon_rapidity import median
from wremnants.upsilon_samples import LUMINOSITY_FB


NAMES = ("Υ(1S)", "Υ(2S)", "Υ(3S)")
COLORS = ("#126a98", "#bd4e12", "#00836e")


def save(out, fig, name, args, inputs):
    plot_tools.save_pdf_and_png(str(out), name, fig)
    output_tools.write_logfile(str(out), name, args=args, wd=str(REPO), meta_info={
        "input_sha256": {str(p): sha256(p.read_bytes()).hexdigest() for p in inputs},
        "git_diff": source_diff([Path(__file__)]),
    })
    plt.close(fig)


def balance_plot(pt, grid, scan, cut, yields):
    fig, (left, right) = plt.subplots(1, 2, figsize=(12, 4.6), layout="constrained")
    for weights, color, label in ((scan, COLORS[0], "≥13 GeV"), (scan[pt[:-1]>=20], COLORS[1], "≥20 GeV")):
        density = weights.sum(axis=0).reshape(-1, 250).sum(axis=1) / (weights.sum() * (grid[250] - grid[0]))
        left.stairs(density, grid[::250], color=color, lw=2, label=label)
    left.axvline(cut, color=".3", ls="--", lw=1.4)
    left.set(xlabel="Reconstructed |Y|", ylabel="Normalized expected density", xlim=(0,1.4), ylim=(0,None))
    left.legend(title=r"Reconstructed $p_{\rm T}$", frameon=False, fontsize=11, title_fontsize=11)
    for i,label in enumerate((f"|Y| < {cut:g}",f"{cut:g} ≤ |Y| < 1.4")):
        right.plot(np.arange(len(pt)-1), 100*yields[i]/yields.sum(axis=0), color=COLORS[i],
                   marker=("o","s")[i], ms=4, lw=1.6, label=label)
    right.axhline(50, color=".6", ls=":", lw=1)
    right.set_xticks(np.arange(len(pt)-1), [interval(a,b) for a,b in zip(pt[:-1],pt[1:])],
                     rotation=55, ha="right")
    right.set(xlabel=r"Reconstructed $p_{\rm T}$ [GeV]", ylabel="Fraction of expected yield [%]", ylim=(43,57))
    right.legend(frameon=False, fontsize=10, loc="upper left")
    for ax in (left,right):
        ax.tick_params(labelsize=10)
        ax.xaxis.label.set_size(12)
        ax.yaxis.label.set_size(12)
    fig.suptitle("Expected Υ + DY rapidity distribution in the barrel", fontsize=16)
    return fig


def precision_plot(pt, cut, prod, errors):
    fig, axs = plt.subplots(2,2, figsize=(11,7.1), sharex=True)
    fig.subplots_adjust(left=.085,right=.98,top=.88,bottom=.22,hspace=.25,wspace=.22)
    titles = (r"$\delta\sigma_{\rm UL}/\sigma_{\rm UL}$ [%]",r"$\delta A_0$",r"$\delta A_1$",r"$\delta A_2$")
    for c,(ax,title) in enumerate(zip(axs.flat,titles)):
        for s,color in enumerate(COLORS):
            for y,ls in enumerate(("-","--")):
                val = 100*errors[s,:,y,c]/prod[s,:,y] if c==0 else errors[s,:,y,c]
                ax.plot(np.arange(len(pt)-1),val,color=color,ls=ls,marker=("o","s")[y],ms=3.6,lw=1.6)
        ax.set_title(title, fontsize=14, loc="left")
        ax.set_ylim(bottom=0)
        ax.grid(axis="y", color=".9", lw=.65)
        ax.set_xticks(np.arange(len(pt)-1), [interval(a,b) for a,b in zip(pt[:-1],pt[1:])],
                      rotation=35, ha="right", fontsize=9)
        ax.tick_params(axis="y",labelsize=10)
    handles = [Line2D([],[],color=c,lw=2,label=n) for c,n in zip(COLORS,NAMES)]
    handles += [Line2D([],[],color=".3",ls=ls,label=v) for ls,v in
                (("-",f"|Y| < {cut:g}"),("--",f"{cut:g} ≤ |Y| < 1.4"))]
    fig.legend(handles=handles, loc="lower center", bbox_to_anchor=(.5,.002),ncol=5,fontsize=11,frameon=False)
    fig.text(.52,.076,r"Pre-FSR $p_{\rm T}$ [GeV]",ha="center",fontsize=13)
    fig.suptitle("Expected uncertainties with two generator rapidity bins",fontsize=16)
    return fig


def main():
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("barrel")
    p.add_argument("study")
    args = p.parse_args()
    base, study = Path(args.barrel), Path(args.study)
    out = study / "plots"
    out.mkdir(parents=True, exist_ok=True)
    scanfile, response, covfile = study/"rapidity_scan.npz", base/"y48_two/barrel_response.hdf5", study/"expected_covariances.hdf5"
    with np.load(scanfile) as f:
        pt, ygrid, scan = f["pt"], f["absy"], f["expected"]
    with h5py.File(response) as f:
        yedges, gp = f["gen_absy_edges"][:], f["gen_pt_edges"][:]
        np.testing.assert_array_equal(yedges,f["detector_absy_edges"])
        cells, prod = f["detector_cells"][:], f["reference_ul_pb"][:]
        np.testing.assert_array_equal(np.unique(cells[:,3:5]),pt)
        lumi = LUMINOSITY_FB*1000
        rate = f["nominal_pb"][:].sum(axis=0).reshape(len(cells),-1)*lumi
        var = f["sumw2_pb2"][:].sum(axis=0).reshape(rate.shape)*lumi**2
        d = f["response_per_pb"][:]
        matched = (prod[...,None]*(d[...,0,:]+(2/3)*d[...,1,:])).reshape(*prod.shape,len(cells),-1).sum(axis=-1)
        strip_prod, strip_acc = f["reference_strip_pb"][:], f["selected_strip_pb"][:]
    cut = yedges[1]
    bands = [cells[:,1]==a for a in yedges[:-1]]
    yields = np.array([[rate[b & (cells[:,3]==lo)].sum() for lo in pt[:-1]] for b in bands])
    k = np.argmin(np.abs(ygrid-cut))
    # The independent fine |Y| spectrum closes on the exact event-level detector templates.
    np.testing.assert_allclose(yields,np.stack([scan[:,:k].sum(axis=1),scan[:,k:].sum(axis=1)]),rtol=3e-7,atol=.01)
    with h5py.File(covfile) as f:
        np.testing.assert_array_equal(gp,f["two/gen_pt_edges"][:])
        np.testing.assert_array_equal(yedges,f["two/gen_absy_edges"][:])
        err = np.sqrt(f["two/coefficients/covariance"][:].diagonal()).reshape(*prod.shape,4)
        corr = f["two/coefficients/correlation"][:]
        np.testing.assert_allclose(prod,f["two/coefficients/values"][:][...,0],rtol=1e-9)
        ref = f["one/coefficients/values"][:].reshape(len(NAMES),len(gp)-1,4)
        ref_errors = np.sqrt(np.diag(f["one/coefficients/covariance"][:])).reshape(ref.shape)
    highg, highr = gp[:-1]>=20, pt[:-1]>=20
    migration = np.stack([matched[...,b].sum(axis=-1) for b in bands],axis=-1)
    ymig = migration[:,highg].sum(axis=(0,1))
    np.testing.assert_allclose(ymig.sum(),matched[:,highg].sum())
    ids = np.indices((*prod.shape,4)).reshape(4,-1)
    max_y = np.abs(corr[ids[2,:,None]!=ids[2]]).max()
    max_p = np.abs(corr[ids[1,:,None]!=ids[1]]).max()
    with (study/"inclusive_comparison.csv").open() as f:
        inclusive = list(csv.DictReader(f))
    power = {q["layout"]:q for q in json.loads((study/"expected_power.json").read_text())["layouts"]}
    two = power["y48_two"]
    checks = json.loads((study/"expected_fit_checks.json").read_text())["two"]
    rel_two = (err[...,0]/prod)[:, highg]
    rel_one = (ref_errors[...,0]/ref[...,0])[:, highg]
    rel_cost = np.median(rel_two/rel_one[:,:,None], axis=(0,1))
    meds = [median(ygrid,w.sum(axis=0)) for w in (scan,scan[highr])]
    strip = [strip_prod[:,highg,1].sum()/prod[:,highg,1].sum(),strip_acc[:,highg,1].sum()/ymig[1].sum()]
    summary = dict(edge=cut,detector_median=meds[0],detector_pt20_median=meds[1],expected_by_y_pt=yields.tolist(),
                   max_abs_corr_across_y=max_y,max_abs_corr_across_pt=max_p,selected_by_state_pt_truth_y_reco_y_pb=migration.tolist(),
                   outer_highpt_truth_strip_fraction=strip[0],outer_highpt_selected_strip_fraction=strip[1])
    (study/"rapidity_summary.json").write_text(json.dumps(summary,indent=2,allow_nan=False)+"\n")
    hep.style.use(hep.style.ROOT)
    save(out,balance_plot(pt,ygrid,scan,cut,yields),"rapidity_balance",args,[scanfile,response])
    save(out,precision_plot(gp,cut,prod,err),"rapidity_precision",args,[covfile])

    h = ["""<!doctype html><html lang="en"><meta charset="utf-8"><meta name="viewport" content="width=device-width">
    <title>Υ unfolding in two rapidity bins</title><style>
    body{font:16px/1.5 system-ui,sans-serif;max-width:72em;margin:2em auto;padding:0 1em;color:#192f41}
    h1,h2{line-height:1.2}h2{margin-top:1.7em}td,th{padding:.3em .65em;text-align:right;border-bottom:1px solid #cbd4db;
    font-variant-numeric:tabular-nums}table{border-collapse:collapse}thead{background:#eef4f6}img{max-width:100%}
    .scroll{overflow:auto}a{color:#145a85}</style><main><h1>Υ unfolding in two absolute rapidity bins</h1>"""]
    h.append(f"""<p>The detector and pre-FSR generator |Y| intervals are [0, {cut:g}) and [{cut:g}, 1.4).
    For 2016 post-VFP, 16.8068 fb⁻¹, the nominal Υ + DY detector median is {meds[0]:.4f} in the full barrel
    selection and {meds[1]:.4f} at reconstructed p<sub>T</sub> ≥ 20 GeV. The common rounded edge balances both.
    The 48 GeV edge starts the final open bin in both p<sub>T</sub> grids.</p>""")
    h.append(table(["Level","p<sub>T</sub> edges (GeV)"],[[name,", ".join(f"{e:g}" if np.isfinite(e) else "∞" for e in edges)]
                   for name,edges in (("Detector",pt),("Pre-FSR generator",gp))]))
    h.append("""<h2>Detector yields</h2><p>Each entry sums ten mass bins (8.8–10.8 GeV) and 36 angular bins.
    The folded |φ*|/π edges are 0, ¼, ⅜, ½, ⅝, ¾, 1. Within each rapidity–p<sub>T</sub>–mass–azimuth bin
    the six signed cos θ* quantiles are retrained on the combined nominal signal and DY simulation.</p>
    <a href="rapidity_balance.pdf"><img src="rapidity_balance.png" alt="Expected rapidity distribution and fractions by reconstructed transverse momentum"></a>""")
    totals = [("All, ≥13 GeV",yields.sum(axis=1)),("≥20 GeV",yields[:,highr].sum(axis=1))]
    perpt = [(interval(lo,hi),v) for (lo,hi),v in zip(zip(pt[:-1],pt[1:]),yields.T)]
    h.append(table(["Reco p<sub>T</sub> (GeV)","Inner expected","Outer expected","Inner share"],
                   ([lab,*(f"{a:,.0f}" for a in v),f"{v[0]/v.sum():.2%}"] for lab,v in totals+perpt)))
    h.append("""<h2>Statistics per angular bin</h2><p>N<sub>eff</sub> = μ²/V<sub>MC</sub> uses the total
    nominal prediction μ and the sum of squared MC weights V<sub>MC</sub>. The combined count μ²/(μ + V<sub>MC</sub>)
    also includes the expected Poisson variance.</p>""")
    rows = []
    for name,b in zip(("Inner","Outer"),bands):
        mu, v = rate[b], var[b]
        quantities = (mu**2/v,mu,mu**2/(mu+v))
        rows.append([name,f"{mu.size:,}",*[s for q in quantities for s in (f"{q.min():.2f}",int((q<10).sum()))]])
    h.append(table(["Detector |Y|","Angular bins","Min N<sub>eff</sub>","N<sub>eff</sub> &lt; 10","Min μ",
                    "μ &lt; 10","Min combined","Combined &lt; 10"],rows))
    mass_pt_y = rate.sum(axis=1)
    h.append(f"""<p>Before subdivision in angle, {(mass_pt_y<500).sum()} of the {len(cells)}
    reconstructed |Y|–p<sub>T</sub>–mass cells have fewer than 500 expected events. The minimum is
    {mass_pt_y.min():.1f} events.</p>""")
    rows = []
    mass = np.linspace(8.8,10.8,11)
    phi = two["abs_phi_edges_over_pi"]
    for i in np.flatnonzero((rate<10).any(axis=1)):
        _,yl,yh,pl,ph,m = cells[i]
        x = rate[i].reshape(two["ncos"],two["nphi"])
        rows.append([interval(pl,ph),interval(yl,yh),interval(*mass[int(m):int(m)+2]),int((x<10).sum()),
                     ", ".join(interval(phi[j],phi[j+1]) for j in np.flatnonzero((x<10).any(axis=0)))])
    if rows:
        h.extend(["<details><summary>Locations below ten expected events</summary>",
                  table(["Reco p<sub>T</sub> (GeV)","|Y|","Mass (GeV)","Angular bins","|φ*|/π bands"],rows),"</details>"])
    h.append(f"""<h2>Expected fit precision</h2><p>The simultaneous masked-channel Asimov fit floats
    {prod.size*4} helicity cross sections. The response has rank {checks["rank"]}, and the nominal and
    injected Asimov fits recover the injected values. A reference fit uses one |Y| bin, the same 48 GeV edge, fixed backgrounds
    and profiled template statistics. In the rate and angular-coefficient basis, the maximum absolute
    correlation across different truth |Y| bins is {max_y:.3f}, and across different truth p<sub>T</sub> bins
    it is {max_p:.3f}. Above 20 GeV, measuring the rate separately in each |Y| bin increases its relative
    uncertainty by a median factor of {rel_cost[0]:.2f} in the inner bin and {rel_cost[1]:.2f} in the outer bin.</p>
    <a href="rapidity_precision.pdf"><img src="rapidity_precision.png" alt="Expected statistical uncertainties per resonance, rapidity bin and generator transverse momentum"></a>
    <p>The ratio below compares the rapidity-inclusive error from the two-bin fit with the one-bin fit. Helicity
    cross sections and their full covariance are summed across |Y| before forming angular-coefficient ratios.
    The range covers all 24 resonance–p<sub>T</sub> bins at generator p<sub>T</sub> ≥ 20 GeV.</p>""")
    rows = []
    for c,title in zip(("UL","A0","A1","A2"),("σUL","A₀","A₁","A₂")):
        ratios = [float(r["error_ratio"]) for r in inclusive if r["component"]==c and float(r["pt_low"])>=20]
        if len(ratios)!=highg.sum()*len(NAMES):
            raise ValueError(f"Missing {c} comparison")
        rows.append([title,*(f"{v:.3f}" for v in (min(ratios),np.median(ratios),max(ratios)))])
    h.append(table(["Observable","Min error ratio","Median","Max"],rows))
    cross = ymig / ymig.sum(axis=1, keepdims=True)
    truth = prod[:,highg].sum(axis=(0,1))
    h.append("""<h2>Truth acceptance and migration</h2><p>All three resonances combined, pre-FSR p<sub>T</sub>
    ≥ 20 GeV and |Y| &lt; 1.4. The last two columns condition on selection at detector level.</p>""")
    h.append(table(["Truth |Y|","Produced share","Selected / produced","Reco inner","Reco outer"],
                   ([name,f"{truth[i]/truth.sum():.2%}",f"{ymig[i].sum()/truth[i]:.2%}",*(f"{x:.2%}" for x in cross[i])]
                    for i,name in enumerate(("Inner","Outer")))))
    h.append(f"""<p>The dimuon trigger imposes an online rapidity cut at 1.25. In the outer truth bin,
    {strip[0]:.2%} of production and {strip[1]:.3%} of accepted signal come from 1.25 ≤ |Y| &lt; 1.4.
    The outer bin therefore extrapolates over that strip using the simulated rapidity distribution.
    The first generator p<sub>T</sub> bin covers 0–20 GeV with a reconstructed threshold of 13 GeV.</p>""")
    (out/"expected_rapidity.html").write_text("\n".join(h+["</main></html>"]))


if __name__ == "__main__":
    main()
