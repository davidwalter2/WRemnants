"""Report simulation yields and MC statistical power for the forward highPT category."""
import argparse
import csv
from hashlib import sha256
import json
from pathlib import Path
import subprocess

import h5py
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.colors import LogNorm
from matplotlib.ticker import NullLocator
import mplhep as hep
import numpy as np
from wums import output_tools, plot_tools

from plot_upsilon_angular_occupancy import mass_page
from plot_upsilon_unfolding import REPO, source_diff
from report_upsilon_phi_split import interval, table
from wremnants.upsilon_samples import LUMINOSITY_FB


def fmt(value):
    return f"{value:,.0f}"


def effective(mu, variance):
    if np.any(variance < 0) or not np.all(np.isfinite(mu + variance)):
        raise ValueError("Invalid expectation or MC variance")
    return np.divide(mu**2, variance, out=np.zeros_like(mu), where=(variance > 0) & (mu > 0))


def overview(mu, neff, pt, mass):
    fig, axs = plt.subplots(1, 2, figsize=(13.2, 6.4), sharey=True)
    fig.subplots_adjust(left=.085, right=.96, bottom=.21, top=.84, wspace=.14)
    labels = [f"{a:.1f}–{b:.1f}" for a,b in zip(mass[:-1],mass[1:])]
    for ax, matrix, title in zip(axs, (mu.sum(axis=(2,3)), neff.min(axis=(2,3))),
                                 ("Expected events per cell", "Smallest angular-bin effective MC count")):
        norm = LogNorm(max(1., matrix.min()), matrix.max())
        im = ax.imshow(matrix, cmap="Blues",norm=norm,aspect="auto")
        for (i,j), val in np.ndenumerate(matrix):
            ax.text(j,i,fmt(val),ha="center",va="center",fontsize=8.3,
                    color="white" if norm(val)>.64 else "#102232")
            if ax is axs[1] and val<10:
                ax.add_patch(plt.Rectangle((j-.5,i-.5),1,1,fill=False,ec="#ce5116",lw=2))
        ax.set_xticks(range(len(labels)),labels,rotation=52,ha="right",fontsize=9)
        ax.set_yticks(range(len(pt)-1),[interval(a,b) for a,b in zip(pt[:-1],pt[1:])],fontsize=10)
        ax.tick_params(length=0,top=False,right=False)
        ax.xaxis.set_minor_locator(NullLocator())
        ax.yaxis.set_minor_locator(NullLocator())
        ax.set_title(title,fontsize=14)
        ax.set_xlabel(r"Dimuon mass [GeV]",fontsize=12,loc="center")
    axs[0].set_ylabel(r"Reconstructed $p_{\rm T}$ [GeV]",fontsize=12,loc="center")
    fig.suptitle("HighPT category,  1.25 ≤ |Y| < 2.4",fontsize=16)
    return fig


def main():
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument("layout")
    parser.add_argument("study")
    args=parser.parse_args()
    layout,study=Path(args.layout),Path(args.study)
    out=study/"plots"
    out.mkdir(parents=True,exist_ok=True)
    resp, amap = layout/"barrel_response.hdf5",layout/"angular_map.hdf5"
    with h5py.File(resp) as f, h5py.File(amap) as m:
        cells=f["detector_cells"][:]
        np.testing.assert_array_equal(cells,m["cells"][:])
        y=f["detector_absy_edges"][:]
        np.testing.assert_array_equal(y,[0,.55,1.25,2.4])
        np.testing.assert_array_equal(f["gen_absy_edges"][:],y)
        phi,mass=m["abs_phi_edges_over_pi"][:],m["mass_edges"][:]
        ncos,nphi=int(f.attrs["n_costheta_bins"]),len(phi)-1
        categories=np.unique(cells[:,:3],axis=0)
        np.testing.assert_array_equal(categories,[[1,0,.55],[1,.55,1.25],[2,1.25,2.4]])
        high=cells[:,0]==2
        hc=cells[high]
        order=np.lexsort((hc[:,5],hc[:,3]))
        pt=np.unique(hc[:,3:5])
        npt,nmass=len(pt)-1,len(mass)-1
        grid=hc[order].reshape(npt,nmass,6)
        np.testing.assert_array_equal(grid[:,:,5],np.tile(np.arange(nmass),(npt,1)))
        np.testing.assert_array_equal(grid[:,0,3],pt[:-1])
        np.testing.assert_array_equal(grid[:,0,4],pt[1:])
        names=json.loads(f.attrs["processes"])
        lumi=1000*LUMINOSITY_FB
        def read(key):
            vals=f[key][:].reshape(len(names),len(cells),ncos,nphi)[:,high][:,order]
            return vals.reshape(len(names),npt,nmass,ncos,nphi)
        processes=read("nominal_pb")*lumi
        variance=read("sumw2_pb2").sum(axis=0)*lumi**2
        heldout=m["heldout_fractional_rms"][:][high]
    mu=processes.sum(axis=0)
    neff=effective(mu,variance)
    low=neff<10
    dy=processes[[k for k,name in enumerate(names) if name.startswith("DY")]].sum(axis=0)
    parents=mu.sum(axis=(2,3))
    kept=(pt[:-1]>=20)
    with (study/"highpt_angular_bins.csv").open("w",newline="") as f:
        writer=csv.writer(f)
        writer.writerow(["pt_low","pt_high","mass_low","mass_high","abs_phi_over_pi_low","abs_phi_over_pi_high",
                         "signed_cos_quantile","expected_events","mc_variance","mc_neff",*names])
        for i,j,q,b in np.ndindex(mu.shape):
            writer.writerow([pt[i],pt[i+1],mass[j],mass[j+1],phi[b],phi[b+1],q+1,mu[i,j,q,b],
                             variance[i,j,q,b],neff[i,j,q,b],*processes[:,i,j,q,b]])
    summary=dict(total=float(mu.sum()),total_pt20=float(mu[kept].sum()),median=float(np.median(mu)),
                 min_expected=float(mu.min()),max_expected=float(mu.max()),predicted_lt10=int((mu<10).sum()),
                 mc_neff_lt10=int(low.sum()),min_neff=float(neff.min()),min_neff_pt20=float(neff[kept].min()),
                 min_physical_cell=float(parents.min()),phi_fractions=(mu.sum(axis=(0,1,2))/mu.sum()).tolist())
    (study/"highpt_summary.json").write_text(json.dumps(summary,indent=2,allow_nan=False)+"\n")
    hep.style.use(hep.style.ROOT)
    meta=dict(inputs_sha256={str(p):sha256(p.read_bytes()).hexdigest() for p in (resp,amap)},
              git_diff=source_diff([Path(__file__),Path(__file__).with_name("plot_upsilon_angular_occupancy.py")]))
    def save(fig,stem):
        plot_tools.save_pdf_and_png(str(out),stem,fig)
        plt.close(fig)
        output_tools.write_logfile(str(out),stem,args=args,wd=str(REPO),meta_info=meta)
    save(overview(mu,neff,pt,mass),"highpt_cells")
    peak_share=(100*mu/parents[:,:,None,None]).max()
    scale=max(5.,5*np.ceil(peak_share/5))
    pairs=np.column_stack([pt[:-1],pt[1:]])
    pages=[]
    for j in range(nmass):
        stem=f"highpt_mass{j+1:02d}"
        fig=mass_page(mu[:,j],pairs,mass[j:j+2],y[-1],phi,scale,effective=neff[:,j],y_low=y[-2])
        save(fig,stem)
        pages.append(out/f"{stem}.pdf")
    subprocess.run(["pdfunite",*pages,out/"highpt_angular_bins.pdf"],check=True)
    output_tools.write_logfile(str(out),"highpt_angular_bins",args=args,wd=str(REPO),meta_info=meta)
    h=["""<!doctype html><html lang="en"><meta charset="utf-8"><meta name="viewport" content="width=device-width">
    <title>HighPT Υ detector-bin populations</title><style>
    body{font:16px/1.5 system-ui,sans-serif;max-width:72em;margin:2em auto;padding:0 1em;color:#192f41}
    h1,h2{line-height:1.2}h2{margin-top:1.6em}td,th{padding:.3em .65em;text-align:right;border-bottom:1px solid #ccd5db;
    font-variant-numeric:tabular-nums}table{border-collapse:collapse}thead{background:#eef4f6}img{max-width:100%}
    .scroll{overflow:auto}a{color:#145a85}</style><main><h1>HighPT Υ detector-bin populations</h1>
    <p>2016 post-VFP, 16.8068 fb⁻¹. The new barrel intervals in |Y| are [0, 0.55) and [0.55, 1.25).
    HighPT covers [1.25, 2.4) and requires HLT_Dimuon13_Upsilon, at least one muon with |η| ≥ 1.4,
    leading and subleading muon p<sub>T</sub> above 13 and 6 GeV, and dimuon p<sub>T</sub> above 13 GeV.
    Both categories use the standard Kalman muons. The common pre-FSR p<sub>T</sub> edges are
    0, 20, 22, 24, 26, 28, 32, 38, 48 GeV and ∞, with the same three |Y| intervals.</p>
    <p>The prediction includes the three Υ states, signal feed-in and both DY mass samples.
    Event yields μ include the integrated luminosity. The effective MC count is μ² divided
    by the sum of squared event weights. The ten-event MC threshold is evaluated on the total prediction.</p>"""]
    h.append(f"""<p>HighPT contains <b>{mu.sum():,.0f} expected events</b> in {mu.size:,} angular bins.
    The median bin has {np.median(mu):.1f} expected events. The range is {mu.min():.2f} to {mu.max():.1f}.
    {low.sum()} bins have fewer than ten effective MC events, and {(mu<10).sum()} bins have fewer than ten
    predicted events at this luminosity. The {parents.size} mass–p<sub>T</sub> cells before angular splitting
    have {parents.min():,.1f} to {parents.max():,.0f} expected events. The median is {np.median(parents):,.0f}.</p>
    <a href="highpt_cells.pdf"><img src="highpt_cells.png" alt="Expected highPT yield and minimum effective MC count for each mass and reconstructed pT cell"></a>""")
    rows=[]
    with (study/"highpt_pt_yields.csv").open("w",newline="") as f:
        writer=csv.writer(f)
        writer.writerow(["pt_low","pt_high","expected_events","expected_dy","median_angular_yield",
                         "min_angular_yield","min_mc_neff","bins_mc_neff_lt10","bins_expected_lt10"])
        for i,(a,b) in enumerate(pairs):
            values=[mu[i].sum(),dy[i].sum(),np.median(mu[i]),mu[i].min(),neff[i].min(),low[i].sum(),(mu[i]<10).sum()]
            writer.writerow([a,b,*values])
            rows.append([interval(a,b),fmt(values[0]),fmt(values[1]),*(f"{v:.1f}" for v in values[2:5]),*values[5:]])
    h.extend(["<h2>Reconstructed transverse momentum</h2><p>Each row contains 360 angular bins. All entries are nominal MC predictions.</p>",
              table(["Reco p<sub>T</sub> (GeV)","Expected events","DY events","Median μ","Min μ","Min N<sub>eff</sub>",
                     "N<sub>eff</sub> &lt; 10","μ &lt; 10"],rows)])
    sparse=[]
    for i,j,q,b in np.argwhere(low):
        sparse.append([interval(*pt[i:i+2]),interval(*mass[j:j+2]),interval(*phi[b:b+2]),q+1,
                       f"{mu[i,j,q,b]:.2f}",f"{neff[i,j,q,b]:.2f}"])
    h.append("<h2>Angular bins below ten effective MC events</h2>")
    if sparse:
        h.append(table(["Reco p<sub>T</sub> (GeV)","Mass (GeV)","|φ*|/π","Polar quantile","Expected events","N<sub>eff</sub>"],sparse))
    else:
        h.append("<p>All bins pass.</p>")
    h.append("""<h2>Angular populations</h2><p>The signed cos θ* quantiles are trained on the full nominal
    Υ + DY mixture separately within each reconstructed p<sub>T</sub>–mass cell and folded azimuth band.
    Q1 starts at the most negative cos θ*. The numbers on each atlas page give expected events;
    color gives the share of that mass–p<sub>T</sub> cell, and orange outlines mark N<sub>eff</sub> &lt; 10.
    <a href="highpt_angular_bins.pdf">Ten-page atlas with all 5,760 angular bins</a>.</p>""")
    h.append(table(["Mass (GeV)","Angular distributions","Total expected","Angular bins with μ &lt; 10"],
                   ([interval(*mass[j:j+2]),f'<a href="{p.name}">PDF</a>',fmt(parents[:,j].sum()),
                     int((mu[:,j]<10).sum())] for j,p in enumerate(pages))))
    h.append(table(["|φ*|/π",*[interval(a,b) for a,b in zip(phi[:-1],phi[1:])]],
                   [["Expected share",*(f"{x:.2%}" for x in summary["phi_fractions"])]]))
    h.append(f"<p>On independent held-out MC, the median within-cell RMS departure from equal polar-bin populations "
             f"within a φ band is {np.median(heldout):.2%}.</p>")
    (out/"expected_highpt.html").write_text("\n".join(h+["</main></html>"]))


if __name__=="__main__":
    main()
