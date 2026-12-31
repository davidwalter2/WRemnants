"""Observed joint Υ unfolding: generator correlations, fit diagnostics and spectra index."""
import argparse
import csv
import hashlib
from itertools import product
import json
from pathlib import Path
import shutil
import subprocess

import h5py
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.ticker import NullLocator
import mplhep as hep
import numpy as np
from rabbit.covariance_plot import draw_matrix
from wums import output_tools, plot_tools

from diagnose_upsilon_barrel import density_matrices
from plot_upsilon_unfolding import REPO, source_diff
from report_upsilon_phi_split import interval, table


STATES = ("Υ(1S)", "Υ(2S)", "Υ(3S)")
TITLES = {"helicity": ("σUL", "H₀", "H₁", "H₂"), "coefficients": ("σUL", "A₀", "A₁", "A₂")}
STEMS = ("sigmaUL", "A0", "A1", "A2")
SCOPES = ("Same resonance, pT and |Y|", "Different pT", "Different |Y|", "Different resonances")
renderer = REPO / "rabbit/rabbit/covariance_plot.py"


def span(a):
    return [interval(lo,hi) for lo,hi in zip(a[:-1],a[1:])]


def matrix_plot(cov, order, gen_pt, gen_y, basis, component=None, states=STATES):
    small = component is not None
    npt, ny = len(gen_pt)-1,len(gen_y)-1
    block = npt if small else npt*4
    ids = order[...,component].ravel() if small else order.ravel()
    fig, ax = plt.subplots(figsize=(12.3,10.8))
    fig.subplots_adjust(left=.14,right=.95,top=.86,bottom=.12)
    draw_matrix(ax,cov[np.ix_(ids,ids)],correlation=True,ticklabels=False,cmap="RdBu_r",linewidths=0,
                rasterized=True,cbar_kws={"shrink":.82,"pad":.025})
    cbar=ax.collections[0].colorbar
    cbar.set_label("Observed postfit correlation",fontsize=12)
    cbar.ax.tick_params(labelsize=10)
    groups = [f"{s}  y{y+1}" for s in states for y in range(ny)]
    ticks = np.arange(len(groups))*block + block/2
    if small:
        ticks_pt = np.arange(len(ids))+.5
        lows = [f"{x:g}" for x in gen_pt[:-1]] * len(groups)
        ax.set_xticks(ticks_pt, lows,fontsize=6.6,rotation=90)
        ax.set_yticks(ticks_pt, lows,fontsize=6.6,rotation=0)
        xgroup=ax.secondary_xaxis("top"); ygroup=ax.secondary_yaxis("right")
        xgroup.set_xticks(ticks,groups,fontsize=7.6,rotation=0)
        ygroup.set_yticks(ticks,groups,fontsize=7.6,rotation=90,va="center")
        for group_ax in (xgroup,ygroup):
            group_ax.tick_params(length=0,pad=3)
            group_ax.xaxis.set_minor_locator(NullLocator()); group_ax.yaxis.set_minor_locator(NullLocator())
    else:
        ax.set_xticks(ticks,groups,fontsize=9,rotation=32,ha="right")
        ax.set_yticks(ticks,groups,fontsize=9,rotation=0)
    for k in range(1,len(groups)):
        for line in (ax.axvline,ax.axhline):
            line(k*block,color="0.23",lw=1.1 if k%ny==0 else .52)
    ax.tick_params(axis="both",which="both",length=0,pad=2)
    ax.xaxis.set_minor_locator(NullLocator()); ax.yaxis.set_minor_locator(NullLocator())
    title = (f"{TITLES[basis][component]} across {len(ids)} generator bins" if small else
             ("Postfit correlations of σUL, A₀, A₁ and A₂" if basis=="coefficients" else
              "Postfit correlations of σUL, H₀, H₁ and H₂"))
    fig.text(.14,.957,title,fontsize=17,weight="bold",fontfamily="DejaVu Sans")
    ylabels = [f"y{i+1} = {lo:g}–{hi:g}" for i,(lo,hi) in enumerate(zip(gen_y[:-1],gen_y[1:]))]
    fig.text(.14,.923,"Pre-FSR |Y|    "+"      ".join(ylabels)+"      ·      16.8 fb⁻¹ (13 TeV)",
             fontsize=11,fontfamily="DejaVu Sans")
    if small:
        note = "Ticks give the lower pT edge in GeV. The final bin extends to infinity."
    else:
        note = ("Within each block, pT increases through "+", ".join(span(gen_pt))+" GeV.\n"
                +"Within each pT bin, the four entries run in the order "+", ".join(TITLES[basis])+".")
    fig.text(.14,.037,note,fontsize=10,fontfamily="DejaVu Sans")
    return fig


def write_matrices(study, basis, group, pt, rapidity):
    cov,corr=group["covariance"][:],group["correlation"][:]
    pre,post=group["prefit"][:],group["postfit"][:]
    shp=post.shape
    if shp!=(3,len(pt)-1,len(rapidity)-1,4) or cov.shape!=(post.size,post.size):
        raise ValueError(f"Unexpected {basis} dimensions")
    std=np.sqrt(cov.diagonal())
    np.testing.assert_allclose(cov,cov.T,rtol=1e-10,atol=1e-12)
    np.testing.assert_allclose(corr,cov/np.outer(std,std),rtol=1e-10,atol=1e-12)
    np.linalg.cholesky(cov)
    if not np.isfinite(post).all():
        raise ValueError("Nonfinite fitted observables")
    coords=np.indices(shp).reshape(4,-1)
    pretty = [f"{STATES[s]} {TITLES[basis][k]}, pT {span(pt)[p]}, |Y| {span(rapidity)[y]}"
              for s,p,y,k in zip(*coords)]
    # Store a fully labeled matrix and a numerical table in native C-order.
    for what,mat in (("correlation",corr),("covariance",cov)):
        with (study/f"postfit_{basis}_{what}.csv").open("w",newline="") as fp:
            writer=csv.writer(fp); writer.writerow(["observable",*pretty])
            writer.writerows([label,*row] for label,row in zip(pretty,mat))
    with (study/f"postfit_{basis}_values.csv").open("w",newline="") as fp:
        writer=csv.writer(fp)
        writer.writerow(["resonance","pt_low_GeV","pt_high_GeV","abs_y_low","abs_y_high","component","unit","prefit","postfit","stddev"])
        for i,(s,p,y,k) in enumerate(zip(*coords)):
            writer.writerow([STATES[s],pt[p],pt[p+1],rapidity[y],rapidity[y+1],
                             group["components"].asstr()[k],group["units"].asstr()[k],pre.flat[i],post.flat[i],std[i]])
    a,b=np.triu_indices(len(pretty),1)
    same=coords[:,a]==coords[:,b]
    domain=pt[coords[1,a]]>=20
    domain &= pt[coords[1,b]]>=20
    out={}
    for key,eligible in (("all",np.ones_like(a,dtype=bool)),("pt20",domain)):
        out[key]={}
        for label,mask in zip(SCOPES,(same[:3].all(axis=0),~same[1],~same[2],~same[0])):
            pool=np.flatnonzero(eligible&mask)
            best=pool[np.argmax(np.abs(corr[a[pool],b[pool]]))]
            i,j=a[best],b[best]
            out[key][label]=dict(rho=float(corr[i,j]),first=pretty[i],second=pretty[j])
    return out


def assemble(files, target):
    pdfunite=shutil.which("pdfunite")
    if pdfunite:
        subprocess.run([pdfunite,*files,target],check=True)
        return
    from pypdf import PdfWriter
    with PdfWriter() as writer:
        for path in files:
            writer.append(str(path))
        writer.write(str(target))


def main():
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument("study")
    p.add_argument("fit")
    p.add_argument("--report-only",action="store_true",help="Build the report and multipage PDFs using finished figures")
    args=p.parse_args()
    study,fit=Path(args.study),Path(args.fit)
    src=study/"observable_covariance.hdf5"; out=study/"plots"; out.mkdir(parents=True,exist_ok=True)
    hep.style.use(hep.style.ROOT)
    meta=dict(git_diff=source_diff([Path(__file__)]),
              input_sha256=hashlib.sha256(src.read_bytes()).hexdigest(),
              rabbit_matrix_renderer_sha256=hashlib.sha256(renderer.read_bytes()).hexdigest())
    corr_pdf=["postfit_coefficients_correlation","postfit_helicity_correlation",
              *[f"postfit_{name}_correlation" for name in STEMS]]
    result={}
    with h5py.File(src) as f:
        pt,y=f["gen_pt_edges"][:],f["gen_absy_edges"][:]
        np.testing.assert_array_equal(f["resonances"].asstr()[:],["Y1S","Y2S","Y3S"])
        np.testing.assert_array_equal(y,[0,.55,1.25,2.4])
        np.testing.assert_array_equal(pt,[0,20,22,24,26,28,32,38,48,np.inf])
        helicity=f["helicity/postfit"][:]
        model_rate=f["helicity/prefit"][:][...,0]
        if not args.report_only:
            # Display matrices grouped by resonance, then |Y|, then pT. The raw export retains the Rabbit order.
            order=np.arange(helicity.size).reshape(helicity.shape).transpose(0,2,1,3)
            for basis in ("coefficients","helicity"):
                group=f[basis]
                result[basis]=write_matrices(study,basis,group,pt,y)
                tasks=[(None,f"postfit_{basis}_correlation")]
                if basis=="coefficients":
                    tasks.extend((i,f"postfit_{s}_correlation") for i,s in enumerate(STEMS))
                cov=group["covariance"][:]
                for c,stem in tasks:
                    fig=matrix_plot(cov,order,pt,y,basis,c)
                    plot_tools.save_pdf_and_png(str(out),stem,fig)
                    output_tools.write_logfile(str(out),stem,args=args,wd=str(REPO),meta_info=meta)
                    plt.close(fig)
    if not args.report_only:
        (study/"postfit_correlation_summary.json").write_text(json.dumps(result,indent=2,allow_nan=False)+"\n")
        return
    result=json.loads((study/"postfit_correlation_summary.json").read_text())
    fitcheck=json.loads((fit/"masked_observed.json").read_text())["tests"]["observed"]
    with h5py.File(fit/"barrel_observed.hdf5") as f:
        np.testing.assert_allclose(f["helicity_pb"],helicity,atol=1e-8)
        cells=f["detector_cells"][:]
        obs,pre,post,dev=[f[k][:].reshape(len(cells),-1) for k in ("observed","prefit","postfit","deviance")]
        constraint=float(f["nuisance_constraint_deviance"][()]) if "nuisance_constraint_deviance" in f else 0.
        fitted_yields={}
        if "postfit_by_process" in f:
            fitted_yields=dict(zip(f["processes"].asstr()[:],f["postfit_by_process"][:]))
            np.testing.assert_allclose(sum(fitted_yields.values()),post.ravel(),atol=1e-8)
    np.testing.assert_allclose(dev.sum()+constraint,fitcheck["deviance"],rtol=1e-8)
    with h5py.File(fit/"upsilon_masked.hdf5") as card, h5py.File(fit/"barrel_response.hdf5") as response:
        constrained=list(card["upsilon/detector_nuisances"].asstr()[:]) if "upsilon/detector_nuisances" in card else []
        lumi=card["upsilon"].attrs["luminosity_pb_inverse"]
        lumi_factor=card["upsilon"].attrs.get("luminosity_uncertainty_factor")
        mapped_prefire="signal_prefiring_response_per_pb" in response
        dy_vp="dy_vacuum_polarization" in response.attrs
        processes=json.loads(response.attrs["processes"])
        background_samples=json.loads(response.attrs.get("background_samples","{}"))
        event_yields=response["nominal_pb"][:].reshape(len(processes),len(cells),-1)*lumi
    eig=np.linalg.eigvalsh(density_matrices(helicity.reshape(-1,4)))[:,0].reshape(helicity.shape[:-1])
    unphysical=np.argwhere(eig<0)
    rate=helicity[...,0]
    groups=[]
    spectra=[]
    for jy,sv in product(range(len(y)-1),range(len(STATES))):
        stems=[f"spectra_Y{sv+1}S_y{jy+1}_{c}" for c in STEMS]
        groups.append([interval(y[jy],y[jy+1]),STATES[sv],*[f'<a href="{stem}.pdf">{title}</a>' for stem,title in zip(stems,TITLES["coefficients"])]])
        spectra.extend(out/f"{stem}.pdf" for stem in stems)
    for name,files in (("unfolded_spectra",spectra),("generator_correlations",[out/f"{c}.pdf" for c in corr_pdf])):
        if any(not path.is_file() or not path.stat().st_size for path in files):
            raise ValueError("Missing files for "+name)
        assemble(files,out/f"{name}.pdf")
        output_tools.write_logfile(str(out),name,args=args,wd=str(REPO),meta_info={**meta,"pages":[s.name for s in files]})
    h=["""<!doctype html><html lang="en"><meta charset="utf-8"><meta name="viewport" content="width=device-width">
    <title>Combined observed Υ unfolding</title><style>
    body{font:16px/1.5 system-ui,sans-serif;max-width:72em;margin:2em auto;padding:0 1em;color:#192f41}
    h1,h2{line-height:1.2}h2{margin-top:1.6em}td,th{padding:.35em .65em;text-align:right;border-bottom:1px solid #cbd4db;
    font-variant-numeric:tabular-nums}td:first-child,th:first-child{text-align:left}table{border-collapse:collapse}
    thead{background:#eef4f6}img{max-width:100%}.scroll{overflow:auto}a{color:#145a85}</style>
    <main><h1>Combined observed Υ unfolding</h1>
    <p>2016 post-VFP MuOnia, 16.8068 fb⁻¹ at 13 TeV. One Rabbit likelihood combines two reconstructed
    barrel rapidity intervals and the forward highPT category. Each interval contains 16 p<sub>T</sub> bins,
    ten mass bins and 6 × 6 Collins–Soper angular bins. Three masked generator channels share 324 freely
    fitted helicity cross sections. The fit profiles the nominal template statistical uncertainties.</p>"""]
    h.append(f"""<p>The fit uses {int(obs.sum()):,} observed events in {obs.size:,} detector bins.
    Its saturated deviance including constraints is {fitcheck["deviance"]:,.1f} for {fitcheck["ndof"]:,}
    degrees of freedom.</p>""")
    h.append(table(["Measured channel","Detector bins","Observed","Prefit","Postfit","Deviance contribution"],
                   ([name,f"{obs[mask].size:,}",f"{obs[mask].sum():,.0f}",f"{pre[mask].sum():,.0f}",
                     f"{post[mask].sum():,.0f}",f"{dev[mask].sum():,.1f}"] for name,mask in
                    (("Barrel",cells[:,0]==1),("HighPT",cells[:,0]==2)))))
    if constrained:
        h.append(f"""<h2>Background and detector model</h2><p>The likelihood profiles {fitcheck["n_profiled_nuisances"]}
        detector-level nuisance parameters shared between the two categories. Their Gaussian constraint contributes
        {constraint:,.1f} to the saturated deviance, in addition to the channel contributions above.</p>""")
        rows=[]
        for proc, yields in zip(processes,event_yields):
            row=[proc,*(f"{yields[cells[:,0]==k].sum():,.2f}" for k in (1,2)),f"{yields.sum():,.2f}"]
            if fitted_yields:
                row.append(f"{fitted_yields[proc].sum():,.2f}")
            rows.append(row)
        titles=["Process","Barrel prefit","HighPT prefit","Combined prefit"]
        if fitted_yields:
            titles.append("Combined postfit")
        h.append(table(titles,rows))
        dy=fitcheck.get("dy_continuum")
        if dy:
            h.append(f"<p>The combined μμ continuum changes from {dy['prefit_events']:,.0f} to "
                     f"{dy['postfit_events']:,.0f} fitted events. It has {dy['negative_postfit_bins']:,} "
                     f"negative detector-bin predictions after profiling ({dy['negative_prefit_bins']:,} prefit).</p>")
        rows=[]
        for sample,process in background_samples.items():
            with h5py.File(fit/f"fill_{sample}.hdf5") as shard:
                if shard.attrs["process"]!=process:
                    raise ValueError(f"Process mismatch for {sample}")
                nominal=shard["nominal_pb"][:].sum(axis=0).reshape(len(cells),-1)*lumi
                variance=shard["sumw2_pb2"][:].sum(axis=0).reshape(len(cells),-1)*lumi**2
            rows.append([sample,process,*(f"{nominal[cells[:,0]==k].sum():,.2f} ± "
                                          f"{np.sqrt(variance[cells[:,0]==k].sum()):,.2f}" for k in (1,2))])
        h.append("<details><summary>Physical background samples and their MC statistical errors</summary>"
                 +table(["Sample","Process","Barrel events","HighPT events"],rows)+"</details>")
        if "GGToLLMass5to50" in background_samples:
            h.append("<p>The low-mass γγ and the two qγ backgrounds combine muon-filtered simulation "
                     "with inclusive simulation on complementary generator selections. This covers "
                     "reconstructed candidates below the muon-filter threshold.</p>")
        pulls=fitcheck["nuisance_pulls"]
        if pulls:
            h.append("<p>The largest absolute postfit nuisance pulls are shown in units of their Gaussian prior widths.</p>")
            h.append(table(["Nuisance","Postfit pull","Postfit uncertainty"],
                           ([x["name"],f'{x["pull"]:+.2f}',f'{x["postfit_error_in_prior_sigma"]:.2f}']
                            for x in pulls[:6])))
        h.append("""<p>The mW normalization factors are 1.06 for the combined top contribution, 1.16 for
        diboson, 1.10 for γγ, and 1.25 for qγ. W→μν, W→τν and Z→ττ use the mW defaults with no
        independent rate nuisance. The additive Rabbit model matches the mW rate factors at ±1 standard deviation.
        Both DY slices share 100 NNPDF3.1 Hessian directions, an
        α<sub>s</sub> variation of ±0.0015, and a seven-point scale envelope. The central PDF is the
        production PDF. For 10–50 GeV the native variation ratios multiply the nominal large-p<sub>T</sub>-scale
        weight because the sample stores only its central value.</p>""")
        if dy_vp:
            h.append("<p>Each DY event carries the sign of its generator weight. The continuum correction "
                     "uses the SCETLib photon-exchange weight at the hard pre-FSR LHE dimuon mass.</p>")
        if mapped_prefire:
            h.append("<p>The 2016 post-VFP muon L1 prefiring map weights both selected Υ ALCARECO tracks, "
                     "assuming they pass loose muon identification. For v9 backgrounds the calculation uses "
                     "the loose muon collection and the stored ECAL prefiring weights. Twelve independent "
                     "statistical variations cover eleven |η| regions and the dedicated 2016 hotspot. "
                     "The systematic variation changes the fitted plateau coherently. "
                     "Signal variations follow the fitted helicity cross sections.</p>")
            if lumi_factor:
                h.append(f"<p>A common {100*(lumi_factor-1):.1f}% luminosity uncertainty applies to all "
                         "simulation yields in both detector categories. The masked generator channels report "
                         "the fitted cross sections in pb. "
                         '<a href="../prefiring_lumi_summary.html">Prefiring validation and fit comparison</a>.</p>')
        else:
            h.append("""<p>All v9 backgrounds use ECAL and muon L1 prefiring survival probabilities. The model varies
        ECAL, muon statistical, and muon systematic components separately. The v15 Υ ALCARECO samples
        lack both the event weights and the full object collections needed to reproduce them. Signal
        and signal feed-in have no prefiring correction or variation in this fit.</p>""")
        h.append("<p>The v9 backgrounds use track isolation and station-count requirements to approximate "
                 "the v15 ALCARECO selection.</p>")
        audit=fit/"prefiring_inventory.json"
        if audit.is_file():
            states=json.loads(audit.read_text())["signal"]
            h.append(table(["Signal generator p<sub>T</sub> slice","Files checked","Files with prefiring weights"],
                           ([name,state["files_checked"],sum(x["files"] for x in state["schemas"] if x["native_prefiring"])]
                            for name,state in states.items())))
    h.append("""<h2>Unfolded spectra</h2><p>The nominal isotropic model has A₀ = 2/3, A₁ = A₂ = 0.
    The observed unfolded rates include the dimuon branching fraction and are in pb per pre-FSR p<sub>T</sub> bin.
    The last bin is p<sub>T</sub> ≥ 48 GeV. The rate panels give model / unfolded data, and the coefficient
    panels give model − unfolded data. The plotted errors use the postfit covariance, with linear error
    propagation for Aᵢ = Hᵢ/σUL. <a href="unfolded_spectra.pdf">Open all 36 spectra</a>.</p>""")
    h.append(table(["Pre-FSR |Y|","Resonance",*TITLES["coefficients"]],groups))
    if np.all(rate>0):
        ratios=model_rate/rate
        eligible=np.broadcast_to((pt[:-1]>=20)[None,:,None],rate.shape)
        s,i,j=np.unravel_index(np.where(eligible,ratios,-np.inf).argmax(),ratios.shape)
        h.append(f"<p>For generator p<sub>T</sub> ≥ 20 GeV, the largest model / unfolded rate ratio is "
                 f"{ratios[s,i,j]:.2f} for {STATES[s]} at |Y| {interval(y[j],y[j+1])}, "
                 f"p<sub>T</sub> {interval(pt[i],pt[i+1])} GeV. The model gives {model_rate[s,i,j]:.3g} pb "
                 f"and the unfolded rate is {rate[s,i,j]:.3g} pb in this bin.</p>")
    h.append(f"""<p>{(rate>0).sum()} of {rate.size} unfolded rates are positive.
    The unconstrained linear model gives {len(unphysical)} spin-density matrices with a negative
    central eigenvalue. This is a physicality check on the fitted central values.</p>""")
    if len(unphysical):
        spin_rows=[]
        # Propagate each eigenvalue at the fitted point using its local four-dimensional covariance.
        with h5py.File(src) as f:
            cov=f["helicity/covariance"][:]
        derivatives=density_matrices(np.eye(4))
        for s,i,j in unphysical:
            matrix=density_matrices(helicity[s,i,j][None,:])[0]
            v=np.linalg.eigh(matrix)[1][:,0]
            grad=np.einsum("i,kij,j->k",v,derivatives,v)
            first=np.ravel_multi_index((s,i,j,0),helicity.shape)
            local=cov[first:first+4,first:first+4]
            err=np.sqrt(grad @ local @ grad)
            spin_rows.append([STATES[s],interval(y[j],y[j+1]),interval(pt[i],pt[i+1]),
                              f"{eig[s,i,j]:.4g}",f"{err:.4g}",f"{eig[s,i,j]/err:+.2f}"])
        h.append(table(["Resonance","Pre-FSR |Y|","Pre-FSR p<sub>T</sub> (GeV)","Smallest eigenvalue (pb)",
                        "Linearized postfit error (pb)","Eigenvalue / error"],spin_rows))
    h.append("""<h2>Postfit correlations across generator bins</h2><p>The full matrices include all 324
    observables. The single-observable views cover the 81 bins in resonance, |Y| and p<sub>T</sub>.
    In each figure the nine kinematic blocks are ordered by resonance, then |Y|.
    <a href="generator_correlations.pdf">Open the six-page correlation atlas</a>.</p>""")
    h.append(table(["Matrix","Postfit correlation"],
                   ([name,f'<a href="{stem}.pdf">PDF</a>'] for name,stem in zip(
                       ("σUL, A₀, A₁, A₂ (324 × 324)","σUL, H₀, H₁, H₂ (324 × 324)",*TITLES["coefficients"]),corr_pdf))))
    h.append("""<p>Each row below gives the pair with the largest absolute correlation in the indicated
    selection, keeping its fitted sign. Cross-p<sub>T</sub>, cross-|Y| and cross-resonance selections allow
    the other coordinates and the observable to differ. The p<sub>T</sub> ≥ 20 GeV selection restricts both
    entries in the pair.</p>""")
    for basis in ("coefficients","helicity"):
        h.append("<h3>"+("Rate and angular coefficients" if basis=="coefficients" else "Helicity cross sections")+"</h3>")
        rows=[]
        for label in SCOPES:
            row=result[basis]["all"][label]; above=result[basis]["pt20"][label]
            for selection,pair in (("All",row),("≥20 GeV",above)):
                rows.append([label,selection,pair["first"],pair["second"],f'{pair["rho"]:+.4f}'])
        h.append(table(["Selection","Pre-FSR p<sub>T</sub>","First observable","Second observable","ρ"],rows))
    h.append("""<p>The lowest p<sub>T</sub> point denotes 0–20 GeV at generator level. Its response includes the
    extrapolation below the reconstructed 13 GeV threshold using the simulated within-bin spectrum.</p></main></html>""")
    (out/"joint_unfolding.html").write_text("\n".join(h))


if __name__=="__main__":
    main()
