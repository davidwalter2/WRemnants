"""Compare the single-trigger dimuon validation to the unfolded Υ prediction."""
import argparse
import hashlib
from html import escape
import json
from pathlib import Path

import h5py
import hist
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import mplhep as hep
import numpy as np
from wums import boostHistHelpers as hh, ioutils, output_tools, plot_tools

from plot_upsilon_unfolding import REPO, source_diff
from validate_unfolded_mz import BASE
from wremnants.upsilon_reweighting import DEFAULT_PAYLOAD, STATES

VARIABLES = {"ptll": r"Dimuon $p_{\mathrm{T}}$ [GeV]", "yll": r"Dimuon rapidity $y$",
             "cosThetaStarll": r"$\cos\theta^{*}$ (Collins–Soper)"}
WINDOWS = [(9.2, 9.7), (9.85, 10.15), (10.2, 10.5)]
BASELINE = "https://submit.mit.edu/~david_w/CMS/WMass/261126_dimuon_mll2to20_fullStat/kinematics_literatureXsec/"
GROUPS = ["Other", "Charmonium", "DY", "Υ(3S)", "Υ(2S)", "Υ(1S)"]
COLORS = ["#b3b4b6", "#9483aa", "#7eacc9", "#e3b359", "#d68d5d", "#a34f48"]


def group(name):
    if name.startswith("SingleMuon"): return "Data"
    if name in STATES: return f"Υ({STATES.index(name)+1}S)"
    if name.startswith(("Zmumu2to10", "Zmumu10to50")): return "DY"
    if name.startswith(("JPsiToMuMu", "Psi2SToMuMu")): return "Charmonium"
    return "Other"


def spectrum(source, window, variable):
    h = source["output"]["nominal_mllCat"].get()[{"mllRegion": window + 3}]
    # Same integration of pT flows and regular rapidity/angular bins as the historical stack.
    return hh.projectNoFlow(h, variable, ["ptll"])


def mass_projection(source, name, window):
    h = source["output"][name].get()
    if "mllRegion" in h.axes.name:
        return h[{"mllRegion": window + 3}]
    edges = h.axes["mll"].edges
    lo, hi = np.searchsorted(edges, WINDOWS[window])
    np.testing.assert_allclose(edges[[lo, hi]], WINDOWS[window], atol=1e-12)
    return h[{"mll": slice(int(lo), int(hi), hist.sum)}]


def collect(path, response, target):
    with h5py.File(path) as f:
        procs = {k: ioutils.pickle_load_h5py(f[k]) for k in f if not k.startswith("meta")}
        lumi = sum(x.get("lumi", 0) for x in procs.values())
        if not 16 < lumi < 17:
            raise ValueError(f"Unexpected validation luminosity {lumi}")
        grids = {}
        for w in range(3):
            for var in VARIABLES:
                key = (w, var)
                histograms = {}
                for proc, record in procs.items():
                    h = spectrum(record, w, var)
                    factor = 1 if group(proc) == "Data" else (record["dataset"]["xsec"] / record["weight_sum"] *
                               lumi * 1000 * record.get("gen_filter_eff", 1))
                    histograms[proc] = (h.values() * factor, h.variances() * factor**2)
                    if proc == STATES[0]:
                        edges = h.axes[0].edges
                groups = {}
                for proc, pair in histograms.items():
                    name = group(proc)
                    if name not in groups:
                        groups[name] = np.zeros((2, len(edges)-1))
                    groups[name] += pair
                grids[key] = dict(edges=edges, groups=groups)
                if not response:
                    continue
                jacobians, support = [], []
                for i, proc in enumerate(STATES):
                    r = procs[proc]
                    factor = r["dataset"]["xsec"] / r["weight_sum"] * lumi * 1000 * r.get("gen_filter_eff", 1)
                    derivative = mass_projection(r, f"nominal_mllRegions_dH_{var}", w)
                    jac = derivative.project(var, "genPtBin", "genAbsYBin", "helicity").values() * factor
                    status = mass_projection(r, f"nominal_mllRegions_support_{var}", w)
                    contrib = status.project(var, "genSupport", "negativeWeight").values() * factor
                    np.testing.assert_allclose(contrib.sum(axis=(1, 2)), histograms[proc][0], rtol=2e-8, atol=2e-7)
                    np.testing.assert_allclose(np.einsum("bpya,pya->b", jac, target[i]) + contrib[:,0,:].sum(axis=1),
                                               histograms[proc][0], rtol=2e-8, atol=2e-7)
                    jacobians.append(jac)
                    support.append(contrib)
                grids[key]["jac"] = np.stack(jacobians, axis=1)
                grids[key]["support"] = np.sum(support, axis=0)
    return lumi, grids


def metrics(obs, pred, cov):
    # Dataset overlap and systematics shared between the two selections are unknown.
    # These residual diagnostics are reported separately for each projection.
    keep = (pred > 0) | (obs > 0)
    if np.any(pred[keep] <= 0): raise ValueError("Nonpositive occupied prediction")
    p, d = pred[keep], obs[keep]
    v = cov[np.ix_(keep, keep)] + np.diag(p)
    delta = d-p
    scale = (p @ np.linalg.solve(v,d)) / (p @ np.linalg.solve(v,p))
    shape = d - scale*p
    return dict(chi2=float(delta @ np.linalg.solve(v,delta)), bins=len(p),
                shape_chi2=float(shape @ np.linalg.solve(v,shape)), shape_dof=len(p)-1,
                profiled_scale=float(scale))


def compare(old, new, target, target_cov, source, source_cov):
    np.testing.assert_array_equal(old["edges"], new["edges"])
    a, b = old["groups"], new["groups"]
    np.testing.assert_array_equal(a["Data"], b["Data"])
    for key in ("Charmonium", "Other"):
        np.testing.assert_allclose(a[key], b[key], rtol=1e-11, atol=1e-7)
    d = b["Data"][0]
    pre, prevar = sum(a[k] for k in GROUPS)
    post, postvar = sum(b[k] for k in GROUPS)
    vp_only = pre - a["DY"][0] + b["DY"][0]
    jac = new["jac"].reshape(len(d), -1)
    isotropic = np.zeros_like(target)
    isotropic[...,0] = target[...,0]
    isotropic[...,1] = 2. / 3. * target[...,0]
    angular_changes = np.einsum("bspya,spya->ba", new["jac"], target - isotropic)[:,1:]
    rates_only = post - angular_changes.sum(axis=1)
    dsrc = source_jacobian(new["jac"], target, source)
    cov_h = jac @ target_cov @ jac.T
    cov_src = dsrc @ source_cov @ dsrc.T
    cov_model = cov_h + cov_src + np.diag(postvar)
    out = dict(edges=new["edges"], data=d, literature=pre, vp_only=vp_only, rates_only=rates_only, updated=post,
               mc_variance=postvar, unfolding_covariance=cov_h, source_integration_covariance=cov_src,
               prediction_covariance=cov_model, components={k:b[k][0] for k in GROUPS},
               yield_changes_from_A0_A1_A2=angular_changes,
               fitted_support=new["support"].sum(axis=2), negative_weight_yield=new["support"][:,:,1].sum(axis=1),
               literature_metrics=metrics(d,pre,np.diag(prevar)), updated_metrics=metrics(d,post,cov_model))
    out["integrals"] = dict(data=d.sum(), literature=pre.sum(), vp_only=vp_only.sum(), rates_only=rates_only.sum(), updated=post.sum(),
                            data_over_updated=d.sum()/post.sum(), mc_stat=np.sqrt(postvar.sum()),
                            unfolded_error=np.sqrt(max(0,cov_h.sum())), source_error=np.sqrt(max(0,cov_src.sum())),
                            predicted_error=np.sqrt(cov_model.sum()))
    return out


def source_jacobian(jac, target, source):
    return (-np.einsum("bspya,spya->bspy", jac, target) / source).reshape(len(jac), -1)


def joint_yields(regions, new, target, target_cov, source, source_cov):
    projections = [r["yll"] for r in regions]
    jac = np.stack([new[i, "yll"]["jac"].sum(axis=0) for i in range(len(regions))])
    j = jac.reshape(len(regions), -1)
    g = source_jacobian(jac, target, source)
    cov = (j @ target_cov @ j.T + g @ source_cov @ g.T
           + np.diag([p["mc_variance"].sum() for p in projections]))
    np.testing.assert_allclose(np.diag(cov), [p["prediction_covariance"].sum() for p in projections])
    data = np.array([p["integrals"]["data"] for p in projections])
    prediction = np.array([p["integrals"]["updated"] for p in projections])
    support = np.stack([p["fitted_support"].sum(axis=0) for p in projections])
    return dict(covariance=cov, metrics=metrics(data, prediction, cov),
                support_fraction=support / support.sum(axis=1, keepdims=True),
                support_order=["outside or unidentified", "in domain with pT below 20 GeV", "in domain with pT at least 20 GeV"])


def draw(directory, region, var, block, args, meta, lumi):
    hep.style.use(hep.style.ROOT)
    fig, (ax, ratio) = plt.subplots(2, 1, figsize=(8.2,7.3), sharex=True,
                                    gridspec_kw={"height_ratios":[3,1.28],"hspace":.07})
    fig.subplots_adjust(left=.13,right=.97,bottom=.13,top=.90)
    edges=block["edges"]; centers=(edges[:-1]+edges[1:])/2
    widths=np.diff(edges) if var=="ptll" else np.ones(len(centers))
    stack=np.zeros_like(centers); obs=block["data"]; pred=block["updated"]
    for label,color in zip(GROUPS,COLORS):
        nxt=stack+block["components"][label]/widths
        ax.stairs(nxt,edges,baseline=stack,fill=True,color=color,label=label)
        stack=nxt
    err=np.sqrt(np.diag(block["prediction_covariance"]))
    def band(target,center,delta,label=None):
        target.fill_between(edges,np.r_[center-delta,(center-delta)[-1]],np.r_[center+delta,(center+delta)[-1]],
                            step="post",color="#172736",alpha=.22,lw=0,label=label)
    band(ax,pred/widths,err/widths,"Prediction unc.")
    ax.stairs(block["literature"]/widths, edges, baseline=None, color="#344454",ls="--",lw=1.8,label="Published prediction")
    ax.errorbar(centers, obs/widths,yerr=np.sqrt(obs)/widths,fmt="o",color="black",ms=3.8,lw=1,label="Data")
    ax.set_ylabel("Events / GeV" if var=="ptll" else "Events",fontsize=14)
    if var=="ptll":
        ax.set_yscale("log"); ax.set_ylim(max(.015,min((pred/widths)[pred>0])*.35), max(np.max(obs/widths),np.max(stack))*4)
    else: ax.set_ylim(0,max(np.max((pred+err)/widths),np.max(obs/widths),np.max(block["literature"]/widths))*1.45)
    ax.legend(ncol=3,fontsize=10,loc="upper right",frameon=False,handlelength=1.7,columnspacing=.8)
    lo,hi=WINDOWS[region]
    ax.set_title(fr"$\Upsilon$({region+1}S) window    {lo:g}–{hi:g} GeV",loc="left",fontsize=14)
    ax.set_title(fr"{lumi:.2f} fb$^{{-1}}$ (13 TeV)",loc="right",fontsize=12)
    good=pred>0
    band(ratio,np.ones(len(pred)),np.divide(err,pred,out=np.zeros_like(err),where=good))
    ratio.axhline(1,color="#283746",lw=1)
    shown = block["literature"] > 0
    ratio.plot(centers[shown],obs[shown]/block["literature"][shown],ls="none",marker="o",ms=4,mfc="none",mec="#6e7c8a",label="Published")
    ratio.errorbar(centers[good],obs[good]/pred[good],yerr=np.sqrt(obs[good])/pred[good],fmt="o",color="black",ms=3.5,lw=1,label="Updated")
    ratio.set_xlim(edges[0], edges[-1])
    ratio.set_ylabel("Data / pred.",fontsize=13)
    ratio.set_ylim(0,max(2.,np.max((obs[good]+np.sqrt(obs[good]))/pred[good])*1.06))
    ratio.set_xlabel(VARIABLES[var],fontsize=15)
    for panel in (ax,ratio):panel.tick_params(labelsize=11)
    ratio.legend(loc="best",fontsize=9,ncol=2,frameon=False)
    stem=var
    plot_tools.save_pdf_and_png(str(directory),stem,fig);plt.close(fig)
    output_tools.write_logfile(str(directory),stem,args=args,wd=str(REPO),meta_info=meta)


def html(out, regions, joint, control_ratios):
    page=['<!doctype html><html lang="en"><meta charset="utf-8"><meta name="viewport" content="width=device-width">',
          '<title>Single-trigger dimuon validation of the unfolded Υ spectra</title><style>body{font:16px/1.5 system-ui,sans-serif;max-width:72rem;margin:2rem auto;padding:0 1rem}table{border-collapse:collapse}td,th{padding:.3rem .6rem;text-align:right;border-bottom:1px solid #ccc}.scroll{overflow:auto}.grid{display:grid;grid-template-columns:repeat(auto-fit,minmax(15rem,1fr));gap:.8rem}.grid img{width:100%}</style><main>',
          '<h1>Single-trigger dimuon validation of the unfolded Υ spectra</h1>',
          '<p>The 2016 post-VFP SingleMuon sample requires an isolated trigger-matched muon with 26–60 GeV in p<sub>T</sub> and an isolated loose partner above 3 GeV. The comparison retains the original selection, Kalman tracks, trigger-muon scale factors and mass windows. All three resonances, including migration into neighboring windows, enter every prediction.</p>',
          '<p>The published prediction uses the literature normalizations. The intermediate prediction changes only the DY continuum by applying the SCETLib vacuum-polarization weight at the hard dilepton mass. The updated prediction also weights each Υ decay using its unfolded pre-FSR rate and Collins–Soper helicity cross sections. The nominal luminosity is used in this independent histogram production.</p>',
          '<h2>Window yields</h2><div class="scroll"><table><tr><th>Window</th><th>Data</th><th>Published</th><th>DY VP only</th><th>VP + Υ rates¹</th><th>VP + Υ rates and angles</th><th>Data / updated</th></tr>']
    for i,reg in enumerate(regions):
        v=reg["yll"]["integrals"]
        page.append(f'<tr><td>Υ({i+1}S)</td><td>{v["data"]:,.0f}</td><td>{v["literature"]:,.0f}</td><td>{v["vp_only"]:,.0f}</td><td>{v["rates_only"]:,.0f}</td><td>{v["updated"]:,.0f} ± {v["predicted_error"]:,.0f}</td><td>{v["data_over_updated"]:.3f}</td></tr>')
    page.append('</table></div><p>¹ The rates-only prediction uses the measured σ<sub>UL</sub> in each generator bin and an isotropic decay (A₀ = 2/3, A₁ = A₂ = 0). The last prediction uses the measured angular coefficients in the same bins.</p>'
                '<p>Yields use the rapidity projection, including the reconstructed p<sub>T</sub> flow bins. Prediction uncertainties combine weighted MC statistics, the fitted cross-resonance helicity covariance and the integration covariance of the simulated generator reference. Error bars on data are statistical.</p>')
    page.append(f'<p>Across the three disjoint windows the absolute-yield χ² is {joint["metrics"]["chi2"]:.1f} for 3 bins, including correlations from the unfolding and generator reference. The fractions of the predicted Υ yields outside the unfolded region or without an identified decay are '
                + ', '.join(f'{100*row[0]:.2f}%' for row in joint["support_fraction"])
                + ' in ascending mass order. Those events retain their original generator weights.</p>')
    page.append('<p>The final generator p<sub>T</sub> bin starts at 48 GeV and extends to infinity. Within each rapidity slice, the transfer applies one fitted rate and one set of angular coefficients across that entire bin. The generator supplies the p<sub>T</sub> shape within it.</p>')
    page.append('<h2>Single-muon transfer check</h2><div class="scroll"><table><tr><th>Window</th>'
                '<th>Data / updated, 25–30 GeV</th><th>Data / updated, 70–100 GeV</th>'
                '<th>DY fraction, 70–100 GeV</th></tr>')
    for i,reg in enumerate(regions):
        b=reg["ptll"]
        edges=np.asarray(b["edges"])
        low=(edges[:-1]>=25) & (edges[1:]<=30)
        high=(edges[:-1]>=70) & (edges[1:]<=100)
        summarize=lambda values,mask: np.asarray(values)[mask].sum()
        low_ratio=summarize(b["data"],low)/summarize(b["updated"],low)
        high_ratio=summarize(b["data"],high)/summarize(b["updated"],high)
        dy_fraction=summarize(b["components"]["DY"],high)/summarize(b["updated"],high)
        page.append(f'<tr><td>Υ({i+1}S)</td><td>{low_ratio:.3f}</td><td>{high_ratio:.3f}</td><td>{100*dy_fraction:.1f}%</td></tr>')
    page.append('</table></div><p>The updated model describes the integrated yields more closely. In all three windows the data-to-prediction ratio falls with dimuon p<sub>T</sub> between these two intervals. The residual slope limits transfer to the single-muon W-mass analysis. Both the Υ signal within the open generator bin and the sizable DY continuum enter this test.</p>')
    for i,reg in enumerate(regions):
        base=f"Upsilon{i+1}S";page.append(f'<h2>Υ({i+1}S), {WINDOWS[i][0]:g}–{WINDOWS[i][1]:g} GeV</h2><div class="grid">')
        for var in VARIABLES:
            page.append(f'<a href="{base}/{var}.pdf"><img src="{base}/{var}.png" alt="{escape(var)} data and predictions"></a>')
        page.append('</div><div class="scroll"><table><tr><th>Projection</th><th>Published χ² / bins</th><th>Updated χ² / bins</th><th>Updated shape χ² / dof</th></tr>')
        for var,block in reg.items():
            old,new=block["literature_metrics"],block["updated_metrics"]
            page.append(f'<tr><td>{var}</td><td>{old["chi2"]:.1f} / {old["bins"]}</td><td>{new["chi2"]:.1f} / {new["bins"]}</td><td>{new["shape_chi2"]:.1f} / {new["shape_dof"]}</td></tr>')
        page.append('</table></div>')
    page.append('<p>The χ² values compare absolute counts using expected Poisson data variance and the prediction covariance. The shape statistic profiles an overall scale for its projection. The published diagnostic includes MC statistics. Shared events or nuisance correlations between the dimuon validation and the unfolding, and other detector or background uncertainties in the validation, are omitted. Each projection uses the same events and is reported separately.</p>')
    page.append('<h2>Generator and selection checks</h2><p>The generator reference uses the dedicated single-muon-filtered production cards, including their feed-down decays. Its normalization uses the catalog cross sections and measured filter efficiencies. Its independent Pythia integration precedes PHOTOS and the muon filter. For a generator-level muon above 28 GeV with |η| &lt; 2.25 and parent |Y| &lt; 2.4, the original filtered NanoAOD yields divided by the reference yields are '
                + ', '.join(f'{v:.3f}' for v in control_ratios) + ' for the three states in mass order.</p>'
                '<p>The DY prediction retains the archived CT18Z, scale and QCD corrections for this comparison. The MuOnia unfolding and the single-muon validation use different trigger and muon selections. The MuOnia response relies on simulated dimuon trigger and reconstruction efficiencies, while the single-muon validation applies measured scale factors to the triggering muon.</p>')
    page.append(f'<p><a href="{BASELINE}">Original literature-normalized plots</a> · <a href="https://submit.mit.edu/~david_w/CMS/Unfolding/261201_upsilon_prefire_lumi/spectra/joint_unfolding.html">Unfolded input measurement</a></p></main></html>')
    (out/"validation.html").write_text("\n".join(page)+"\n")


def as_json(value):
    if isinstance(value,np.ndarray):return value.tolist()
    if isinstance(value,np.generic):return value.item()
    raise TypeError(type(value).__name__)


def main():
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument("--before",default=str(BASE))
    p.add_argument("--after",default=".upsilon_mz_validation/corrected.hdf5")
    p.add_argument("--fit",default=".upsilon_barrel/prefire_lumi/barrel_observed.hdf5")
    p.add_argument("--payload",default=str(DEFAULT_PAYLOAD))
    p.add_argument("--nano-audit",default=".upsilon_mz_reweight/nano_source_audit.json")
    p.add_argument("--outdir",default=".upsilon_mz_validation/plots")
    args=p.parse_args()
    with h5py.File(args.fit) as f:
        target=f["helicity_pb"][:];cov=f["helicity_covariance_pb2"][:]
    pay=json.loads(Path(args.payload).read_text())
    np.testing.assert_allclose(target,np.asarray(pay["target_helicities_pb"]),rtol=1e-12,atol=1e-12)
    source=np.asarray(pay["unfiltered_source_pb"]);scov=np.asarray(pay["source_covariance_pb2"])
    lumi,old=collect(args.before,False,target);lumi2,new=collect(args.after,True,target)
    np.testing.assert_equal(lumi,lumi2)
    out=Path(args.outdir);out.mkdir(parents=True,exist_ok=True)
    meta={"source_diff":source_diff([Path(__file__)]),"sha256":{k:hashlib.sha256(Path(getattr(args,k)).read_bytes()).hexdigest() for k in ("before","after","fit","payload","nano_audit")}}
    if pay["unfolded_sha256"] != meta["sha256"]["fit"]:
        raise ValueError("Fit covariance and weight payload have different fit provenance")
    with h5py.File(args.after) as f:
        production=ioutils.pickle_load_h5py(f["meta_info"])["unfolded_mz_validation"]
        if production["unfolded_payload_sha256"] != meta["sha256"]["payload"]:
            raise ValueError("Production and report used different weight payloads")
    regions=[]
    for w in range(3):
        directory=out/f"Upsilon{w+1}S";directory.mkdir(exist_ok=True)
        region={}
        for var in VARIABLES:
            key=w,var
            block=compare(old[key],new[key],target,cov,source,scov)
            draw(directory,w,var,block,args,meta,lumi);region[var]=block
        regions.append(region)
    joint=joint_yields(regions,new,target,cov,source,scov)
    audit=json.loads(Path(args.nano_audit).read_text())
    control_ratios=[]
    for i,state in enumerate(STATES,1):
        native=pay["sources"][f"Y{i}S"]
        nano=audit[state]
        control_ratios.append(native["filtered_catalog_xsec_pb"]*nano["born_muon_control"] /
                              (nano["events"]*native["born_muon_pt28_abseta225_gen_absy24_pb"]))
    html(out,regions,joint,control_ratios)
    data={"luminosity_fb":lumi,"sha256":meta["sha256"],"windows_GeV":WINDOWS,"joint_yields":joint,
          "nano_over_generator_control":control_ratios,"regions":regions}
    (out/"validation.json").write_text(json.dumps(data,default=as_json,indent=1,allow_nan=False)+"\n")


if __name__=="__main__":
    main()
