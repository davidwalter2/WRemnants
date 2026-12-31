"""Low-mass dimuon veto efficiencies and truth companion composition."""
import argparse
import csv
import json
from pathlib import Path

import hist

import h5py
import hdf5plugin  # noqa: F401
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import mplhep as hep
import numpy as np
from wums import ioutils, output_tools, plot_tools
from summarize_companion_scan import DY, BOTTOM

hep.style.use(hep.style.ROOT)
ROOT = Path(__file__).resolve().parents[3]
BASE = Path("/ceph/submit/data/user/d/david_w/WMassAnalysis")
GROUPS = {"DY": DY[:2], "Y": BOTTOM}
LABEL = {"DY": r"DY $m_{\mu\mu}<10$ GeV", "Y": r"$\Upsilon$(1S, 2S, 3S)",
         DY[0]: r"DY $m_{\mu\mu}<2$ GeV", DY[1]: r"DY $2$–$10$ GeV",
         **{k: rf"$\Upsilon$({n}S)" for n,k in enumerate(BOTTOM,1)}}
COLOR = {"DY": "lightskyblue", "Y": "#00CC99", DY[0]: "#a96b59", DY[1]: "#964a8b",
         **dict(zip(BOTTOM, ["#00CC99", "#009973", "#00664D"]))}
SAMPLES = DY[:2] + BOTTOM


def rate(s, f, vs, vf):
    # Independent survived/rejected yields. Propagate the shared denominator.
    with np.errstate(invalid="ignore", divide="ignore"):
        return s/(s+f), np.sqrt(f*f*vs+s*s*vf)/(s+f)**2


def save(fig, args, name, paths):
    plot_tools.save_pdf_and_png(args.outdir, name, fig=fig)
    output_tools.write_logfile(args.outdir, name, args=args, wd=str(ROOT),
        meta_info={"inputs": [str(p) for p in paths],
                   "study_code": {p.name: p.read_text() for p in Path(__file__).parent.glob("*survival.*")
                                  if p.suffix in (".py", ".sh")}})
    plt.close(fig)


def table(args, name, rows):
    with (Path(args.outdir)/(name+".csv")).open("w") as out:
        writer = csv.DictWriter(out, fieldnames=rows[0].keys())
        writer.writeheader()
        writer.writerows(rows)


def decorate(ax):
    hep.cms.label("", data=False, loc=0, ax=ax, rlabel="2016 postVFP (13 TeV)", fontsize=15)
    ax.tick_params(labelsize=14)
    ax.grid(axis="y", alpha=.24)
    ax.set_axisbelow(True)


def threshold(args):
    # Earlier, wider tag range. Histograms already scaled to a common 1/fb.
    path, = (BASE/"histmaker_results/261210_vetoEfficiency").glob("*600_vetoEfficiencyKin.hdf5")
    data = {}
    with h5py.File(path) as src:
        for k in SAMPLES:
            d = ioutils.pickle_load_h5py(src[k+"_2016PostVFP"])
            assert np.isclose(d["weight_sum"], 1000*d["dataset"]["xsec"]*d.get("gen_filter_eff",1))
            hs = [d["output"]["yieldsForWeffMC_cat_"+v+"Veto"].get()[
                  {"passTrigger":1,"passIso":1,"passMT":1}].project("partner") for v in ("pass","fail")]
            data[k] = np.array([h.values() for h in hs]+[h.variances() for h in hs])
    rows = []
    for k, keys in GROUPS.items():
        data[k] = sum(data[s] for s in keys)
    for k, h in data.items():
        for key, idx in (("below3",[1]),("above3",[2,3]),("above3_in_eta",[3]),
                         ("above3_out_eta",[2]),("unassigned",[0])):
            a = h[:,idx].sum(axis=1)
            p,e = rate(*a)
            rows.append(dict(sample=k,category=key,survival=p,stat=e,share_of_survivors=a[0]/h[0].sum(),
                             survived_per_fb=a[0],rejected_per_fb=a[1]))
    table(args,"threshold",rows)
    fig, ax = plt.subplots(figsize=(9.6,5.8))
    decorate(ax)
    for i,k in enumerate(GROUPS):
        rr = [r for r in rows if r["sample"]==k][:3]
        x = np.arange(3)+(i-.5)*.34
        y = [r["survival"]*100 for r in rr]
        bars = ax.bar(x,y,.32,color=COLOR[k],label=LABEL[k],yerr=[r["stat"]*100 for r in rr],capsize=3)
        ax.bar_label(bars,fmt="%.2f",fontsize=13,padding=5)
    ax.set_xticks(range(3),[r"$p_T<3$",r"$p_T\geq3$",r"$p_T\geq3$, $|\eta|<2.4$"])
    ax.tick_params(axis="x", which="both", length=0)
    ax.set_xlabel("Post-FSR companion muon (GeV)", fontsize=16)
    ax.set_ylim(0,119)
    ax.set_ylabel("Veto survival probability [%]",fontsize=16)
    ax.legend(loc="upper right",fontsize=14,frameon=False)
    ax.text(.98,.66,"Standard samples, no muon SF\n"+r"$24<p_T^{\rm tag}<65$ GeV, isolated, HLT" +
            "\n"+r"$m_T\geq40$ GeV",ha="right",va="top",fontsize=13,transform=ax.transAxes)
    save(fig,args,"threshold",[path])


def reference():
    pre = BASE/"261217_preVetoMuonPt/hist/pre.hdf5"
    post = BASE/"261216_lowMassVetoFits/hist/post.hdf5"
    out = {}
    for path in [pre, post]:
        with h5py.File(path) as src:
            for k in SAMPLES:
                d = ioutils.pickle_load_h5py(src[k+"_2016PostVFP"])
                h = d["output"]["nominal"].get()[dict(mt=2,relIso=0)]
                assert np.isclose(d["weight_sum"], 1000*d["dataset"]["xsec"]*d.get("gen_filter_eff",1))
                out.setdefault(k,[]).append(h.sum().value)
    return out,[pre,post]


def measurements(args):
    ref, refs = reference()
    paths = []
    data = {}
    for mode in (["ceph", "ceph2"] if args.source=="ceph" else ["production"]):
        path, = (BASE/"261217_companionSurvival"/(mode+"_pteta_cpu")).glob("mw*.hdf5")
        paths.append(path)
        with h5py.File(path) as src:
            for name in src:
                if name=="meta_info":
                    continue
                k = name.removesuffix("_2016PostVFP")
                d = ioutils.pickle_load_h5py(src[name])
                out = d["output"]
                nominal = out["nominal"].get()[dict(mt=2,relIso=0)].sum().value
                hs = {z:out["survival_"+z].get()[{"region":2}]
                      for z in ("match","match_raw","tag","acceptance")}
                h = hs["match"]
                assert np.isclose(h.sum().value,nominal)
                for z in ("acceptance","tag"):
                    assert np.allclose(hs[z].values().sum(axis=-1),h.values().sum(axis=-1))
                edges = h.axes["pt"].edges
                # Fix mixture to independent pre-veto SR expectations. Each sample's
                # survival is measured freely. No post-veto yields enter the weights.
                scale = ref[k][0]/nominal
                data[k] = dict(w=h.values()*scale,v=h.variances()*scale**2,
                               n=hs["match_raw"].values(),a=hs["acceptance"].values()*scale,
                               va=hs["acceptance"].variances()*scale**2,tag=hs["tag"].values()*scale)
                print(k, d["event_count"],nominal,ref[k],hs["match_raw"].sum().value)
    assert set(data)==set(SAMPLES)
    for k, keys in GROUPS.items():
        data[k] = {z:sum(data[s][z] for s in keys) for z in data[keys[0]]}
        ref[k] = np.sum([ref[s] for s in keys],axis=0)
    rows, summary = [], []
    for k,d in data.items():
        w,v,n,a = (d[z] for z in ("w","v","n","a"))
        s,f = w.sum(axis=-1).T
        fid, fiderr = rate(*a[:,:,3].T,*d["va"][:,:,3].T)
        vs,vf = v.sum(axis=-1).T
        p,e = rate(s,f,vs,vf)
        for i,(lo,hi) in enumerate(zip(edges,edges[1:])):
            rows.append(dict(sample=k,assigned=i>0,low=lo,high=hi,survival=p[i],stat=e[i],
                             fiducial=fid[i],fiducial_stat=fiderr[i],survived_per_fb=s[i],rejected_per_fb=f[i],raw_survived=n[i,0].sum(),
                             raw_rejected=n[i,1].sum(),**{f"surv_{z}_per_fb":w[i,0,j] for j,z in
                               enumerate(["no_link_or_unresolved","geometric_only","pt_eta","id_charge","dz","cone","mass"])}))
        for label,mask in [("all",edges[:-1]>=0),("below3",(edges[:-1]>=0)&(edges[:-1]<3)),
                           ("above3",edges[:-1]>=3)]:
            pf,ef = rate(*a[mask,:,3].sum(axis=0),*d["va"][mask,:,3].sum(axis=0))
            p0,e0 = rate(*(x[mask].sum() for x in [s,f,vs,vf]))
            y = s[mask].sum()
            r = w[mask,0].sum(axis=0)/y
            summary.append(dict(sample=k,gen_pt=label,survival=p0,stat=e0,
                fiducial=pf,fiducial_stat=ef,share_survivors=y/s[1:].sum(),no_link=r[:2].sum(),geometric_only=r[1],
                pt_eta=r[2],id_charge=r[3],dz=r[4],cone=r[5],mass=r[6],
                gen_outside_eta=a[mask,0,1].sum()/y,gen_inside_eta_outside_cone=a[mask,0,2].sum()/y,
                tag_fallback=d["tag"][mask,0,2].sum()/y,truth_unresolved_pre=(s[0]+f[0])/(s+f).sum(),
                all_events_survival=s.sum()/(s+f).sum(),reference_full_sr=ref[k][1]/ref[k][0]))
    table(args,"survival",rows)
    table(args,"composition",summary)
    return edges[1:],data,paths+refs


def curves(args, edges, data, paths, keys, name):
    fig,ax = plt.subplots(figsize=(9.9,6.3))
    decorate(ax)
    tail = name=="survival_tail"
    if tail:
        ax.axvline(15, ls="--", color="0.45", lw=1.3)
        ax.text(14.7,22,"Standard second-muon veto",rotation=90,fontsize=12,ha="right",va="center",color="0.32")
    else:
        ax.axvline(3, ls="--", color="0.45", lw=1.3)
        ax.text(2.88,67,"3 GeV reco cut",rotation=90,fontsize=12,ha="right",va="center",color="0.32")
    for j,k in enumerate(keys):
        h = data[k]
        s,f = h["w"][1:].sum(axis=-1).T
        vs,vf = h["v"][1:].sum(axis=-1).T
        if name=="survival_fiducial":
            s,f = h["a"][1:,:,3].T
            vs,vf = h["va"][1:,:,3].T
        p,e = rate(s,f,vs,vf)
        window = ((edges[:-1]>=4)&(edges[1:]<=50)) if tail else (edges[1:]<=15)
        select = window & ((s+f)**2>25*(vs+vf))
        lo,hi = edges[:-1][select],edges[1:][select]
        x = lo+(.35+.30*j)*(hi-lo) if len(keys)==2 else lo+(.23+.27*j)*(hi-lo)
        label = LABEL[k]
        if args.source=="ceph" and k=="Y":
            label += " direct pilot"
        ax.errorbar(x,100*p[select],xerr=[x-lo,hi-x],yerr=100*e[select],fmt=["o","s","^"][j],
                    ms=6,mec="0.22",mew=.7,color=COLOR[k],elinewidth=1.7,label=label)
    ax.set(xlim=(0,15),ylim=(-2,105))
    ax.set_xticks([0,1,2,3,4,5,6,8,10,12,15])
    if tail:
        ax.set_xticks([4,6,8,10,12,15,20,25,30,40,50])
        ax.set(xlim=(4,50),ylim=(0,37))
    ax.set_xlabel(r"Post-FSR companion muon $p_T$ [GeV]",fontsize=17)
    ax.set_ylabel("Veto survival probability [%]",fontsize=17)
    ax.legend(loc="upper right",frameon=False,fontsize=15)
    ax.text(.97,.69,r"$26<p_T^{\rm tag}<58$ GeV, $|\eta^{\rm tag}|<2.4$" +
            "\n"+r"HLT, relIso $<0.15$, $m_T\geq40$ GeV",fontsize=13,ha="right",va="top",transform=ax.transAxes)
    if name=="survival_fiducial":
        ax.text(.97,.49, r"$|\eta^{\rm gen}_{\rm comp}|<2.4$, $\Delta R(\mathrm{tag},\mu^{\rm gen}_{\rm comp})<1$",
                fontsize=14,ha="right",transform=ax.transAxes)
    save(fig,args,name,paths)


def composition(args,edges,data,paths):
    fig,ax=plt.subplots(figsize=(10,5.8))
    decorate(ax)
    ys = []
    for k in GROUPS:
        w = data[k]["w"][1:,0]
        soft = edges[:-1]<3
        parts = [w[soft,:2].sum(),w[~soft,:2].sum(),w[:,2:].sum()]
        ys.append(np.array(parts)*100/w.sum())
    start = np.zeros(2)
    for y,c,label in zip(np.array(ys).T, ["#5790fc","#f89c20","#964a8b"],
                         [r"No NanoAOD link, $p_T^{\rm gen}<3$ GeV",r"No NanoAOD link, $p_T^{\rm gen}\geq3$ GeV",
                          "Linked companion fails veto cuts"]):
        ax.barh([1,0],y,left=start,color=c,height=.48,label=label)
        for j,x in enumerate(y):
            ax.text(start[j]+x/2 if c!="#964a8b" else 99.6,
                    1-j+(.31 if c!="#964a8b" else -.29), f"{x:.1f}%",
                    ha="center" if c!="#964a8b" else "right",
                    va="bottom" if c!="#964a8b" else "top",fontsize=12)
        start += y
    ax.set_yticks([1,0],[r"DY $<10$ GeV",r"$\Upsilon$ direct pilot" if args.source=="ceph" else r"$\Upsilon$"])
    ax.set(xlim=(0,100),ylim=(-.59,2.33))
    ax.set_xlabel("Share of surviving W signal-region events [%]",fontsize=16)
    ax.legend(loc="upper left",frameon=False,fontsize=13)
    ax.tick_params(axis="y", which="both", length=0)
    ax.grid(False,axis="y")
    save(fig,args,"composition",paths)


def spectra(args):
    # Preserve the component mixture of the original pre-veto production.
    ref, paths = reference()
    audit = BASE/"261216_lowMassVetoFits/hist/post.json"
    paths.append(audit)
    lumi = json.loads(audit.read_text())["lumi_fb"]
    samples = {}
    modes = ["ceph", "ceph2"] if args.source=="ceph" else ["production"]
    for mode in modes:
        path, = (BASE/"261217_companionSurvival"/(mode+"_pteta_cpu")).glob("mw*.hdf5")
        paths.append(path)
        with h5py.File(path) as src:
            for key in src:
                if key=="meta_info":
                    continue
                k = key.removesuffix("_2016PostVFP")
                assert k not in samples
                out = ioutils.pickle_load_h5py(src[key])["output"]
                nominal = out["nominal"].get()[dict(mt=2,relIso=0)].sum().value
                joint = out["survival_pt_eta"].get()[{"region":2}]
                match = out["survival_match"].get()[{"region":2}].project("pt","rejected")
                assert np.isclose(match.sum().value, nominal)
                projected = joint.project("pt","rejected")  # includes eta flow
                assert not projected.values()[0].any()
                for field in ("values","variances"):
                    np.testing.assert_allclose(getattr(projected,field)()[1:],getattr(match,field)()[1:])
                samples[k] = joint*(lumi*ref[k][0]/nominal)
    assert set(samples)==set(SAMPLES)
    groups = {k:sum(samples[x] for x in members) for k,members in GROUPS.items()}
    for axis, ptcut in [("pt",False), ("eta",False), ("eta",True)]:
        spectra_1d = {}
        for k, h in groups.items():
            if ptcut:
                h = h[{"pt":slice(hist.loc(3),None)}]
            if axis=="eta":
                h = h[{"eta":hist.rebin(2)}]
            spectra_1d[k] = h.project(axis,"rejected")
            np.testing.assert_allclose(spectra_1d[k].values(flow=True).sum(axis=0),
                                       h.project("rejected").values())
        plot_spectra(args, spectra_1d, paths, lumi, axis, ptcut)


def plot_spectra(args, spectra_1d, paths, lumi, axis, ptcut):
    ispt = axis=="pt"
    name = "survival_spectra_"+axis+("_pt3" if ptcut else "")
    xlim = (0,15) if ispt else (-3.6,3.6)
    xlabel = r"Post-FSR companion muon " + (r"$p_T$ [GeV]" if ispt else r"$\eta$")
    ylabel = "Events / GeV" if ispt else r"Events / 0.2 in $\eta$"
    fig,top,(bottom,) = plot_tools.figureWithRatio(
        spectra_1d["DY"], xlabel, ylabel, (0.9,3e6) if ispt else (1,1.5e6),
        "Veto survival [%]", (-4,106), xlim=xlim, logy=True, automatic_scale=False,
        width_scale=1.22, base_size=8.4, subplotsizes=[4,3])
    fig.subplots_adjust(hspace=.09)
    hep.cms.label("", data=False, loc=0, ax=top, fontsize=15,
                  rlabel=rf"2016 postVFP   {lumi:.1f} fb$^{{-1}}$ (13 TeV)")
    for ax in (top,bottom):
        ax.set_xticks([0,1,2,3,4,5,6,8,10,12,15] if ispt else np.arange(-6,7)*.6)
        ax.tick_params(labelsize=14)
        ax.grid(axis="y", alpha=.22)
        ax.set_axisbelow(True)
        ax.yaxis.set_label_coords(-.095,.5)
        ax.yaxis.label.set(size=16, ha="center")
        for x in ([3] if ispt else [-2.4,2.4]):
            ax.axvline(x,ymax=.78 if ax is top and not ispt else 1,ls="--",color=".4",lw=1.3,zorder=1)
    top.tick_params(labelbottom=False)
    bottom.set_yticks([0,20,40,60,80,100])
    bottom.xaxis.label.set_size(17)
    rows = []
    for j,(k,h) in enumerate(spectra_1d.items()):
        edges = h.axes[axis].edges
        mask = (edges[:-1]>=xlim[0]-1e-7)&(edges[1:]<=xlim[1]+1e-7)
        e = edges[np.r_[mask,False] | np.r_[False,mask]]
        passed,failed = h.values()[mask].T
        vp,vf = h.variances()[mask].T
        p,err = rate(passed,failed,vp,vf)
        label = LABEL[k]+(" direct pilot" if k=="Y" and args.source=="ceph" else "")
        widths = np.diff(e)
        for values,variance,ls,decision in [(passed,vp,"-","Pass"),(failed,vf,"--","Fail")]:
            divisor = widths if ispt else np.ones_like(widths)
            y = values/divisor
            visible = y>0
            top.stairs(np.where(visible,y,np.nan),e,baseline=None,ls=ls,lw=2.3,
                       color=COLOR[k],label=f"{label}   {decision}")
            top.errorbar((e[:-1]+widths*.5)[visible],y[visible],yerr=(np.sqrt(variance)/divisor)[visible],
                         fmt="none",ecolor=COLOR[k],elinewidth=1.3)
        valid = (passed+failed>0)&((passed+failed)**2 > 25*(vp+vf))
        x = e[:-1]+widths*(.35+.3*j)
        bottom.errorbar(x[valid],100*p[valid],xerr=[(x-e[:-1])[valid],(e[1:]-x)[valid]],
                        yerr=100*err[valid],fmt=["o","s"][j],ms=5.6,mec=".22",mew=.7,
                        color=COLOR[k],elinewidth=1.6)
        for i in range(len(p)):
            rows.append(dict(sample=k,low=round(e[i],4),high=round(e[i+1],4),
                             passed=passed[i],failed=failed[i],pass_stat=np.sqrt(vp[i]),
                             fail_stat=np.sqrt(vf[i]),survival=p[i],stat=err[i],shown=valid[i]))
    top.legend(loc="upper center" if not ispt else "upper right",frameon=False,fontsize=12,
               ncols=2,columnspacing=1.2,handlelength=2.8)
    if ispt:
        bottom.text(.97,.84,r"$26<p_T^{\rm tag}<58$ GeV, $|\eta^{\rm tag}|<2.4$" +
                    "\n"+r"HLT, relIso $<0.15$, $m_T\geq40$ GeV",
                    transform=bottom.transAxes,fontsize=13,ha="right",va="top")
    else:
        bottom.text(.5,.79,r"$26<p_T^{\rm tag}<58$ GeV, HLT, relIso $<0.15$, $m_T\geq40$ GeV",
                    transform=bottom.transAxes,fontsize=12,ha="center",va="center")
    if ptcut:
        bottom.text(.5,.62,r"Companion $p_T^{\rm gen}\geq 3$ GeV",ha="center",
                 transform=bottom.transAxes,fontsize=13)
    table(args,name,rows)
    save(fig,args,name,paths)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--outdir",required=True)
    parser.add_argument("--source",choices=["production","ceph","threshold"],default="production")
    parser.add_argument("--spectra", action="store_true", help="Draw pass/fail spectra and the survival probability")
    args = parser.parse_args()
    Path(args.outdir).mkdir(parents=True,exist_ok=True)
    if args.spectra:
        if args.source=="threshold":
            parser.error("The threshold study does not contain companion eta")
        spectra(args)
        raise SystemExit
    threshold(args)
    if args.source!="threshold":
        values = measurements(args)
        curves(args,*values,list(GROUPS),"survival")
        curves(args,*values,DY[:2],"survival_DY")
        curves(args,*values,list(GROUPS),"survival_fiducial")
        curves(args,*values,list(GROUPS),"survival_tail")
        composition(args,*values)
