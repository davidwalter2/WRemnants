"""Check event accounting, scan cuts on all pairs, and histogram the highest-pT eligible companion."""
import argparse
from collections import defaultdict
import csv
from pathlib import Path

import awkward as ak
import h5py
import hdf5plugin  # noqa: F401
import numpy as np
import uproot
from wums import ioutils

LUMI = 16.809083707
ORIGINS = "unmatched b c gamma onium light secondary tau prompt Z".split()
BINS = {
    "mass":(np.linspace(0,120,61), np.linspace(0,12,31)),
    "dr":(np.linspace(0,5,51), np.linspace(0,1,26)),
    "dz":(np.r_[np.arange(0,.31,.02),.35,.4,.5,.6,.8,1,1.5,2,3,4,5,6,8,10,12],np.linspace(0,.2,26)),
    "pt":(np.arange(0,82,2),np.arange(3,21,.5)),
    "eta":(np.linspace(-2.4,2.4,25),)*2,
    "iso":(np.r_[np.arange(0,1,.05),np.arange(1,3,.2),3,4,5,6,8,10,12,15],)*2,
    "dxy":(np.r_[np.linspace(0,.05,26),.06,.08,.1,.15,.2,.3,.5],)*2,
    "dzsig":(np.r_[np.arange(0,10,.5),10,12,15,20,25,30,40,50,60,80,100],)*2,
}


def write(path, rows):
    with path.open('w') as f:
        writer=csv.DictWriter(f,fieldnames=rows[0])
        writer.writeheader()
        writer.writerows(rows)


def stat(w):
    return np.array([len(w), w.sum(), (w*w).sum()])


def analyze(path,key,result,counts,spectra):
    out=result["output"]
    h=out["decisions"].get()
    scale=1000*LUMI*result["dataset"]["xsec"]*result.get("gen_filter_eff",1)/result["weight_sum"]
    dec=np.stack([out["decisions_raw"].get().values(), h.values()*scale,h.variances()*scale**2],axis=-1)
    nominal=out["nominal"].get()[dict(mt=2,relIso=0)].sum()
    np.testing.assert_allclose([nominal.value,nominal.variance],[h.sum().value,h.sum().variance],rtol=2e-6)
    with uproot.open(path/(key+".root")) as f:
        tree=f["Events"]
        arr=tree.arrays(library="ak",how=dict)
    decisions=ak.to_numpy(arr["decisions"])
    np.testing.assert_array_equal(decisions,ak.to_numpy(arr["checkMask"]))
    weight=ak.to_numpy(arr["nominal_weight"]).astype(float)*scale
    pu=ak.to_numpy(arr["pileupBin"])
    sizes=ak.to_numpy(ak.num(arr['c_pt']))
    assert sizes.min()>0
    event=np.repeat(np.arange(len(weight)),sizes)
    a={k[2:]:ak.to_numpy(ak.flatten(v)) for k,v in arr.items() if k.startswith("c_")}
    del arr
    a["dz"]=np.abs(a["dz"])
    a["dxy"]=np.abs(a["dxy"])
    for x in BINS:
        assert np.isfinite(a[x]).all(), (key,x)
    std=a["veto"]>0
    low=a["low"]>0
    os=a['os']>0
    std_event=(decisions&1)>0
    low_event=(decisions&2)>0
    after=~std_event[event]
    for m in (1,2,3):
        np.testing.assert_allclose(stat(weight[decisions==m]),dec[m].sum(axis=(0,1)),rtol=1e-6,atol=1e-5)
    name=key.split("_")[0]
    is_w=name.startswith("W")
    high=name=="Zmumu10to50"
    sample="W" if is_w else ("Y" if name.startswith("Upsilon") else "DY")
    print(name,result['event_count'],len(sizes),len(event),dec[:,:,:,0].sum(axis=(1,2)),flush=True)
    groups=[name,"DYhigh" if high else sample]
    if is_w:
        groups.append("Wtau" if "tau" in name else "Wdirect")
    def count(label, values):
        for g in groups:
            counts[g,label]+=values
    count("all",dec.sum(axis=(0,1,2)))
    count("multiTag",dec[:,:,1].sum(axis=(0,1)))
    for m in range(4):
        count(f"mask{m}",dec[m].sum(axis=(0,1)))
    count("any",stat(weight))
    count("multi",stat(weight[sizes>1]))
    count("standard",stat(weight[std_event]))
    count("afterStandard",dec[[0,2]].sum(axis=(0,1,2)))
    count("rejected",stat(weight[decisions==2]))
    count("survive",dec[0].sum(axis=(0,1)))
    count("lowAlone",stat(weight[low_event]))
    def anypair(sel):
        return np.bincount(event[sel],minlength=len(weight))>0

    def lead(sel):
        # Argmax by raw companion pT per event, deterministic ties.
        idx=np.flatnonzero(sel)
        if not len(idx):
            return idx
        if sizes.max()==1:
            return idx
        order=np.lexsort((-a["pt"][idx],event[idx]))
        ordered=idx[order]
        return ordered[np.r_[True,np.diff(event[ordered])>0]]

    # Separate a proxy for radiative prompt pairs from other prompt muons.
    # No explicit gamma ancestor is required here. Retain the unsplit origin counts.
    a["spectrumOrigin"]=np.where((a["origin"]==8)&(a["sibling"]>0),10,a["origin"])
    # An exclusive label independent of the veto (for conditional event rates)
    # and a separate attribution to the actual firing companion in each stage.
    pre=lead(np.ones(len(event),dtype=bool))
    np.testing.assert_array_equal(event[pre],np.arange(len(weight)))
    if is_w:
        for i,origin in enumerate(ORIGINS):
            use=a["origin"][pre]==i
            count("lead_"+origin,stat(weight[use]))
            count("leadStandard_"+origin,stat(weight[use&std_event]))
            count("leadLow_"+origin,stat(weight[use&(decisions==2)]))
            count("leadPass_"+origin,stat(weight[use&(decisions==0)]))
            # Nonexclusive exposure. Each source counts at most once per event.
            has=a["origin"]==i
            count("has_"+origin,stat(weight[anypair(has)]))
            count("firesStandard_"+origin,stat(weight[anypair(has&std)]))
            count("post_"+origin,stat(weight[anypair(has&after)]))
            count("firesLow_"+origin,stat(weight[anypair(has&low&after)]))
        for z,has in [("promptPair",(a["origin"]==8)&(a["sibling"]>0)),
                      ("otherPrompt",(a["origin"]==8)&(a["sibling"]==0))]:
            count("has_"+z,stat(weight[anypair(has)]))
            count("firesStandard_"+z,stat(weight[anypair(has&std)]))
            count("post_"+z,stat(weight[anypair(has&after)]))
            count("firesLow_"+z,stat(weight[anypair(has&low&after)]))
    loose=after&os
    count("loose",stat(weight[anypair(loose)]))
    count("looseSS",stat(weight[anypair(after&~os)]))
    count("standardOS",stat(weight[anypair(std&os)]))
    geom=(a["mass"]<12)&(a["dr"]<1)
    # Evaluate alternatives using full events, never only the plotted representative.
    # The W tag can enter the companion isolation cone. Apply the
    # isolation requirement only for pairs separated by at least 0.4.
    separated_iso=(a["dr"]<.4)|(a["iso"]<1)
    loss_ix = lead(low & after)
    def attribute(stage, ix):
        for i,z in enumerate(ORIGINS + ["promptPair"]):
            sel=a["spectrumOrigin"][ix]==i
            count(stage+"_"+("otherPrompt" if z=="prompt" else z),stat(weight[event[ix[sel]]]))
    # Approximate dxy selections use the beamspot as in the veto-muon mask.
    for cut,sel in {
        "baseline":low, "no_dz":os&geom, "dz0.1":low&(a["dz"]<.1),
        "dz0.05":low&(a["dz"]<.05),"dz0.02":low&(a["dz"]<.02),
        "dzsig3":low&(a["dzsig"]<3),"dzsig5":low&(a["dzsig"]<5),
        "dxy0.02":low&(a["dxy"]<.02),"dxy0.05":low&(a["dxy"]<.05),
        "iso0.5":low&(a["iso"]<.5),"iso1":low&(a["iso"]<1),"iso2":low&(a["iso"]<2),
        "dr0.8":low&(a["dr"]<.8),"m11":low&(a["mass"]<11),
        "pt3.5":low&(a["pt"]>3.5),"dz0.1_dxy0.05":low&(a["dz"]<.1)&(a["dxy"]<.05),
        "iso1outside":low&separated_iso,
        "iso2outside":low&((a["dr"]<.4)|(a["iso"]<2)),
        "dxy0.01":low&(a["dxy"]<.01),
        "dxy0.03":low&(a["dxy"]<.03),
        "m10.8":low&(a["mass"]<10.8),
        "m11_dxy0.02":low&(a["mass"]<11)&(a["dxy"]<.02),
        "m11_dxy0.02_dz0.1":low&(a["mass"]<11)&(a["dxy"]<.02)&(a["dz"]<.1),
        "m11_dxy0.02_iso2outside":low&(a["mass"]<11)&(a["dxy"]<.02)&((a["dr"]<.4)|(a["iso"]<2)),
        "dxy0.02_iso2outside":low&(a["dxy"]<.02)&((a["dr"]<.4)|(a["iso"]<2)),
        "dxy0.03_iso2outside":low&(a["dxy"]<.03)&((a["dr"]<.4)|(a["iso"]<2)),
        "dxy0.05_iso3outside":low&(a["dxy"]<.05)&((a["dr"]<.4)|(a["iso"]<3)),
        "iso3outside":low&((a["dr"]<.4)|(a["iso"]<3)),
        "iso4outside":low&((a["dr"]<.4)|(a["iso"]<4)),
        "SS":~os&geom&(a["dz"]<.2)}.items():
        mask=anypair(sel&after)
        count("cut_"+cut,stat(weight[mask]))
        count("recover_"+cut,stat(weight[(decisions==2)&~mask]))
        count("extra_"+cut,stat(weight[(decisions==0)&mask]))
        if is_w and cut in ("iso2outside","iso3outside","dxy0.05_iso3outside"):
            attribute("restored_"+cut,loss_ix[~mask[event[loss_ix]]])
        if is_w and cut=="SS":
            attribute("sameSign",lead(sel&after))
        if cut=="baseline":
            np.testing.assert_array_equal(mask,decisions==2)
    if is_w:
        for j in range(12):
            count(f"pu{j}_all",dec[:,j].sum(axis=(0,1)))
            count(f"pu{j}_post",dec[[0,2],j].sum(axis=(0,1)))
        for side,lo,hi in (("near",.3,1.3),("far",1.3,2.3),("middle",.5,1.5)):
            use=loose&geom&(a["origin"]==0)&(a["dz"]>=lo)&(a["dz"]<hi)
            count("side_"+side,stat(weight[anypair(use)&~low_event]))
    for stage,sel in [("standard",std),("loose",loose),("rejected",low&after),("allOS",os),("noDz",loose&geom),
                      ("outside",low&after&(a["dr"]>=.4)),("inside",low&after&(a["dr"]<.4))]:
        ix=lead(sel)
        w=weight[event[ix]]
        if is_w and stage in ("standard","rejected"):
            for z,mask in [("promptPair",(a["origin"]==8)&(a["sibling"]>0)),
                           ("promptWPair",(a["origin"]==8)&(a["sibling"]==2)&(a["mother"]==24)),
                           ("b",(a["origin"]==1)),("c",(a["origin"]==2)),
                           ("unmatched",(a["origin"]==0))]:
                count(stage+"_"+z+"_OS",stat(w[mask[ix]&os[ix]]))
                count(stage+"_"+z+"_SS",stat(w[mask[ix]&~os[ix]]))
                count(stage+"_"+z+"_dxy02",stat(w[mask[ix]&(a["dxy"][ix]>=.02)]))
        if is_w:
            origin=a["origin"][ix]
            for i,z in enumerate(ORIGINS):
                use=origin==i
                count(stage+"_"+z,stat(w[use]))
                if i in (3,8,9):
                    count(stage+"_extraPair_"+z,stat(w[use&(a["sibling"][ix]>0)]))
                for m in np.unique(a["mother"][ix][use]):
                    count(f"mother_{stage}_{z}_{m}",stat(w[use&(a["mother"][ix]==m)]))
            for j in range(12):
                use=pu[event[ix]]==j
                count(f"pu{j}_{stage}_unmatched",stat(w[use&(origin==0)]))
                count(f"pu{j}_{stage}_matched",stat(w[use&(origin!=0)]))
            if stage=="standard":
                dz=a["dz"][ix]
                for label,mask in [("tail",dz>=.3),("near",(dz>=.3)&(dz<1.3)),
                                   ("middle",(dz>=.5)&(dz<1.5)),("far",(dz>=1.3)&(dz<2.3))]:
                    count("standardPU_"+label,stat(w[mask&(origin==0)]))
            if stage in ("standard","rejected"):
                for label,mask in [("m11",a["mass"]>=11),("iso2",a["iso"]>=2),
                                   ("combined",(a["dxy"]>=.02)|((a["dr"]>=.4)&(a["iso"]>=2))),
                                   ("loosecombined",(a["dxy"]>=.05)|((a["dr"]>=.4)&(a["iso"]>=3)))]:
                    for i,z in enumerate(ORIGINS):
                        count(stage+"_"+label+"_"+z,stat(w[mask[ix]&(origin==i)]))
        if high or stage=="allOS":
            continue
        if is_w:
            origin=a["spectrumOrigin"][ix]
        for var,axes in BINS.items():
            if stage=="noDz" and var!="dz":
                continue
            if stage in ("outside","inside") and var!="iso":
                continue
            bins=axes[int(stage=="rejected")]
            vals=np.clip(a[var][ix],bins[0],bins[-1])
            categories=enumerate(ORIGINS+["pair"]) if is_w else [(0,"all")]
            for i,z in categories:
                use=(origin==i) if is_w else np.ones(len(ix),bool)
                binid=np.clip(np.searchsorted(bins,vals[use],side="right")-1,0,len(bins)-2)
                for j,weights in enumerate([w[use],w[use]**2]):
                    spectra[stage,sample,z,var,j]+=np.bincount(binid,weights=weights,minlength=len(bins)-1)


def main():
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument("base",type=Path)
    parser.add_argument("modes",nargs="*",default=["W","tau","DY","Y","high"])
    args=parser.parse_args()
    counts=defaultdict(lambda:np.zeros(3))
    spectra=defaultdict(float)
    for m in args.modes:
        d=args.base/m
        path,=d.glob("mw*.hdf5")
        with h5py.File(path) as src:
            for key in src:
                if key.endswith("_2016PostVFP"):
                    analyze(d,key,ioutils.pickle_load_h5py(src[key]),counts,spectra)
    rows=[]
    for (g,label),(n,y,v) in sorted(counts.items()):
        rows.append(dict(sample=g,category=label,raw=int(n),weighted=y,variance=v))
    if args.modes==["high"]:
        write(args.base/"high.csv",rows)
        return
    write(args.base/"counts.csv",rows)
    rows=[]
    for (stage,sample,z,var,j),y in sorted(spectra.items()):
        if j:
            continue
        v=spectra[stage,sample,z,var,1]
        edges=BINS[var][int(stage=="rejected")]
        for lo,hi,val,err in zip(edges,edges[1:],y,v):
            rows.append(dict(stage=stage,sample=sample,origin=z,variable=var,low=round(lo,6),high=round(hi,6),
                             **{"yield":val,"variance":err}))
    write(args.base/"spectra.csv",rows)


if __name__=="__main__":
    main()
