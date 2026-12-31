"""Validate the pixel event products against compiled WRemnants helpers and a fixed Z mass score."""
import argparse
import json
import pickle
import lz4.frame
from pathlib import Path

import numpy as np
from scipy.special import expit

from muon_flow_cache_closure import ETA, MASS, dimuon_mass
from muon_flow_pixel_followup import METHODS, NSPLIT, bin_numbers, jack, paths_for, prepare
from muon_flow_pixel_pilot import response
from muon_flow_score_ensemble import NOV_HIST, MASS_TENSOR, NOV_TABLE, november_reference, write_json


def product_means(eta, shift, event_weight):
    a,b=eta.T
    x,y=shift.T
    same=a==b
    cross=x*y
    local=(np.bincount(a,event_weight*x,minlength=48)
           +np.bincount(b,event_weight*y,minlength=48)
           +np.bincount(a[same],(event_weight*cross)[same],minlength=48))
    return np.r_[local,event_weight@(x+y+cross)]


def check_native(d, pairs, cache):
    import ROOT
    from wremnants.production import muon_calibration as cal
    ROOT.gInterpreter.Declare(r"""
    template<class Map, class Flag> ROOT::RVec<double> checkPixelProducts(const Map& map,const Flag& flag,
       const ROOT::RVec<int>& trig,const ROOT::RVec<float>& eta,const ROOT::RVec<int>& charge,
       const ROOT::RVec<float>& pt,const ROOT::RVec<float>& genpt,const ROOT::RVec<float>& q,
       const ROOT::RVec<int>& hits) {
       ROOT::RVec<double> out;
       for (size_t i=0;i<eta.size();i+=2) {
         ROOT::RVec<wrem::TriggerCat> cats{static_cast<wrem::TriggerCat>(trig[i]),
                                           static_cast<wrem::TriggerCat>(trig[i+1])};
         auto m=map(cats,{eta[i],eta[i+1]},{charge[i],charge[i+1]},
                    {genpt[i],genpt[i+1]},{q[i],q[i+1]},1.);
         auto f=flag(cats,{eta[i],eta[i+1]},{pt[i],pt[i+1]},
                     {charge[i],charge[i+1]},{hits[i],hits[i+1]},1.);
         for (int j=0;j<49;++j) {out.push_back(m(j));out.push_back(f(j));}
       }
       return out;
    }""")
    _,helper,_=cal.make_pixel_multiplicity_helpers(weights="both")
    ix=pairs.reshape(-1)
    _,_,q= response(d)
    arrays=[np.ascontiguousarray(v[ix],dtype=typ) for v,typ in (
        (d["trig_cat"],"i4"),(d["eta"],"f4"),(d["charge"],"i4"),(d["pt"],"f4"),
        (d["gen_pt"],"f4"),(q,"f4"),(d["n_pixel_hits"],"i4"))]
    native=ROOT.checkPixelProducts(helper,helper.flag_helper,*(ROOT.VecOps.AsRVec(v) for v in arrays))
    nat=np.asarray(native).reshape(len(pairs),49,2)
    report={}
    for j,name in enumerate(("pixel_map","zero")):
        shifts=(cache["w1"][pairs]-1+(cache["w0"][pairs]-cache["w1"][pairs])*cache[name][pairs])
        anybin=cache["eta"][pairs,None]==np.arange(48)
        varied=np.prod(1+shifts[...,None]*anybin,axis=1)
        varied=np.column_stack([varied,np.prod(1+shifts,axis=1)])
        delta=abs(varied-nat[:,:,j])
        np.testing.assert_allclose(varied,nat[:,:,j],rtol=3e-6,atol=2e-6)
        report[name]=dict(pairs=len(pairs),max_abs=float(delta.max()),max_relative=float(np.max(delta/nat[:,:,j])))
    return report


def run(folder, replicate_model=None, map_path=None):
    k=np.load(folder/"calibration.npz")
    beta,alts=k["beta"],k["delete_group"]
    score,_,_,_=november_reference(NOV_HIST,MASS_TENSOR,NOV_TABLE)
    nsets=2 if replicate_model else 1
    moments=np.zeros((nsets,NSPLIT,len(METHODS),49))
    alt_mom=np.zeros((nsets,NSPLIT,49))
    den=np.zeros((nsets,NSPLIT)); native=None
    n_pairs=np.zeros(nsets,dtype=np.int64)
    forward=np.zeros((nsets,NSPLIT,2,6,3))
    seen=set()
    if replicate_model:
        old=json.loads((replicate_model/"pixel_calibrated.json").read_text())
        with lz4.frame.open(map_path,"rb") as f: mapping=pickle.load(f)
    for i in range(32*nsets):
        path,=paths_for(folder/"inputs",[36+i],wait_seconds=600 if replicate_model else 0)
        if i>=32:
            prepare(path,replicate_model,folder/"probabilities",mapping,old)
        with np.load(path) as sample,np.load(folder/"probabilities"/path.name) as f:
            d={key:f[key] for key in f.files}
            which=i//32
            uid=str(sample["source_uuid"])
            if uid in seen or uid!=str(d["source_uuid"]):raise ValueError("Unexpected source UUID")
            seen.add(uid)
            pairs=d["pairs"]
            n_pairs[which]+=len(pairs)
            if native is None:
                many_forward=(d["eta"][pairs]==46).any(axis=1)
                test=pairs[np.unique(np.r_[np.arange(min(256,len(pairs))),np.flatnonzero(many_forward)[:256]])]
                native=check_native(sample,test,d)
            sign=d["sign"][pairs[:,0]].astype(float)
            eta=sample["eta"][pairs].astype(float);pt=sample["pt"][pairs].astype(float)
            mass=dimuon_mass(pt,eta,sample["phi"][pairs].astype(float))
            far=np.take_along_axis(eta,np.argmax(abs(eta),axis=1)[:,None],axis=1).ravel()
            s=score[bin_numbers(far,ETA),bin_numbers(mass,MASS)]
            if not(np.all((mass>=60)&(mass<120)) and np.all(abs(far)<2.4)):
                raise ValueError("unexpected selected mass-score coordinates")
            exposure=100*sign*s;g=i%NSPLIT
            den[which,g]+=sign@s**2
            cell=d["cell"][pairs];odds=d["odds"][pairs].astype(float)
            endpoint=d["w1"][pairs].astype(float)-1
            spread=d["w0"][pairs].astype(float)-d["w1"][pairs]
            ibin=d["eta"][pairs]
            probs=[d["zero"][pairs],d["pixel_map"][pairs],d["raw"][pairs],expit(odds),expit(odds+beta[cell])]
            for j,p in enumerate(probs):
                moments[which,g,j]+=product_means(ibin,endpoint+spread*p,exposure)
            for j,c in enumerate(alts):
                alt_mom[which,j]+=product_means(ibin,endpoint+spread*expit(odds+c[cell]),exposure)
            # Inspect the forward posterior on signed sides of the curvature response and Z peak.
            q = ((sample["charge"][pairs] * sample["gen_pt"][pairs] * np.cosh(sample["gen_eta"][pairs]))
                 /(sample["gen_charge"][pairs] * pt * np.cosh(eta)))
            forward_legs=ibin==46
            for dindex,groups in enumerate((bin_numbers(q,[0,.96,.98,1.,1.02,1.04,np.inf]),
                                            np.broadcast_to(bin_numbers(mass,[60,86,89,91,93,96,120])[:,None],q.shape))):
                v=groups[forward_legs]
                for col,value in enumerate((np.ones(q.shape),probs[0],probs[-1])):
                    forward[which,g,dindex,:,col]+=np.bincount(v,value[forward_legs],minlength=6)
    def summary(which):
        mm=moments[which].sum(0)
        aa=alt_mom[which].sum(0)
        dd=den[which].sum(0); denom=dd.sum()
        result={"selected_pairs":int(n_pairs[which].sum()), "native_event_products":native,"mass_score":{}}
        for j,method in enumerate(METHODS):
            num=mm[:,j]-mm[:,0]
            diff=num.sum(0)/denom
            reps=(num.sum(0)-num)/(denom-dd[:,None])
            se=jack(reps); cal=jack(aa/denom) if method=="calibrated" else np.zeros(49)
            result["mass_score"][method]=dict(projection_MeV=(mm[:,j].sum(0)/denom).tolist(),
                                              minus_flag_MeV=diff.tolist(),test_se_MeV=se.tolist(),
                                              cal_se_MeV=cal.tolist(),combined_se_MeV=np.hypot(cal,se).tolist())
        result["forward_counts_observed_predicted"]={"qopr_edges":[0,.96,.98,1.,1.02,1.04,"inf"],
              "mll_edges":[60,86,89,91,93,96,120],"counts":forward[which].sum((0,1)).tolist()}
        return result
    primary=summary([0])
    if replicate_model:
        write_json(folder/"mass_replication.json",{"first36_67":primary,"replication68_99":summary([1]),
                                                    "combined36_99":summary([0,1])})
    else:
        write_json(folder/"event_check.json",primary)
    print("Compiled helper check",native,flush=True)

if __name__=="__main__":
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument("folder",type=Path)
    parser.add_argument("--replicate-model",type=Path,help="Reuse the fixed pixel model on independent files 68–99 as well")
    parser.add_argument("--map",type=Path,default=Path("wremnants-data/data/calibration/pixelcorr.pkl.lz4"))
    args=parser.parse_args();run(args.folder,args.replicate_model,args.map)
