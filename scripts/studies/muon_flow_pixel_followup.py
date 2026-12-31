"""Fit pixel calibrations on Z files 4–35 and validate all 49 nuisances on files 36–67.

The base response flow (files 1–3) and its smooth pilot calibration (file 4)
are fixed inputs. Fit offsets to the pilot log odds separately by reconstructed
eta, reconstructed charge, nominal good ID/acceptance, HLT object match and
generated pT. Nested groups shrink sparse cells toward their parent group.
Each varied dilepton template uses the product of both selected nominal-leg
factors in the parity/charge assignment of the default Z pixel helper.
"""
import argparse
import hashlib
import json
from pathlib import Path
import pickle
import os
import time
from tempfile import TemporaryDirectory

import hist
import lz4.frame
import numpy as np
from scipy.special import expit, logit
from scipy.stats import rankdata

from muon_flow_pixel_calibration import design
from muon_flow_pixel_pilot import map_probs, posterior


PT_EDGES = np.array([0., 26., 40., 60., 100., np.inf])
LOG_EDGES = np.linspace(-20,20,401)
NSPLIT = 8
METHODS = ("flag", "map", "raw", "pilot", "calibrated")
SELECTIONS = ("all_legs", "selected_pairs")


def paths_for(folder, ids, wait_seconds=0):
    paths=[]
    for i in ids:
        deadline=time.monotonic()+wait_seconds
        while not list(folder.glob(f"NanoV9MCPostVFP_{i}_*.npz")) and time.monotonic()<deadline:
            time.sleep(4)
        path, = folder.glob(f"NanoV9MCPostVFP_{i}_*.npz")
        paths.append(path)
    return paths


def bin_numbers(values, edges):
    return np.searchsorted(edges,values,side="right").clip(1,len(edges)-1)-1


def get_transfer(data, correction):
    """Lookup both flag endpoints with the production helper's eta, charge and trigger axes."""
    endpoints={}
    for trig,cat in enumerate(("NonTrig","Trig")):
        rates=[]
        for sample in ("data","mc"):
            h=correction[f"hNValidPixelHits{cat}_{sample}"][{"pt":hist.sum}]
            h0=h[{"nvalidpixel":0j}]
            h1=h[{"nvalidpixel":hist.tag.Slicer()[1j::hist.sum]}]
            indices=tuple(bin_numbers(data[a.name],a.edges) for a in h0.axes)
            n0,n1=h0.values()[indices],h1.values()[indices]
            rates.append(np.divide(n0,n0+n1,out=np.zeros_like(n0),where=n0+n1!=0))
        rd,rm=rates
        endpoints[trig]=(
            np.divide(1-rd,1-rm,out=np.ones_like(rd),where=rm!=1),
            np.divide(rd,rm,out=np.ones_like(rd),where=rm!=0)
        )
    cat=data["trig_cat"].astype(bool)
    return tuple(np.where(cat,endpoints[1][i],endpoints[0][i]) for i in range(2)),h0.axes["eta"].edges


def prepare(source, model, directory, correction, pilot):
    """Compact inference outputs per UUID: subsequent calibration never evaluates the flow again."""
    checkpoint=model/"hit_response.pt"
    old=np.asarray(pilot["beta"])
    table=np.load(model/"prior.npz")["table"]
    with np.load(source) as data:
        _,raw,q=posterior(data,table,checkpoint,"cuda")
        off,basis=design(raw,data["gen_eta"],q)
        odds=off+basis@old
        maps=map_probs(data,q,correction["hZeroPixelProb"])
        (w1,w0),eta_edges=get_transfer(data,correction)
        eta=bin_numbers(data["eta"],eta_edges)
        # Match status is physical and independent of the artificially assigned tag charge.
        hlt=data["hlt"].astype(bool)&data["hlt_matched"].astype(bool)
        qual=data["good"].astype(bool)
        eta_charge=2*eta+(data["charge"]>0)
        mid=4*eta_charge+2*qual+hlt
        cell=len(PT_EDGES[:-1])*mid+bin_numbers(data["gen_pt"],PT_EDGES)
        idx=np.flatnonzero(data["in_pair"].astype(bool))
        pairs=idx.reshape(-1,2)
        np.testing.assert_array_equal(data["entry"][pairs[:,0]],data["entry"][pairs[:,1]])
        assert np.all(data["trig_cat"][pairs].sum(axis=1)==1)
        predmap=np.where(data["trig_cat"],maps["map_category_1"],maps["map_category_0"])
        with TemporaryDirectory(dir=directory) as stage:
            pending = Path(stage) / "probabilities.npz"
            np.savez(pending,raw=raw.astype("f4"),odds=odds.astype("f4"),pixel_map=predmap.astype("f4"),
                     zero=data["n_pixel_hits"]==0,sign=np.sign(data["gen_weight"]).astype("i1"),
                     w1=w1.astype("f4"),w0=w0.astype("f4"),eta=eta.astype("i2"),
                     cell=cell.astype("i2"),pairs=pairs.astype("i4"),trig_cat=data["trig_cat"],
                     good=qual,hlt=hlt,gen_pt=data["gen_pt"],source_uuid=data["source_uuid"],
                     source_entries=data["source_entries"],reco_pairs=data["reco_pairs"],
                     eta_edges=eta_edges)
            os.replace(pending,directory/source.name)
    return directory/source.name


def training_hist(data, ncell):
    cell=data["cell"].astype(int)
    odds=data["odds"].astype(float)
    bins=bin_numbers(odds,LOG_EDGES)
    nlog=len(LOG_EDGES)-1
    packed=cell*nlog+bins
    counts=np.bincount(packed,minlength=ncell*nlog).reshape(ncell,nlog)
    sum_odds=np.bincount(packed,odds,minlength=ncell*nlog).reshape(ncell,nlog)
    zeros=np.bincount(cell,data["zero"],minlength=ncell)
    return counts,sum_odds,zeros


def fit(table):
    counts,odds,zeros=table
    def offsets(group,parent,strength):
        n=counts.reshape(-1,group,counts.shape[-1]).sum(1)
        o=odds.reshape(-1,group,counts.shape[-1]).sum(1)
        avg=np.divide(o,n,out=np.zeros_like(o),where=n!=0)
        y=zeros.reshape(-1,group).sum(1)
        beta=np.broadcast_to(parent,len(y)).copy()
        for _ in range(32):
            p=expit(avg+beta[:,None])
            grad=(n*p).sum(1)-y+strength*(beta-parent)
            curvature=(n*p*(1-p)).sum(1)+strength
            step=np.clip(grad/curvature,-1.5,1.5)
            beta-=step
            if abs(step).max()<1e-9:break
        else: raise ValueError("pixel intercepts did not converge")
        return beta
    npt=len(PT_EDGES)-1
    eta_charge=offsets(4*npt,0.,1.)
    with_quality=offsets(npt,np.repeat(eta_charge,4),2.)
    return offsets(1,np.repeat(with_quality,npt),3.)


def moments(data,weights):
    """Aggregate delta to nominal and squared delta in the 49 actual variations."""
    delta=data["w1"].astype(float)-1+(data["w0"].astype(float)-data["w1"])*weights
    eta=data["eta"]; sign=data["sign"]
    local=lambda v: np.bincount(eta,v,minlength=48)
    one=np.r_[local(sign*delta),sign@delta]
    one2=np.r_[local(delta**2),delta@delta]
    a,b=data["pairs"].T
    sa=sign[a].astype(float)
    dx,dy=delta[a],delta[b]
    same=eta[a]==eta[b]
    cross=dx*dy
    both=dx+dy+cross
    def parts(da,db,ab):
        return (np.bincount(eta[a],da,minlength=48)+np.bincount(eta[b],db,minlength=48)
                +np.bincount(eta[a[same]],ab[same],minlength=48))
    product=np.r_[parts(sa*dx,sa*dy,sa*cross),sa@both]
    prod2=np.r_[parts(dx**2,dy**2,both**2-dx**2-dy**2),both@both]
    return np.stack([one,product]),np.stack([one2,prod2])


def jack(x):
    return x.std(axis=0)*np.sqrt(len(x)-1)


def run(inputs,output,model,correction_path,wait_seconds):
    output.mkdir(parents=True,exist_ok=True)
    temp=output/"probabilities";temp.mkdir(exist_ok=True)
    with lz4.frame.open(correction_path,"rb") as f:correction=pickle.load(f)
    pilot=json.loads((model/"pixel_calibrated.json").read_text())
    sources=[];files=[]
    # Save inference once per source. Existing outputs are rewritten when rerun.
    for i in range(4,68):
        source, = paths_for(inputs,[i],wait_seconds)
        sources.append(source)
        files.append(prepare(source,model,temp,correction,pilot))
        if i%8==3: print(f"Prepared through source {i}",flush=True)
    uuids=[]
    ncell=48*2*4*(len(PT_EDGES)-1)
    shape=(NSPLIT,ncell,len(LOG_EDGES)-1)
    counts=np.zeros(shape,np.int64);sums=np.zeros(shape); nzero=np.zeros(shape[:2])
    for i,path in enumerate(files[:32]):
        with np.load(path) as d:
            uuids.append(str(d["source_uuid"]))
            n,o,z=training_hist(d,ncell)
            counts[i%NSPLIT]+=n;sums[i%NSPLIT]+=o;nzero[i%NSPLIT]+=z
    table=tuple(x.sum(0) for x in (counts,sums,nzero))
    beta=fit(table)
    replicas=[fit(tuple(t-b[i] for t,b in zip(table,(counts,sums,nzero)))) for i in range(NSPLIT)]
    with np.load(files[0]) as first:
        eta_edges = first["eta_edges"]
    np.savez(output/"calibration.npz",beta=beta,delete_group=np.stack(replicas),
             pt_edges=PT_EDGES,eta_edges=eta_edges,log_edges=LOG_EDGES)
    totals=np.zeros((NSPLIT,len(METHODS),2,49))
    size=np.zeros((NSPLIT,2),np.int64);signed=size.copy()
    moments2=np.zeros_like(totals)
    correction_replicas=np.zeros((NSPLIT,2,49))
    measures={m:[] for m in METHODS}; truth=[]
    testsources=0; recocount=0
    region_stats={}
    for i,path in enumerate(files[32:]):
        with np.load(path) as shard:
            d={key:shard[key] for key in shard.files}
            uuids.append(str(d["source_uuid"]))
            group=i%NSPLIT
            odds=d["odds"].astype(float);cell=d["cell"]; flag=d["zero"]; n=len(flag)
            p=expit(odds+beta[cell])
            pairs=d["pairs"]; a,b=pairs.T
            preds=dict(flag=flag,map=d["pixel_map"],raw=d["raw"],pilot=expit(odds),calibrated=p)
            for j,(key,v) in enumerate(preds.items()):
                vals,sq=moments(d,v)
                totals[group,j]+=vals; moments2[group,j]+=sq
                measures[key].append(np.asarray(v,dtype=np.float32))
            for k,alt in enumerate(replicas):
                correction_replicas[k]+=moments(d,expit(odds+alt[cell]))[0]
            size[group]+=np.array([n,len(a)]);signed[group]+=np.array([d["sign"].sum(),d["sign"][a].sum()])
            testsources+=int(d["source_entries"])
            recocount+=int(d["reco_pairs"])
            truth.append(flag)
            region_masks=dict(all=np.ones(n,bool),forward46=d["eta"]==46,
                              gen_pt_100=d["gen_pt"]>100,good=d["good"],trigger_match=d["hlt"])
            for name,mask in region_masks.items():
                if name not in region_stats:region_stats[name]=np.zeros((NSPLIT,2+len(METHODS)))
                region_stats[name][group]+=np.array([mask.sum(),flag[mask].sum(),*[v[mask].sum(dtype=float) for v in preds.values()]])
    if len(set(uuids))!=64:raise ValueError("source UUID reuse")
    flag=np.concatenate(truth);scores={}
    for k,parts in measures.items():
        if k=="flag":continue
        p=np.concatenate(parts).astype(float)
        clipped=p.clip(1e-15,1-1e-15)
        auc=(rankdata(p)[flag].sum()-flag.sum()*(flag.sum()+1)/2)/(flag.sum()*(~flag).sum())
        scores[k]=dict(auc=float(auc),brier=float(np.mean((p-flag)**2)),
                       logloss=float(-np.where(flag,np.log(clipped),np.log1p(-clipped)).mean()))
    result=dict(calibration_files=[p.name for p in sources[:32]],test_files=[p.name for p in sources[32:]],
                source_uuids=uuids,calibration_muons=int(counts.sum()),test_events=testsources,
                test_reco_selected_pairs=recocount,calibration_checkpoint_sha256=hashlib.sha256((model/"hit_response.pt").read_bytes()).hexdigest(),
                score=scores,eta_edges=eta_edges.tolist(),samples={},
                calibration="pilot offset plus hierarchical intercepts by reco eta, reco charge, ID and 26-60 GeV acceptance, trigger match, gen pT",
                uncertainty="separate eight-group delete-four-file jackknives for training calibration intercepts and evaluation at fixed base and pilot models")
    center=totals.sum(0);pop=signed.sum(0);flagidx=METHODS.index("flag")
    for j,sel in enumerate(SELECTIONS):
        metrics={}
        for k,name in enumerate(METHODS):
            arr=totals[:,k,j]-totals[:,flagidx,j]
            den=pop[j];point=arr.sum(0)/den
            reps=(arr.sum(0)-arr)/(den-signed[:,j,None])
            test_err=jack(reps);cal_err=jack(correction_replicas[:,j]/den) if name=="calibrated" else np.zeros(49)
            qa=moments2[:,k,j].sum(0);q0=moments2[:,flagidx,j].sum(0)
            metrics[name]=dict(mean_difference=point.tolist(),test_se=test_err.tolist(),cal_se=cal_err.tolist(),
                               combined_se=np.hypot(test_err,cal_err).tolist(),second_moment_ratio=(qa/q0).tolist(),
                               mean_variation=(center[k,j]/den).tolist())
        result["samples"][sel]=dict(n=int(size[:,j].sum()),signed=int(pop[j]),methods=metrics)
    result["predicted_counts"]={k:dict(n=int(a[:,0].sum()),zero=int(a[:,1].sum()),
                                   **{key:float(a[:,2+i].sum()) for i,key in enumerate(METHODS) if key!="flag"})
                                for k,a in region_stats.items()}
    (output/"closure.json").write_text(json.dumps(result,indent=2)+"\n")
    print("calibration muons",result["calibration_muons"],"test events",testsources,flush=True)
    for name,s in result["samples"].items():
        m=s["methods"]["calibrated"]; v=np.asarray(m["mean_difference"]); se=np.asarray(m["combined_se"])
        print(name,s["n"],"mode46",v[46],se[46],"coherent",v[48],se[48],
              "worst",np.argmax(abs(v)/se),np.max(abs(v)/se),flush=True)


def main():
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument("inputs",type=Path);p.add_argument("output",type=Path)
    p.add_argument("--model",type=Path,required=True)
    p.add_argument("--map",type=Path,default=Path("wremnants-data/data/calibration/pixelcorr.pkl.lz4"))
    p.add_argument("--wait-seconds",type=int,default=0,help="Wait for an extraction still running, per file")
    a=p.parse_args();run(a.inputs,a.output,a.model,a.map,a.wait_seconds)

if __name__=="__main__":
    main()
