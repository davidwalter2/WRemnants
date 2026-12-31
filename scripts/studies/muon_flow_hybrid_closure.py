"""Dilepton reweighting plus common-draw object variations on unsupported legs.

The loose 15 GeV multiplicity, final 26–60 GeV selections, dilepton mass and
its bin are recomputed after varying fallback momenta. Unmatched candidates
contribute to the 15 GeV multiplicity and have fixed momenta, mirroring the
matched signal used by the November object benchmark.
"""
import argparse
import json
import os
from pathlib import Path
from tempfile import NamedTemporaryFile
import time

import numpy as np

from muon_flow_cache_closure import ETA, MASS, accepted, dimuon_mass
from muon_flow_hybrid_resolution import shard, support_mask, varied_pt
from muon_flow_score_ensemble import GROUPS, MASS_TENSOR, NOV_HIST, NOV_TABLE, november_reference, write_json


def select(d, pt, n_events, unmatched):
    candidates = np.flatnonzero(d["object_mask"] & (pt > 15))
    counts = np.bincount(d["entry"][candidates], minlength=n_events)
    active = (counts == 2) & (unmatched == 0)
    pairs = candidates[active[d["entry"][candidates]]].reshape(-1, 2)
    pairs = pairs[np.prod(d["charge"][pairs], axis=1) < 0]
    nom_pt, eta, phi = (d[k][pairs] for k in ("pt","eta","phi"))
    # Use the November object-study transformation of the nominal massive pair.
    mass = dimuon_mass(nom_pt, eta, phi) * np.sqrt(np.prod(pt[pairs] / nom_pt, axis=1))
    good = accepted(pt[pairs], mass)
    pairs, eta, mass = pairs[good], eta[good], mass[good]
    eta_pair = np.where(abs(eta[:, 0]) > abs(eta[:, 1]), eta[:, 0], eta[:, 1])
    bins = (np.searchsorted(ETA, eta_pair, side="right") - 1) * (len(MASS)-1)
    bins += np.searchsorted(MASS, mass, side="right") - 1
    return pairs, bins


def counts_by_gen_branch(mask, d, signs, w):
    keep = np.flatnonzero(mask)
    return (len(keep), signs[keep].sum(),
            signs[keep] @ (w[keep].astype(float)-1))


def part(study, out, idx, bounds):
    import uproot

    source = shard(study, idx)
    keys = ("entry","muon_index","gen_weight","pt","raw_pt","eta","phi","charge","gen_pt",
            "gen_eta","gen_phi","gen_charge","object_mask","closure_loose","n_object_pt15",
            "s2_nom","delta_s2","n_pixel_hits")
    with np.load(source) as f:
        d = {k:f[k] for k in keys}
        meta = json.loads(str(f["metadata"]))
    for name in ("pt", "raw_pt", "eta", "phi"):
        d[name] = d[name].astype(float)
    d["entry"] = d["entry"].astype(np.int64)
    d["object_mask"] = d["object_mask"].astype(bool)
    n = meta["source_entries"]
    eligible = support_mask(d, bounds)
    sign = np.sign(d["gen_weight"]).astype(float)
    with np.load(out / "conditional_cache" / source.name) as f:
        assert str(f["source_uuid"]) == meta["source_uuid"]
        np.testing.assert_array_equal(f["raw_bounds"], bounds)
        np.testing.assert_array_equal(f["rows"], np.flatnonzero(eligible))
        for key in ("entry","muon_index"):
            np.testing.assert_array_equal(d[key][eligible], f["entries" if key=="entry" else key])
        w = np.ones((len(sign),72), dtype="f4")
        w[eligible] = f["weight"]
    with uproot.open(study/"extended/cache"/(source.stem+".root")) as f:
        assert json.loads(str(f["Meta"]))["source_uuid"] == meta["source_uuid"]
        r = f["MuonWeights"].arrays(["entry","muon_index","weight"],library="np")
        for k in ("entry","muon_index"):
            np.testing.assert_array_equal(r[k],d[k])
        old = r["weight"]
    if not np.isfinite(w).all() or np.any(w<0):
        raise ValueError("invalid conditional weights")
    nbin=(len(ETA)-1)*(len(MASS)-1)
    # Every event with matched muons repeats its total nominal object count.
    all_object = np.zeros(n,dtype=np.int32)
    all_object[d["entry"]] = d["n_object_pt15"]
    nom_matched = d["object_mask"] & (d["pt"]>15)
    unmatched = all_object - np.bincount(d["entry"][nom_matched],minlength=n)
    if np.any(unmatched<0):
        raise ValueError("negative unmatched candidate count")
    pairs,bins = select(d,d["pt"],n,unmatched)
    ev = d["entry"][pairs[:,0]]
    pair_sign=sign[pairs[:,0]]
    nominal=np.bincount(bins,weights=pair_sign,minlength=nbin)
    nom_event_bin=np.full(n,-1)
    nom_event_bin[ev]=bins
    matrices={m:np.empty((nbin,72)) for m in ("hybrid","object","flow")}
    moves={m:np.zeros((4,72),dtype=int) for m in ("hybrid","object")}
    leg_types=eligible[pairs].sum(axis=1)
    for v in range(72):
        varied=varied_pt(d["raw_pt"],d["pt"],d["s2_nom"],d["delta_s2"][:,v])
        for name,pt in (("hybrid",np.where(eligible,d["pt"],varied)),("object",varied)):
            pair,ibin=select(d,pt,n,unmatched)
            evt=d["entry"][pair[:,0]]
            pw=sign[pair[:,0]]
            if name=="hybrid":
                pw=pw*w[pair[:,0],v].astype(float)*w[pair[:,1],v]
            matrices[name][:,v]=np.bincount(ibin,weights=pw,minlength=nbin)-nominal
            orig=nom_event_bin[evt]
            nin=np.count_nonzero(orig<0)
            moves[name][:,v]=[nin,len(ev)-len(evt)+nin,np.count_nonzero((orig>=0)&(ibin!=orig)),
                                np.count_nonzero((orig<0)&np.any(~eligible[pair],axis=1))]
        original_weight=old[pairs[:,0],v].astype(float)*old[pairs[:,1],v]
        matrices["flow"][:,v]=np.bincount(bins,weights=pair_sign*(original_weight-1),minlength=nbin)
    with np.load(study/"extended/hybrid_fit/signed_spectra"/f"file_{idx:02d}.npz") as f:
        np.testing.assert_allclose(nominal,f["nominal"],rtol=0,atol=0)
        np.testing.assert_allclose(matrices["flow"],f["flow"],rtol=1e-8,atol=5e-10)
    loose=d["closure_loose"].astype(bool)
    _,start,counts=np.unique(d["entry"][loose],return_index=True,return_counts=True)
    loose[loose]=np.arange(counts.sum())-np.repeat(start,counts)<2
    selections={"qualified":eligible, "all":np.ones_like(eligible),
                "loose_qualified":loose&eligible, "loose":loose, "unsupported":~eligible,
                "qualified_nohit":eligible&(d["n_pixel_hits"]==0),
                "qualified_high_pt":eligible&(d["gen_pt"]>100)}
    nums,den,counts_mu={},{},{}
    for label,mask in selections.items():
        counts_mu[label],den[label],nums[label]=counts_by_gen_branch(mask,d,sign,w)
    result=dict(nominal=nominal,**matrices,source_uuid=meta["source_uuid"],number=idx,
                events=n, pairs=len(ev), pair_by_qualified=np.bincount(leg_types,minlength=3),
                conditional_range=[w[eligible].min(),w[eligible].max()],
                conditional_above=[np.count_nonzero(w[eligible].max(axis=1)>t) for t in (2,10,100)],
                selected_conditional_range=[w[pairs].min(),w[pairs].max()],
                raw_flow_range_qualified=[old[eligible].min(),old[eligible].max()])
    result.update({"moves_"+k:v for k,v in moves.items()})
    for label in selections:
        result.update({"norm_"+label:nums[label],"den_"+label:den[label],"count_"+label:counts_mu[label]})
    path=out/"parts"/f"file_{idx:02d}.npz"
    path.parent.mkdir(parents=True,exist_ok=True)
    with NamedTemporaryFile(dir=path.parent,suffix=".npz",delete=False) as f:
        tmp=Path(f.name)
        np.savez_compressed(f,**result)
    os.replace(tmp,path)
    print(f"{idx}: {len(ev)} pairs, {np.count_nonzero(leg_types<2)} with object fallback",flush=True)


def summarize(out,files):
    score,ref,_,_=november_reference(NOV_HIST,MASS_TENSOR,NOV_TABLE)
    score=score.ravel()
    rows=[]
    for i in files:
        with np.load(out/"parts"/f"file_{i:02d}.npz") as f:
            rows.append({k:f[k] for k in f})
    if len({str(p["source_uuid"]) for p in rows})!=len(files):
        raise ValueError("duplicate Nano source")
    def stack(k):
        return np.stack([p[k] for p in rows])
    def total(k):
        return stack(k).sum(axis=0)
    def ratio(n,d):
        val=n.sum(axis=0)/d.sum()
        if len(d)==1:
            return val,None,None
        jack=(n.sum(axis=0)-n)/(d.sum()-d)[:,None]
        return val,jack,np.std(jack,axis=0)*np.sqrt(len(d)-1)
    result=dict(files=list(files),events=int(total("events")),selected_pairs=int(total("pairs")),
                signed_selected=float(total("nominal").sum()),raw_bounds=json.loads((out/"support.json").read_text()),
                pair_count_by_qualified=total("pair_by_qualified").tolist(),normalization={})
    for k in ("conditional_range","raw_flow_range_qualified","selected_conditional_range"):
        a=stack(k)
        result[k]=[float(a[:,0].min()),float(a[:,1].max())]
    result["conditional_above_2_10_100"]=total("conditional_above").tolist()
    for key in rows[0]:
        if key.startswith("norm_"):
            label=key[5:]
            val,_,err=ratio(stack(key),stack("den_"+label))
            result["normalization"][label]=dict(muons=int(total("count_"+label)),per_mode=val.tolist(),
                rms_all=float(np.sqrt(np.mean(val**2))),rms_c=float(np.sqrt(np.mean(val[:24]**2))),
                three_se=int(np.sum(abs(val)>3*err)) if err is not None else None,
                per_mode_se=err.tolist() if err is not None else None)
    denom=stack("nominal") @ score**2
    proj={}
    for method in ("hybrid","object","flow"):
        num=100*np.einsum("fmk,m->fk",stack(method),score)
        proj[method]=ratio(num,denom)
    result["projections"]={m:v[0].tolist() for m,v in proj.items()}
    result["groups"]={}
    for name,sl in GROUPS.items():
        group={}
        for m in proj:
            v=proj[m][0][sl]
            group[m]=dict(rms_to_november10=float(np.sqrt(np.mean((v-ref["brute10"][sl])**2))),
                          correlation_to_november10=float(np.corrcoef(v,ref["brute10"][sl])[0,1]))
        for other in ("flow","object"):
            change=proj["hybrid"][0][sl]-proj[other][0][sl]
            metric=dict(rms=float(np.sqrt(np.mean(change**2))),max_abs=float(max(abs(change))))
            if len(rows)>1:
                js=proj["hybrid"][1][:,sl]-proj[other][1][:,sl]
                metric.update(rms_jackknife_se=float(np.sqrt(len(rows)-1)*np.std(np.sqrt(np.mean(js**2,axis=1)))),
                              median_per_mode_se=float(np.median(np.std(js,axis=0)*np.sqrt(len(rows)-1))))
            group["hybrid_minus_"+other]=metric
        result["groups"][name]=group
    result["migrations"]={name:dict(zip(("in","out","bin","in_with_fallback"),
                                       total("moves_"+name).tolist())) for name in ("object","hybrid")}
    write_json(out/"hybrid_closure.json",result)
    return result


def fallback_migrations(study, out, files):
    """Check actual low-selection migrations in the sparse object branch."""
    bounds=json.loads((out/"support.json").read_text())["raw_bounds"]
    count=0
    in_count=np.zeros(72,dtype=int)
    out_count=in_count.copy()
    bin_count=in_count.copy()
    moved_rows=0
    for i in files:
        with np.load(shard(study,i)) as f:
            d={k:f[k] for k in ("pt","eta","phi","charge","raw_pt","gen_pt","gen_eta","gen_phi","gen_charge")}
            use=~support_mask(d,bounds)
            observed=d["pt"][use,None].astype(float)
            varied=varied_pt(d["raw_pt"][use,None].astype(float),observed,
                             f["s2_nom"][use,None],f["delta_s2"][use])
        selected=(observed>26)&(observed<60)
        accepted_var=(varied>26)&(varied<60)
        in_count+=(~selected & accepted_var).sum(axis=0)
        out_count+=(selected & ~accepted_var).sum(axis=0)
        # 0.25 GeV pT bins below 120 GeV plus overflow.
        different=np.minimum(np.floor(4 * observed),480)!=np.minimum(np.floor(4 * varied),480)
        bin_count+=different.sum(axis=0)
        moved_rows+=np.any(different,axis=1).sum()
        count+=int(use.sum())
    report=dict(unsupported=count,pt_bin_width_GeV=.25,pt_overflow_GeV=120,
                tracks_moving_any_bin=int(moved_rows),per_mode_bin_moves=bin_count.tolist(),
                per_mode_into_26_60=in_count.tolist(),per_mode_out_of_26_60=out_count.tolist())
    write_json(out/"fallback_migrations.json",report)
    print(count,moved_rows,int(bin_count.sum()),in_count.sum(),out_count.sum(),flush=True)


def main():
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument("--study",type=Path,required=True)
    p.add_argument("--out",type=Path,required=True)
    p.add_argument("--first",type=int,default=4)
    p.add_argument("--last",type=int,default=35)
    p.add_argument("--stride",type=int,default=1)
    p.add_argument("--wait",action="store_true",help="wait up to 30 min/file for its atomically published cache")
    p.add_argument("--summarize-only",action="store_true")
    p.add_argument("--fallback-only",action="store_true",help="check migrations of all object-branch legs before ID cuts")
    args=p.parse_args()
    files=range(args.first,args.last+1,args.stride)
    if args.fallback_only:
        fallback_migrations(args.study,args.out,files)
        return
    if not args.summarize_only:
        bounds=json.loads((args.out/"support.json").read_text())["raw_bounds"]
        for i in files:
            path=args.out/"conditional_cache"/shard(args.study,i).name
            if args.wait:
                deadline=time.monotonic()+1800
                while not path.exists() and time.monotonic()<deadline:
                    time.sleep(5)
            part(args.study,args.out,i,bounds)
    if args.summarize_only or args.stride==1:
        r=summarize(args.out,files)
        print(json.dumps(r["groups"]["c"],indent=2))


if __name__=="__main__":
    main()
