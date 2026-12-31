"""Fit one hit-conditional Z response flow and validate its zero-hit posterior on separate files.

Use the nominally smeared pT and CVH generator match from muon_flow_resolution_inputs.py.
The two conditional densities share parameters. The empirical prior is separate from
the likelihood, and the Monte Carlo hit flag is never an input to posterior evaluation.
"""
import argparse
import json
import pickle
from pathlib import Path

import lz4.frame
import numpy as np
import torch
from scipy.special import expit, logit
from scipy.stats import rankdata
from scripts.corrections.muon_calibration.train_muon_response_flow import build_flow, compute_targets_and_conditioning

COLS = ("pt","eta","phi","charge","gen_pt","gen_eta","gen_phi","gen_charge","n_pixel_hits","gen_weight","entry")
PT = np.array([0,15,25,35,45,60,100,10000.])
ETA = np.linspace(-2.4,2.4,25)
CONFIG = dict(n_features=3,n_cond=6,n_transforms=5,hidden_features=64,n_hidden_layers=2)


def load(files):
    data = {k: [] for k in COLS}
    offset = 0
    for path in files:
        with np.load(path) as f:
            for key in COLS:
                a = f[key]
                data[key].append(a+offset if key=="entry" else a)
            offset += int(f["source_entries"])
    return {k:np.concatenate(a) for k,a in data.items()}


def response(data):
    k = data["charge"] / (data["pt"].astype(float) * np.cosh(data["eta"].astype(float)))
    kg = data["gen_charge"] / (data["gen_pt"].astype(float) * np.cosh(data["gen_eta"].astype(float)))
    y, c = compute_targets_and_conditioning(data["eta"],data["phi"],data["gen_eta"],data["gen_phi"],k,kg)
    return y, np.stack(list(c.values()),axis=1), k/kg


def prior_idx(data):
    return tuple((np.searchsorted(edges, vals, side="right")-1).clip(0,len(edges)-2)
                 for edges,vals in ((ETA,data["gen_eta"]),(PT,data["gen_pt"]))) + ((data["gen_charge"]>0).astype(int),)


def prior_table(data):
    idx = prior_idx(data)
    shape=(len(ETA)-1,len(PT)-1,2)
    n = np.zeros(shape); n0 = np.zeros(shape)
    np.add.at(n,idx,1)
    np.add.at(n0,idx,data["n_pixel_hits"]==0)
    # A sparse charge/pt cell gets 100 pseudo-observations with its eta-bin rate.
    eta_mean=(n0.sum((1,2))+.5)/(n.sum((1,2))+1.)
    return (n0+100.*eta_mean[:,None,None])/(n+100.)


def train(d, output, epochs, device):
    y,c,_ = response(d)
    fit = d["entry"] % 20 != 0  # entire events stay together
    val = ~fit
    med=np.median(y[fit],axis=0)
    width=np.maximum(np.median(abs(y[fit]-med),axis=0),1e-8)
    # Same smooth invertible target transformation for both hit classes.
    # Its Jacobian cancels in the posterior.
    xm,xs=c[fit].mean(0),c[fit].std(0).clip(1e-8)
    x=torch.tensor(np.arcsinh((y-med)/width),device=device)
    ctx=torch.tensor((c-xm)/xs,device=device)
    zero=d["n_pixel_hits"]==0
    z=torch.tensor(zero.astype(np.float32),device=device)
    ctx=torch.cat([ctx,2*z[:,None]-1],1)
    # Moderate rare-class weighting; the empirical prior is always estimated from unweighted counts.
    frac=zero[fit].mean()
    w=torch.where(z.bool(),.25/frac,.75/(1-frac))
    model=build_flow(**CONFIG).to(device)
    optimizer=torch.optim.AdamW(model.parameters(),lr=0.0015,weight_decay=1e-4)
    inds=torch.tensor(np.flatnonzero(fit),device=device); valid=torch.tensor(np.flatnonzero(val),device=device)
    best=float("inf"); best_epoch=-1
    for epoch in range(epochs):
        model.train()
        for b in inds[torch.randperm(len(inds),device=device)].split(4096):
            loss=-(model(ctx[b]).log_prob(x[b])*w[b]).mean()
            optimizer.zero_grad(set_to_none=True); loss.backward()
            torch.nn.utils.clip_grad_norm_(model.parameters(),10.)
            optimizer.step()
        model.eval()
        with torch.no_grad():
            tot=sum(float((-model(ctx[b]).log_prob(x[b])*w[b]).sum()) for b in valid.split(4096))
        val_loss=tot/len(valid)
        print(f"epoch {epoch+1}, hit-weighted val NLL {val_loss:.7f}",flush=True)
        if val_loss<best:
            best=val_loss; best_epoch=epoch+1
            torch.save(dict(state=model.state_dict(),config=CONFIG,preproc={k:torch.from_numpy(a) for k,a in
                      dict(target_median=med,target_width=width,cond_mean=xm,cond_std=xs).items()},
                      epoch=best_epoch),output)
        if epoch==epochs*2//3:
            for group in optimizer.param_groups: group["lr"]*=.33
    return best_epoch


@torch.no_grad()
def posterior(d, table, checkpoint, device):
    y,c,q=response(d)
    payload=torch.load(checkpoint,map_location=device,weights_only=True)
    flow=build_flow(**payload["config"]).to(device).eval()
    flow.load_state_dict(payload["state"]); pp=payload["preproc"]
    x=torch.asinh((torch.tensor(y,device=device)-pp["target_median"])/pp["target_width"])
    c=(torch.tensor(c,device=device)-pp["cond_mean"])/pp["cond_std"]
    ratios=[]
    for xx,cc in zip(x.split(4096),c.split(4096)):
        hit=torch.ones_like(cc[:,:1])
        with_hits=flow(torch.cat([cc,-hit],1)).log_prob(xx)
        without=flow(torch.cat([cc,hit],1)).log_prob(xx)
        ratios.append((without-with_hits).cpu().numpy().astype(float))
    prior=table[prior_idx(d)]
    return prior, expit(logit(prior)+np.concatenate(ratios)), q


def report(d, predictions, q):
    zero=d["n_pixel_hits"]==0
    signed=np.sign(d["gen_weight"])
    def group(mask):
        n=int(mask.sum())
        if n==0: return {"n":0}
        yy=zero[mask]; ids=d["entry"][mask]; _,start=np.unique(ids,return_index=True)
        row=dict(n=n,zero=int(yy.sum()))
        for method,full in predictions.items():
            prob=full[mask]
            delta=prob-yy
            per_event=np.add.reduceat(delta,start)
            sd=np.sqrt(np.sum(per_event**2))
            row[method]=dict(expected=float(prob.sum()),delta=float(delta.sum()),paired_se_count=float(sd),
                             signed_delta=float(np.dot(delta,signed[mask])),
                             brier=float(np.mean(delta**2)))
        return row
    selections={"all":np.ones(len(q),bool)}
    for name,x,edges in [
        ("gen_eta",d["gen_eta"],[-np.inf,-1.6,-.9,0,.9,1.6,np.inf]),
        ("gen_pt",d["gen_pt"],[0,15,25,35,45,60,100,np.inf]),
        ("abs_qopr_minus_one",abs(q-1),[0,.01,.03,.10,.30,np.inf]),
        ("posterior",predictions["flow"],[0,.01,.03,.10,.30,.70,1.0001])
    ]:
        for low,hi in zip(edges,edges[1:]): selections[f"{name}_{low}_{hi}"]=(x>=low)&(x<hi)
    for charge in (-1,1): selections[f"gen_charge_{charge}"]=d["gen_charge"]==charge
    groups={k:group(mask) for k,mask in selections.items()}
    for name,v in predictions.items():
        p=np.clip(v,1e-15,1-1e-15)
        groups["all"][name].update(auc=float((rankdata(p)[zero].sum()-zero.sum()*(zero.sum()+1)/2)/(zero.sum()*(~zero).sum())),
               logloss=float(-np.where(zero,np.log(p),np.log1p(-p)).mean()))
    return groups


def map_probs(d,q,h):
    vals=h.values()
    indices=[]
    for ax,data in zip(h.axes[1:],(d['eta'],d['charge'],d['gen_pt'],q)):
        indices.append((np.searchsorted(ax.edges,data,side="right")-1).clip(0,ax.size-1))
    return {f"map_category_{t}": vals[(t,*indices)] for t in range(vals.shape[0])}


def variation_tests(d, flow, res, map_probs, design=None, covariance=None):
    """Single-muon 48 eta-local variations and the coherent variation for each trigger hypothesis."""
    import hist
    output = {}
    z = d["n_pixel_hits"] == 0
    sign = np.sign(d["gen_weight"]).astype(float)
    for icat, cat in enumerate(("NonTrig", "Trig")):
        frac = []
        for source in ("data", "mc"):
            h = res[f"hNValidPixelHits{cat}_{source}"][{"pt": hist.sum}]
            h0 = h[{"nvalidpixel": 0j}]
            h1 = h[{"nvalidpixel": hist.tag.Slicer()[1j::hist.sum]}]
            lookup = dict(eta=d["eta"], charge=d["charge"])
            idx = tuple((np.searchsorted(ax.edges, lookup[ax.name], side="right")-1).clip(0,ax.size-1)
                        for ax in h0.axes)
            v0, v1 = h0.values()[idx], h1.values()[idx]
            frac.append(np.divide(v0, v0+v1, out=np.zeros_like(v0), where=(v0+v1)!=0))
        pd, pm = frac
        w0 = np.divide(pd,pm,out=np.ones_like(pd),where=pm!=0)
        w1 = np.divide(1-pd,1-pm,out=np.ones_like(pd),where=pm!=1)
        # Signed count difference in the local variation pT-integrated yield.
        eta_bin = (np.searchsorted(h0.axes["eta"].edges, d["eta"], side="right")-1).clip(0,h0.axes["eta"].size-1)
        nbin = h0.axes["eta"].size
        valid = (d["eta"] >= h0.axes["eta"].edges[0]) & (d["eta"] < h0.axes["eta"].edges[-1])
        den = sign.sum()
        flag = np.where(valid,(w1-1)+(w0-w1)*z,0.)
        evt=d["entry"]
        for name,prob in {"flow":flow, "map":map_probs.get(f"map_category_{icat}")}.items():
            if prob is None: continue
            delta = np.where(valid,(w0-w1)*(prob-z),0.)
            shift = flag+delta
            local=lambda weights: np.bincount(eta_bin,weights=weights,minlength=nbin)
            means = np.r_[local(sign*delta),np.sum(sign*delta)]/den
            # A pair of legs in the same eta bin shares an event, including in the coherent mode.
            group=evt*(nbin+1)+eta_bin
            uniq,inv=np.unique(group,return_inverse=True)
            event_sums=np.bincount(inv,weights=sign*delta)
            local_var=np.bincount(uniq.astype(np.int64)%(nbin+1),weights=event_sums**2,minlength=nbin)
            _,start=np.unique(evt,return_index=True)
            all_var=np.sum(np.add.reduceat(sign*delta,start)**2)
            se = np.sqrt(np.r_[local_var,all_var])/abs(den)
            output[f"{cat}_{name}"] = dict(delta_mean_weight=means.tolist(), paired_se=se.tolist(),
                coherent_second_moment_ratio=float((shift@shift)/(flag@flag)))
            if design is not None and name == "flow":
                factor = valid*sign*(w0-w1)*prob*(1-prob)/den
                # Sum per parameter within each eta-local mode, then coherently for mode 48.
                jac = np.stack([local(factor*column) for column in design.T],axis=1)
                jac = np.vstack([jac,jac.sum(axis=0)])
                cal_se = np.sqrt(np.maximum(np.einsum("ij,jk,ik->i", jac,covariance,jac),0.))
                output[f"{cat}_{name}"].update(calibration_fit_se=cal_se.tolist(),
                    paired_se_with_calibration=np.hypot(se,cal_se).tolist(),eta_edges=h0.axes["eta"].edges.tolist())
    return output


def main():
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument("--inputs",type=Path,required=True)
    p.add_argument("--output",type=Path,required=True)
    p.add_argument("--epochs",type=int,default=30)
    p.add_argument("--extra-validation",type=int,default=12,help="last validation file, inclusive")
    p.add_argument("--pixel-map",type=Path,default=Path("wremnants-data/data/calibration/pixelcorr.pkl.lz4"))
    p.add_argument("--device",default="cuda")
    p.add_argument("--replay",action="store_true",help="reuse a checkpoint already trained on these files")
    a=p.parse_args(); a.output.mkdir(parents=True,exist_ok=True)
    if a.extra_validation<4: p.error("validation must include file 4")
    def filename(i):
        found=list(a.inputs.glob(f"NanoV9MCPostVFP_{i}_*.npz"))
        if len(found)!=1: raise ValueError(f"Expected one input for {i}: {found}")
        return found[0]
    files=[filename(i) for i in range(1,4)]
    d=load(files); table=prior_table(d)
    np.savez(a.output/"prior.npz",table=table,eta_edges=ETA,pt_edges=PT)
    torch.manual_seed(9304)
    checkpoint=a.output/"hit_response.pt"
    best=int(torch.load(checkpoint,map_location="cpu",weights_only=True)["epoch"]) if a.replay else train(d,checkpoint,a.epochs,a.device)
    result=dict(train_files=list(map(str,files)),train_muons=len(d["pt"]),train_zero=int((d["n_pixel_hits"]==0).sum()),
                seed=9304,epochs=a.epochs,best_epoch=best,hit_rate_prior_pseudocount=100,pixel_map=str(a.pixel_map))
    del d
    with lz4.frame.open(a.pixel_map,"rb") as f: res=pickle.load(f)
    h=res.get("hZeroPixelProb")
    result["map_axes"] = [x.name for x in h.axes] if h is not None else None
    for nums in ([4], range(5,a.extra_validation+1)):
        if not len(nums): continue
        vv=[filename(i) for i in nums]; d=load(vv)
        prior,flow,q=posterior(d,table,checkpoint,a.device)
        prediction={"prior":prior,"flow":flow}
        if h is not None: prediction.update(map_probs(d,q,h))
        key=f"validate_{nums[0]}_{nums[-1]}"
        result[key]=dict(files=list(map(str,vv)),groups=report(d,prediction,q),
                         variations=variation_tests(d,flow,res,prediction))
        (a.output/"pixel_pilot.json").write_text(json.dumps(result,indent=2)+"\n")
        print(key,result[key]["groups"]["all"],flush=True)


if __name__=="__main__":
    main()
