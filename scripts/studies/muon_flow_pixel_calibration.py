"""Calibrate the fixed pixel-response posterior on Z file 4, test on independent files 13–35."""
import argparse
import json
import pickle
from pathlib import Path

import lz4.frame
import numpy as np
from scipy.optimize import minimize
from scipy.special import expit, logit

from muon_flow_pixel_pilot import load, map_probs, posterior, report, variation_tests


SCORE_KNOTS = logit([0.0005,.005,.015,.04,.1,.25,.5,.7,.9,.98])
ETA_KNOTS = [-2.4,-1.8,-1.55,-1.2,-.9,-.45,0,.45,.9,1.2,1.55,1.8,2.4]
CURV_KNOTS = np.log1p(np.array([0,.01,.03,.08,.15,.3,.6,1.5])/.01)
PROB_EDGES = [0,.005,.01,.02,.03,.05,.1,.2,.3,.5,.7,.9,1.00001]


def linear_basis(x, knots):
    # Constant extension in the tails; remove the first column to avoid a second intercept.
    knots=np.asarray(knots)
    x=np.clip(x,knots[0],knots[-1])
    k=np.clip(np.searchsorted(knots,x,side="right")-1,0,len(knots)-2)
    t=(x-knots[k])/(knots[k+1]-knots[k])
    b=np.zeros((len(x),len(knots)),dtype=np.float32)
    b[np.arange(len(x)),k]=1-t; b[np.arange(len(x)),k+1]=t
    return b[:,1:]


def design(raw,eta,q):
    score=logit(np.clip(raw,1e-12,1-1e-12))
    offset=np.clip(score,SCORE_KNOTS[0],SCORE_KNOTS[-1])
    b=np.column_stack([np.ones((len(q),1),dtype=np.float32),linear_basis(score,SCORE_KNOTS),
                       linear_basis(eta,ETA_KNOTS),linear_basis(np.log1p(abs(q-1)/.01),CURV_KNOTS)])
    return offset,b


def fit(raw,d,q):
    offset,x=design(raw,d["gen_eta"],q)
    x=x.astype(float)
    y=d["n_pixel_hits"]==0
    strength=np.full(x.shape[1],3.)
    strength[0]=0. # unpenalized intercept preserves total count on file 4.
    def objective(beta):
        logodds=offset+x@beta
        nll=np.logaddexp(0,logodds) - y*logodds
        return nll.sum()+.5*np.sum(strength*beta**2), x.T@(expit(logodds)-y)+strength*beta
    result=minimize(objective,np.zeros(x.shape[1]),method="L-BFGS-B",jac=True,
                    options={"ftol":1e-13,"gtol":1e-7,"maxiter":1000})
    if not result.success: raise RuntimeError(result.message)
    beta=result.x
    p=expit(offset+x@beta)
    hess=x.T@(x*(p*(1-p))[:,None])+np.diag(strength)
    _,start=np.unique(d["entry"],return_index=True)
    scores=np.add.reduceat(x*(y-p)[:,None],start,axis=0)
    bread=np.linalg.inv(hess)
    cov=bread@(scores.T@scores)@bread.T
    return beta,cov


def calibration_bins(d,q,raw,cal,x,cov):
    z=(d["n_pixel_hits"]==0)
    ids=d["entry"]
    def bin_result(m):
        n=int(m.sum())
        if not n:return {"n":0}
        _,start=np.unique(ids[m],return_index=True)
        means=[z[m].mean(), raw[m].mean(), cal[m].mean()]
        def cluster_se(v):
            return float(np.linalg.norm(np.add.reduceat(v-v.mean(),start))/n)
        # Calibration-parameter contribution on the test covariate distribution.
        jac=np.einsum("ij,i->j",x[m],cal[m]*(1-cal[m]))/n
        cal_train_se=float(np.sqrt(max(jac@cov@jac,0)))
        observed_se=cluster_se(z[m].astype(float))
        sr=cluster_se(raw[m]-z[m]); sc=cluster_se(cal[m]-z[m])
        return dict(n=n,zero=int(z[m].sum()),observed_fraction=float(means[0]),mean_raw=float(means[1]),
                    mean_calibrated=float(means[2]),empirical_se=observed_se,raw_residual_se=sr,
                    calibrated_residual_se=sc,calibration_fit_se=cal_train_se,
                    calibrated_residual_se_with_calibration=float(np.hypot(sc,cal_train_se)))
    bins={}
    for name,v in (("raw",raw),("calibrated",cal)):
        bins[name]=[dict(lo=a,hi=min(b,1.),**bin_result((v>=a)&(v<b))) for a,b in zip(PROB_EDGES,PROB_EDGES[1:])]
    regions={"all":np.ones(len(z),bool)}
    for name,v,edges in (("gen_eta",d["gen_eta"],[-np.inf,-1.6,-.9,0,.9,1.6,np.inf]),
                         ("gen_pt",d["gen_pt"],[0,15,25,35,45,60,100,np.inf]),
                         ("abs_qopr_minus_one",abs(q-1),[0,.01,.03,.1,.3,np.inf])):
        for a,b in zip(edges,edges[1:]): regions[f"{name}_{a}_{b}"]=(v>=a)&(v<b)
    regions.update(charge_minus=d["gen_charge"]<0, charge_plus=d["gen_charge"]>0)
    return bins,{k:bin_result(v) for k,v in regions.items()}


def main():
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument("study",type=Path)
    p.add_argument("--map",type=Path,default=Path("wremnants-data/data/calibration/pixelcorr.pkl.lz4"))
    args=p.parse_args(); folder=args.study/"pixel"; checkpoint=folder/"hit_response.pt"
    table=np.load(folder/"prior.npz")["table"]
    def fname(i):
        matches=list((args.study/"inputs").glob(f"NanoV9MCPostVFP_{i}_*.npz"))
        if len(matches)!=1:raise ValueError(f"missing or ambiguous file {i}")
        return matches[0]
    calfile=fname(4)
    d=load([calfile])
    _,raw,q=posterior(d,table,checkpoint,"cuda")
    beta,cov=fit(raw,d,q)
    result=dict(calibration_file=str(calfile),calibration_muons=len(q),calibration_zero=int((d["n_pixel_hits"]==0).sum()),
                model_knots=dict(logit=SCORE_KNOTS.tolist(),eta=ETA_KNOTS,curvature=CURV_KNOTS.tolist()),
                beta=beta.tolist(),cluster_covariance=cov.tolist())
    # Compute on one source file at a time to cap inference-side memory. Combine only
    # the six columns needed for error estimates, calibration bins and corrections.
    files=[fname(i) for i in range(13,36)]
    with lz4.frame.open(args.map,"rb") as f:res=pickle.load(f)
    h=res.get("hZeroPixelProb")
    store={}; offset=0
    for filename in files:
        dd=load([filename]); prior,raw,q=posterior(dd,table,checkpoint,"cuda")
        off,x=design(raw,dd["gen_eta"],q); cal=expit(off+x@beta)
        vals={k:dd[k] for k in ("gen_eta","gen_pt","gen_charge","eta","charge","gen_weight","n_pixel_hits")}
        vals.update(entry=dd["entry"]+offset,raw=raw,cal=cal,q=q,prior=prior)
        if h is not None:vals.update(map_probs(dd,q,h))
        for k,v in vals.items():store.setdefault(k,[]).append(v)
        offset+=int(dd["entry"].max())+1
    data={k:np.concatenate(v) for k,v in store.items()}; del store
    predictions={k:data[k] for k in ("prior","raw","cal","map_category_0","map_category_1") if k in data}
    # report() names its primary model 'flow'. Reliability bins below use raw and calibrated scores separately.
    predictions["flow"]=predictions.pop("cal")
    groups=report(data,predictions,data["q"])
    result["test_files"]=list(map(str,files));result["metrics"]=groups["all"]
    _,x=design(data["raw"],data["gen_eta"],data["q"])
    result["reliability"],result["regions"]=calibration_bins(data,data["q"],data["raw"],data["cal"],x,cov)
    result["variations"]=variation_tests(data,data["cal"],res,predictions,x,cov)
    del x
    result["raw_variations"]={k:v for k,v in variation_tests(data,data["raw"],res,{}).items()}
    (folder/"pixel_calibrated.json").write_text(json.dumps(result,indent=2)+"\n")
    print(result["metrics"],flush=True)

if __name__=="__main__":
    main()
