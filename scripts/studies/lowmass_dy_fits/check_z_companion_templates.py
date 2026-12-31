#!/usr/bin/env python3
"""Check the background subtraction in the charge-separated Z companion veto.

Fit independent DY and combined non-DY scale factors in pass and fail, using
the two nominal MC templates in coarse reconstructed Z mass bins. The signed
templates and their sumw2 are preserved. The fits use iterative generalized
least squares, with counting and template variances. A simultaneous bootstrap
of data and both MC templates propagates the fitted data and simulated yields
to the ratio of survival efficiencies, including their shared shape inputs.
"""
import argparse
import json
from pathlib import Path

import numpy as np
import pandas as pd
from scipy.stats import chi2

DATA = "SingleMuon_2016PostVFP"
DY = "Zmumu_2016PostVFP"
BINNINGS = {
    "5_GeV": np.arange(60, 121, 5),
    "peak_and_two_sidebands": [60,80,100,120],
}


def templates(frame, edges):
    rows = frame[(frame.low >= edges[0]) & (frame.high <= edges[-1])].copy()
    rows["bin"] = np.searchsorted(edges, rows.low, side="right") - 1
    if np.any(rows.high > np.asarray(edges)[rows.bin+1]):
        raise ValueError("Coarse edge splits an input bin")
    rows["source"] = np.select([rows.process == DATA, rows.process == DY], ["data","dy"], "background")
    totals = rows.groupby(["source","bin"])[["yield","variance"]].sum()
    return np.concatenate([totals.loc[src].values.T for src in ["data","dy","background"]])


def fit(n, s, b, vn, vs, vb):
    """Vectorized WLS, one unconstrained signed fit per pseudoexperiment."""
    a = np.ones_like(n[:,:1]); c = a.copy()
    for _ in range(12):
        weight = 1./np.maximum(vn+a*a*vs+c*c*vb, 1.)
        def prod(p, q):
            return np.sum(weight*p*q, axis=1, keepdims=True)
        ss,bb,sb,sn,bn = prod(s,s),prod(b,b),prod(s,b),prod(s,n),prod(b,n)
        det = ss*bb - sb*sb
        if np.any(det <= 0):
            raise ValueError("Indistinguishable signal and background shapes")
        a, c = (bb*sn-sb*bn)/det, (ss*bn-sb*sn)/det
    pull = (n-a*s-c*b)/np.sqrt(np.maximum(vn+a*a*vs+c*c*vb, 1.))
    return a[:,0],c[:,0],pull


def estimate(x):
    return {"value":float(x[0]), "stat":float(np.std(x[1:], ddof=1))}


def check(frame, edges, rng, ntoys):
    results = {}
    fitted, nominal = {}, {}
    for state in ("pass","fail"):
        n,vn,s,vs,b,vb = templates(frame[frame.category==state], edges)
        # Template fluctuations are Gaussian with the MC sumw2 variance, while
        # data use their Poisson counting law. This requires coarse mass bins.
        data = np.vstack([n,rng.poisson(n, size=(ntoys,len(n)))])
        signal = np.vstack([s,rng.normal(s,np.sqrt(vs), size=(ntoys,len(s)))])
        background = np.vstack([b,rng.normal(b,np.sqrt(vb), size=(ntoys,len(b)))])
        dy_scale,bg_scale,pulls = fit(data,signal,background,vn,vs,vb)
        fitted[state] = dy_scale * signal.sum(axis=1)
        nominal[state] = signal.sum(axis=1)
        ndf = len(n)-2
        chisq = np.sum(pulls[0]**2)
        results[state] = {
            "data_count":int(n.sum()),"nominal_DY":float(s.sum()),"nominal_background":float(b.sum()),
            "DY_scale":estimate(dy_scale),"background_scale":estimate(bg_scale),
            "background_negative_toy_fraction":float(np.mean(bg_scale[1:]<0)),
            "fitted_DY":estimate(fitted[state]),"fitted_background":estimate(bg_scale*background.sum(axis=1)),
            "chi2":float(chisq),"ndf":ndf,"p_value":float(chi2.sf(chisq,ndf)),
            "pulls":pulls[0].tolist(), "max_abs_pull":float(np.max(np.abs(pulls[0]))),
            "min_background_effective_MC":float(np.min(b*b/vb)) if (vb>0).all() else None,
        }
    data_fail = fitted["fail"]/(fitted["fail"]+fitted["pass"])
    mc_fail = nominal["fail"]/(nominal["fail"]+nominal["pass"])
    results["fail_fraction_data"] = estimate(data_fail)
    results["fail_fraction_MC"] = estimate(mc_fail)
    results["fail_ratio"] = estimate(data_fail/mc_fail)
    results["survival_SF"] = estimate((1-data_fail)/(1-mc_fail))
    return results


def main():
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("input",type=Path)
    p.add_argument("output",type=Path)
    p.add_argument("--toys",type=int,default=4000)
    args=p.parse_args()
    rng=np.random.default_rng(6767)
    frame=pd.read_csv(args.input)
    frame=frame[frame.observable=="zmass"]
    output = {"source":str(args.input),"toy_count":args.toys,"seed":6767,
              "processes":{"DY":DY,"background":"all non-DY simulation"},"checks":{}}
    for key, edges in BINNINGS.items():
        entry=output["checks"][key]={"edges_GeV":list(map(float,edges))}
        for sign in ("minus","plus"):
            entry[sign]=check(frame[frame.charge==sign],edges,rng,args.toys)
    args.output.write_text(json.dumps(output,indent=2,allow_nan=False)+"\n")


if __name__=="__main__":
    main()
