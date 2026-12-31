#!/usr/bin/env python3
"""Check OS/SS companion efficiency background subtraction with Z mass templates.

Each charge, isolation category and mT range is treated separately. Toys in
the joint OS/SS cells propagate the correlations of the paired selections.
"""
import argparse
from pathlib import Path

import numpy as np
import pandas as pd

from check_z_companion_templates import BINNINGS, fit


def read_arrays(group):
    masses = np.sort(group.mass_low.unique())
    index = pd.MultiIndex.from_product(
        [["data", "dy", "background"], [0, 1], [0, 1], masses],
        names=["sample", "fail_os", "fail_ss", "mass_low"],
    )
    cols = ["yield_value", "sumw2"]
    frame = group.set_index(index.names)[cols].reindex(index)
    values = frame.to_numpy().reshape(3, 2, 2, len(masses), 2)
    if np.any(~np.isfinite(values)):
        raise ValueError("Joint spectrum is incomplete")
    return masses, values[..., 0], values[..., 1]


def generate_toys(gen, n, var, ntoys):
    shape = (ntoys, *n.shape[1:])
    nd = gen.poisson(n[0], size=shape)
    ns = gen.normal(n[1], np.sqrt(var[1]), size=shape)
    nb = gen.normal(n[2], np.sqrt(var[2]), size=shape)
    return np.concatenate([n[:,np.newaxis], np.stack([nd,ns,nb])], axis=1)


def coarse(values, masses, edges):
    return np.stack([values[..., (masses>=lo)&(masses<hi)].sum(axis=-1)
                     for lo,hi in zip(edges[:-1],edges[1:])], axis=-1)


def subtract(data, sig, bkg, vs, vb, vd, method, edges):
    ns = sig.sum(axis=1)
    diagnostic = {}
    if method == "MC subtraction":
        ys = (data - bkg).sum(axis=1)
    elif method == "linear sidebands":
        # Equal-width sidebands bracket the peak and cancel a linear mass spectrum.
        # DY template corrects for signal leakage into the sidebands.
        x = np.asarray(edges[:-1])
        c = np.where((x>=80)&(x<100), 1., np.where((x>=70)&(x<110), -1., 0.))
        with np.errstate(divide="ignore", invalid="ignore"):
            eff = (sig @ c) / ns
            ys = (data @ c) / eff
        diagnostic["sideband_mc_background_bias"] = (bkg[0] @ c) / eff[0]
        diagnostic["peak_minus_sideband_signal_fraction"] = eff[0]
    else:
        a, k, pulls = fit(data, sig, bkg, vd, vs, vb)
        ys = a * ns
        diagnostic.update(background_scale=k[0], background_scale_err=np.std(k[1:],ddof=1),
                          negative_background_toys=np.mean(k[1:]<0),
                          chi2=np.sum(pulls[0]**2), ndf=len(edges)-3)
    return ys, ns, diagnostic


def record(row, key, values):
    row[key] = values[0]
    toys = values[1:]
    valid = np.isfinite(toys)
    row[key+"_valid_toys"] = np.mean(valid)
    row[key+"_err"] = np.std(toys, ddof=1) if valid.all() else np.nan
    quantiles = np.quantile(toys[valid], [.16,.84]) if valid.any() else (np.nan,np.nan)
    row[key+"_q16"], row[key+"_q84"] = quantiles


def measure(group, gen, ntoys):
    masses, n, v = read_arrays(group)
    toys = generate_toys(gen, n, v, ntoys)
    results = []
    for method,edges in [("MC subtraction", [60,120]), *BINNINGS.items(),
                         ("linear sidebands", [60,70,80,100,110,120])]:
        joint, var = coarse(toys, masses, edges), coarse(v, masses, edges)
        estimates = {}
        for sign,axis in (("OS", 3), ("SS", 2)):
            y = joint.sum(axis=axis)
            vy = var.sum(axis=axis-1)
            fitted, simulated = [], []
            diagnostic = {}
            for fail in (0,1):
                state = "fail" if fail else "pass"
                data,sig,bkg = y[:,:,fail]
                vd,vs,vb = vy[:,fail]
                diagnostic.update({state+"_data":data[0].sum(), state+"_nominal_dy":sig[0].sum(),
                                   state+"_nominal_background":bkg[0].sum(),
                                   state+"_nominal_background_err":np.sqrt(vb.sum())})
                try:
                    ys, ns, diag = subtract(data,sig,bkg,vs,vb,vd,method,edges)
                except ValueError:
                    # No identifiable DY/background shape contrast in this projection.
                    ys = np.full(ntoys+1,np.nan)
                    ns = sig.sum(axis=1)
                    diag = {"degenerate_templates":True}
                diagnostic.update({state+"_"+k: val for k,val in diag.items()})
                fitted.append(ys)
                simulated.append(ns)
            with np.errstate(divide="ignore", invalid="ignore"):
                data_failure = fitted[1] / (fitted[0]+fitted[1])
                sim_failure = simulated[1] / (simulated[0]+simulated[1])
                metrics = {"failure_data":data_failure, "failure_dy":sim_failure,
                           "failure_ratio":data_failure/sim_failure,
                           "survival_sf":(1.-data_failure)/(1.-sim_failure)}
            if method == "linear sidebands":
                # If non-DY curved across the peak this inferred DY yield is
                # biased. Check the implied correction using nominal MC as data.
                fp = simulated[1][0] + diagnostic["fail_sideband_mc_background_bias"]
                pp = simulated[0][0] + diagnostic["pass_sideband_mc_background_bias"]
                diagnostic["background_curve_bias_on_failure"] = fp/(fp+pp) - sim_failure[0]
            estimates[sign] = metrics
            row = dict(sign=sign, method=method, **diagnostic)
            for key,value in metrics.items():
                record(row, key, value)
            results.append(row)
        row = dict(sign="OS - SS", method=method)
        for key in ("failure_data","failure_dy","survival_sf"):
            delta = estimates["OS"][key] - estimates["SS"][key]
            record(row, key, delta)
        results.append(row)
    return results


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("input", type=Path)
    parser.add_argument("output", type=Path)
    parser.add_argument("--toys", type=int, default=1200)
    parser.add_argument("--seed",type=int,default=9331)
    args = parser.parse_args()
    gen=np.random.default_rng(args.seed)
    joint=pd.read_csv(args.input)
    keys=["binning","mt_low","mt_high","charge","isolation"]
    rows=[]
    for values,g in joint.groupby(keys, dropna=False, sort=True):
        category=dict(zip(keys,values))
        rows += [dict(category,**row) for row in measure(g, gen, args.toys)]
    pd.DataFrame(rows).to_csv(args.output,index=False)


if __name__ == "__main__":
    main()
