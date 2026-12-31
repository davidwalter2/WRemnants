"""Fit the high-purity Kalman track response to paired, charge-tagged Υ(1S) spectra.

The two data/MC hash folds are disjoint. Fit fold zero and test the transformed
MC on fold one. The calibration is defined for truth-matched simulated tracks.
The measurement conditions on the selected pairs and their topology.
"""
import argparse
from concurrent.futures import ThreadPoolExecutor
from functools import lru_cache
import json
from pathlib import Path

import numpy as np
import uproot
from scipy.ndimage import gaussian_filter1d
from scipy.optimize import least_squares

from calibrate_upsilon_mass_response import event_hash
from wremnants.upsilon_samples import PB_PER_GEN_WEIGHT


ETA = [0., .8, 1.4, 2.4]
MUON_MASS = .1056583755
LO, HI, N = 9.1, 9.8, 700
NGROUPS = 3 * 3 * 4 * 2
NAMES = ([f"scale_eta{k}" for k in range(3)] + [f"curvature_eta{k}" for k in range(3)]
         + ["scale_pt_slope"] + [f"resolution_eta{k}" for k in range(3)])
STEPS = np.array([.001] * 7 + [.05] * 3)
CENTERS = LO + (np.arange(N // 5) + .5) * .005


def read_inputs(directory):
    records = []
    data = np.zeros((2, NGROUPS, N))
    cols = ["cat", "pt", "y", "mass", "event", "run", "luminosityBlock"]
    legs = [f"reco{q}{v}" for q in ("Plus", "Minus") for v in ("Pt", "Eta")]
    for sample in ["data", *PB_PER_GEN_WEIGHT]:
        is_data = sample == "data"
        paths = sorted(directory.glob(f"{sample}_*of*.root"))
        if not paths or any(".part" in p.name for p in paths) or len(paths) != int(paths[0].stem.split("of")[-1]):
            raise ValueError(f"Incomplete production for {sample}")
        extra = [] if is_data else ["matched", "state", "weight", "prefireNom", "genPlusPt", "genMinusPt"]
        for path in paths:
            with uproot.open(path, num_workers=1) as f:
                if not json.loads(str(f["metadata"])).get("require_high_purity"):
                    raise ValueError(f"Input lacks the high-purity selection: {path}")
                for a in f["Events"].iterate(cols + legs + extra, library="np", step_size=150_000):
                    keep = ((a["cat"] == 1) | ((a["cat"] == 2) & (abs(a["y"]) >= 1.25) & (abs(a["y"]) < 2.4)))
                    keep &= (a["mass"] > LO - .12) & (a["mass"] < HI + .12)
                    if not is_data:
                        keep &= a["matched"] & (a["state"] == 1)
                    a = {k: x[keep] for k, x in a.items()}
                    fold = (event_hash(a["event"], a["run"], a["luminosityBlock"]) & 1).astype(np.int8)
                    pp, pm = a["recoPlusPt"], a["recoMinusPt"]
                    ep, em = a["recoPlusEta"], a["recoMinusEta"]
                    ip, im = (np.searchsorted(ETA[1:-1], abs(e)) for e in (ep, em))
                    imbalance = (pp-pm)/(pp+pm)
                    group = (((ip*3+im)*4+np.searchsorted([-.25,0.,.25], imbalance))*2+(a["pt"]>=24)).astype(int)
                    if is_data:
                        k = np.floor((a["mass"]-LO)*1000).astype(int)
                        valid = (k>=0) & (k<N)
                        indices = (fold[valid]*NGROUPS+group[valid])*N+k[valid]
                        data += np.bincount(indices, minlength=data.size).reshape(data.shape)
                    else:
                        records.append(np.column_stack([a["mass"], pp, pm, np.cosh(ep), np.cosh(em),
                            a["genPlusPt"], a["genMinusPt"], ip, im, group, fold,
                            a["weight"]*a["prefireNom"]*PB_PER_GEN_WEIGHT[sample]]).astype(np.float32))
    return data.reshape(2, NGROUPS, N//5, 5).sum(axis=-1), np.concatenate(records)


def corrected_pt(reco, gen, eta_bin, charge, coeff):
    scale = (1. + coeff[:3][eta_bin] + charge * coeff[3:6][eta_bin] * reco/20.
             + coeff[6]*(reco-12.)/20.)
    return scale * (gen + (1.+coeff[7:][eta_bin])*(reco-gen))


def model_hist(records, pars, want_variance=False):
    """Recompute the invariant mass after changing the two pTs at fixed track directions."""
    hist = np.zeros((NGROUPS, N))
    coeff = pars * STEPS
    for start in range(0, len(records), 150_000):
        m, pp, pm, cp, cm, gp, gm, ip, im, group, _, wt = records[start:start+150_000].T
        pp, pm = pp.astype(float), pm.astype(float)
        qp = corrected_pt(pp, gp, ip.astype(int), +1, coeff)
        qm = corrected_pt(pm, gm, im.astype(int), -1, coeff)
        # Eliminate cos(opening angle) using the accurately stored nominal mass.
        ep, em = np.hypot(pp*cp, MUON_MASS), np.hypot(pm*cm, MUON_MASS)
        scalar = ep*em + MUON_MASS**2 - .5*m.astype(float)**2
        altered = np.sqrt(2*(MUON_MASS**2 + np.hypot(qp*cp, MUON_MASS)*np.hypot(qm*cm, MUON_MASS)
                             - scalar*(qp/pp)*(qm/pm)))
        u = (altered-LO)*1000 - .5
        k = np.floor(u).astype(int)
        valid = (k>=0) & (k<N-1)
        cells = group[valid].astype(int)*N + k[valid]
        frac = u[valid]-k[valid]
        weights = wt[valid].astype(float)
        if want_variance:
            weights = weights**2
        for idx, w in ((cells, 1-frac), (cells+1,frac)):
            hist += np.bincount(idx, weights=weights*w, minlength=hist.size).reshape(hist.shape)
    # Smooth the simulated density on a scale much smaller than the peak.
    h = gaussian_filter1d(hist, 2., axis=-1)
    return h.reshape(NGROUPS, N//5, 5).sum(axis=-1)


def profile(data, signal, variance, groups, window=(9.2,9.72), degree=1):
    select = (CENTERS >= window[0]) & (CENTERS < window[1])
    obs = data[groups][:, select]
    shape = signal[groups][:, select]
    var = variance[groups][:, select]
    x = (CENTERS[select]-window[0])/(window[1]-window[0])
    design = np.stack([shape / shape.sum(axis=1)[:, None],
                       *[np.broadcast_to(x**i, shape.shape) for i in range(degree+1)]], axis=-1)
    sigma2 = np.maximum(obs, 1.)
    for _ in range(3):
        atw = design.swapaxes(1,2) / sigma2[:,None,:]
        amp = np.linalg.solve(atw @ design, (atw @ obs[:,:,None]))[:,:,0]
        pred = np.einsum("gni,gi->gn", design, amp)
        sigma2 = np.maximum(pred, 1.) + var * (amp[:,:1]/shape.sum(axis=1)[:,None])**2
    return (pred-obs)/np.sqrt(sigma2)


def measure(data, mc, out, initial=None):
    zero = np.zeros(len(NAMES))
    train, test = (mc[mc[:,10]==fold] for fold in [0,1])
    peak = (CENTERS>9.3) & (CENTERS<9.6)
    groups = np.flatnonzero(data[0][:,peak].sum(axis=1) >= 750)
    start = zero if initial is None else np.asarray(initial) / STEPS
    # Hold the MC counting weights fixed while measuring the line shape. This
    # prevents a fit from improving its Pearson statistic through the MC variance.
    variance = model_hist(train, zero, True)
    @lru_cache(maxsize=40)
    def shape(pars):
        return model_hist(train, np.asarray(pars))
    def run(start_point, window=(9.2,9.72), degree=1):
        def residual(pars):
            return profile(data[0],shape(tuple(pars)),variance,groups,window,degree).ravel()
        def jacobian(pars):
            # The exact CIC event histogram is continuous; a small absolute
            # displacement resolves its local slope even for a zero coefficient.
            steps = .01*np.eye(len(pars))
            def column(step):
                return (residual(pars+step)-residual(pars-step))/.02
            with ThreadPoolExecutor(max_workers=3) as pool:
                return np.stack(list(pool.map(column,steps)),axis=1)
        opt = least_squares(residual, start_point, jac=jacobian, x_scale="jac",
                            bounds=(-8.,8.), ftol=1e-9, xtol=1e-5)
        if not opt.success or np.any(opt.active_mask):
            raise RuntimeError(f"Track calibration minimization failed: {opt.message}")
        print("Exact mass fit",window,degree,opt.nfev,opt.cost,opt.optimality,opt.x,flush=True)
        return opt
    optimum = run(start)
    fitted = optimum.x
    alt_window = run(fitted,(9.24,9.68)).x - fitted
    alt_bkg = run(fitted,degree=2).x - fitted
    covariance = np.linalg.inv(optimum.jac.T @ optimum.jac)
    total = covariance + np.outer(alt_window,alt_window) + np.outer(alt_bkg,alt_bkg)
    checks = []
    for fold, events in enumerate([train, test]):
        before, after = (model_hist(events,c) for c in (zero,fitted))
        before_var, after_var = (model_hist(events,c,True) for c in (zero,fitted))
        checks.append(dict(events=int(np.sum(data[fold][groups][:,(CENTERS>=9.2)&(CENTERS<9.72)])),
                           baseline=float(np.sum(profile(data[fold],before,before_var,groups)**2)),
                           corrected=float(np.sum(profile(data[fold],after,after_var,groups)**2)),
                           observations=int(len(groups)*104), fitted_amplitudes=int(3*len(groups)),
                           fitted_track_parameters=0 if fold else len(fitted)))
    result=dict(eta_edges=ETA, names=NAMES, values=(fitted*STEPS).tolist(),
                covariance=(total*np.outer(STEPS,STEPS)).tolist(),
                data_and_template_stat_covariance=(covariance*np.outer(STEPS,STEPS)).tolist(),
                window_shift=(alt_window*STEPS).tolist(), continuum_shift=(alt_bkg*STEPS).tolist(),
                groups=groups.tolist(), quality="Muon_highPurity, both selected legs",
                model="pT' = (1 + scale[i] + q*curvature[i]*pT/20 + scale_pt_slope*(pT-12)/20) "
                      "* (genPt + (1+resolution[i])*(pT-genPt)). Reco pT in GeV, i from abs(eta).",
                scope="High-purity matched Υ(1S) standard Kalman tracks in the selected dimuon sample. "
                      "Event classes are fixed at the original selection. Independent hash fold 1 validates fold 0.",
                statistic="Profiled Pearson residual sum with data and weighted MC counting variance. "
                          "Each topology has a free signal normalization and linear continuum.",
                optimizer=dict(message=optimum.message, evaluations=optimum.nfev,
                               optimality=optimum.optimality), validation=checks)
    out.write_text(json.dumps(result,indent=2,allow_nan=False)+"\n")
    print(checks, flush=True)


def main():
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("action", choices=["collect","fit"])
    p.add_argument("directory", type=Path)
    p.add_argument("--start-from", type=Path, help="Optional initial track-response parameters")
    args = p.parse_args()
    cache = args.directory/"track_fit_inputs.npz"
    if args.action == "collect":
        data, mc = read_inputs(args.directory)
        np.savez(cache, data=data, mc=mc)
    else:
        with np.load(cache) as f:
            initial=json.loads(args.start_from.read_text())["values"] if args.start_from else None
            measure(f["data"],f["mc"],args.directory/"kalman_track_response.json",initial)


if __name__ == "__main__":
    main()
