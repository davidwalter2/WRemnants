"""Profile the MC factors at two fixed points in the post-veto inflated likelihood.

Keep the physical parameters fixed at each point. Compare the nominal calculation
to disabling the Quarkonia factors alone and to undoing the 1.26 MC scale.
"""
import argparse
import json
from pathlib import Path
from types import SimpleNamespace

import h5py
import numpy as np
import tensorflow as tf
from rabbit import io_tools
from rabbit.bbstat.bbstat import BinByBinStat

from bbfull_profile import TYPES, predict, small


def evaluate(base, study, variant, iteration):
    tag = "post_abcd_inflated"
    filename = f"WMass_eta_pt_charge_relIso_mt_{tag}/WMass.hdf5"
    snapshots = {"lite": base / "fits" / tag / "fitresults_snapshot.hdf5",
                 "excursion": study / "diagnostics/snapshots" / variant / f"{tag}_{iteration}.hdf5"}
    with h5py.File(study / variant / "pre_abcd_inflated/fitresults.hdf5") as out:
        _, meta = io_tools.get_fitresult(out, meta=True)
        args = SimpleNamespace(**meta["meta_info"]["args"])
    assert args.binByBinStatMode == "full" and args.binByBinStatType == TYPES[variant]
    assert not (args.binByBinStatDynamic or args.minBBKstat or args.noBinByBinStat)
    assert args.mcStatDebias == "none"
    records = {}
    with h5py.File(base / "inputs" / filename) as f:
        procs = list(f["hprocs"].asstr()[:])
        q = procs.index("Quarkonia")
        nominal, w, w2, obs = (small(f, k) for k in ("hnorm", "hsumw", "hsumw2", "hdata_obs"))
        masked = w2.copy()
        masked[:, q] = 0
        logobs = np.log(np.where(obs > 0, obs, 1))
        for label, path in snapshots.items():
            with h5py.File(path) as snap:
                names, values = snap["parms"].asstr()[:], snap["x"][:]
                target = float(snap.attrs["loss"]) if label == "excursion" else None
            pred, theta = predict(f, names, values, nominal)
            prior = 0.5 * np.dot(f["hconstraintweights"][:], theta**2)
            point = records[label] = dict(source=str(path), prior=prior,
                                          nominal_Y=nominal[:, q].sum(), before_Y=pred[:, q].sum(),
                                          before_fake=pred[:, 0].sum())
            for mode, variance in (("inflated", w2), ("fixed_Y", masked), ("unit_scale", w2 / 1.26**2)):
                data = SimpleNamespace(nbins=len(obs), nbinsmasked=0, betavar=None,
                                       sumw=tf.constant(w), sumw2=tf.constant(variance), dtype=tf.as_dtype(obs.dtype))
                bb = BinByBinStat(data, args, chisqFit=False, covarianceFit=False, data_cov_inv=None)
                mu, profiled, beta = bb.profile_and_apply(
                    tf.constant(pred.sum(1)), tf.constant(pred), obs, None, logobs,
                    profile=True, compute_norm=True, full=False)
                penalty = float(bb.lbeta(beta))
                beta, mu, profiled = beta.numpy(), mu.numpy(), profiled.numpy()
                assert (mu > 0).all() and np.isfinite(beta).all()
                if mode == "fixed_Y":
                    np.testing.assert_allclose(beta[:, q], 1)
                k, active = bb.kstat.numpy(), ~bb.betamask.numpy()
                score = (1 - obs / mu)[:, None] * pred / np.sqrt(k)
                score += (beta - 1) * np.sqrt(k) / (beta if variant == "bbgamma" else 1.)
                err = np.abs(score[active]).max()
                assert err < 1e-6, err
                data_loss = (mu - obs - obs * (np.log(mu) - logobs)).sum()
                loss = data_loss + penalty + prior
                if target is not None and mode == "inflated":
                    np.testing.assert_allclose(loss, target, atol=1e-5, rtol=1e-10)
                point[mode] = dict(loss=loss, data=data_loss, beta_penalty=penalty, score=err,
                                   after_Y=profiled[:, q].sum(), negative=int((beta < 0).sum()))
    for mode in ("inflated", "fixed_Y", "unit_scale"):
        print(variant, mode, "NLL(excursion) - NLL(lite coordinates)",
              records["excursion"][mode]["loss"] - records["lite"][mode]["loss"])
    return records


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("base", type=Path)
    parser.add_argument("study", type=Path)
    parser.add_argument("variant", choices=["bbfull", "bbgamma"])
    parser.add_argument("iteration", type=int)
    args = parser.parse_args()
    records = evaluate(args.base, args.study, args.variant, args.iteration)
    path = args.study / "diagnostics" / f"endpoints_{args.variant}_{args.iteration}.json"
    with path.open("x") as stream:
        json.dump(records, stream, indent=2, allow_nan=False)
