"""Replay the full-sample BB-full profile at one ABCD minimum on a CPU compute node.

The saved fit contains the physical parameters, not the implicit beta factors.
Read only the full logk in chunks and call the same Rabbit profile as the fit.
"""

import argparse
import io
import json
from pathlib import Path
from types import SimpleNamespace

import h5py
import numpy as np
import tensorflow as tf
from rabbit import io_tools
from rabbit.bbstat.bbstat import BinByBinStat
from wums import ioutils

from fold_probe import SHAPE, fake_scale, location, small

TYPES = {"bbfull": "normal-multiplicative", "bbgamma": "gamma", "bbwarm": "normal-multiplicative"}


def predict(f, names, params, nominal):
    # Fitter._compute_yields_noBBB_batched, symmetric dense log-normal case.
    systs = f["hsysts"].asstr()[:]
    ns = len(systs)
    np.testing.assert_array_equal(names[-ns:], systs)
    theta = params[-ns:]
    logk = f["hlogk"]
    assert tuple(logk.attrs["original_shape"]) == (*nominal.shape, ns)
    width = nominal.shape[1] * ns
    pred = np.empty_like(nominal)
    for lo in range(0, len(pred), 192):
        hi = min(lo + 192, len(pred))
        exponent = logk[lo*width:hi*width].reshape(-1, ns) @ theta
        pred[lo:hi] = nominal[lo:hi] * np.exp(exponent.reshape(hi - lo, -1))
    pred[:, 0] *= fake_scale(names[:-ns], params[:-ns])
    return pred, theta


def diagnose(base, study, tag, variant, snapshot=False):
    path = base / "inputs" / f"WMass_eta_pt_charge_relIso_mt_{tag}" / "WMass.hdf5"
    fit = study / variant / tag / "fitresults.hdf5"
    if (fit.parent / "postfit" / fit.name).is_file():
        fit = fit.parent / "postfit" / fit.name
    if snapshot:
        assert tag == "post_abcd_inflated"
        # The pre-veto fit with the same constraint supplies the model options.
        source = "bbfull" if variant == "bbwarm" else variant
        settings = study / source / "pre_abcd_inflated" / "fitresults.hdf5"
        fit = fit.with_name("fitresults_snapshot.hdf5")
    else:
        settings = fit
    with h5py.File(settings) as out, h5py.File(path) as f:
        result, meta = io_tools.get_fitresult(out, meta=True)
        args = SimpleNamespace(**meta["meta_info"]["args"])
        assert (snapshot or path.samefile(args.filename)) and result["postfit_profile"]
        assert args.paramModel == [["SmoothExtendedABCDIsoMT", "Fake", "ch0"]]
        assert args.toys == [0] and args.unblind == [".*"]
        assert not (args.chisqFit or args.covarianceFit or args.noBinByBinStat)
        assert args.binByBinStatMode == "full"
        assert args.mcStatDebias == ("kfold" if tag.endswith("debiased") else "none")
        config = ioutils.pickle_load_h5py(f["meta"])
        assert config["symmetric_tensor"] and config["systematic_type"] == "log_normal"
        axes = config["channel_info"]["ch0"]["axes"]
        assert "_".join(a.name for a in axes) == "eta_pt_charge_relIso_mt"
        assert tuple(a.size for a in axes) == SHAPE
        procs = f["hprocs"].asstr()[:]
        assert procs[0] == "Fake"
        nominal, w, w2, obs = (small(f, k) for k in ("hnorm", "hsumw", "hsumw2", "hdata_obs"))
        assert nominal.shape == w.shape == w2.shape == (np.prod(SHAPE), len(procs))
        assert obs.shape == (len(nominal),)
        if snapshot:
            # Read once. Rabbit can replace this file before the replay ends.
            saved = fit.read_bytes()
            with h5py.File(io.BytesIO(saved)) as snap:
                names, values = snap["parms"].asstr()[:], snap["x"][:]
                snap_loss = float(snap.attrs["loss"])
                iteration = int(snap.attrs["iteration"])
            archive = study / "diagnostics" / "snapshots" / variant / f"{tag}_{iteration}.hdf5"
            archive.parent.mkdir(parents=True, exist_ok=True)
            if not archive.exists():
                with archive.open("xb") as stream:
                    stream.write(saved)
            assert archive.read_bytes() == saved
            fit = archive
        else:
            params = result["parms"].get()
            names, values = np.array(params.axes["parms"]), params.values()
        pred, theta = predict(f, names, values, nominal)
        data = SimpleNamespace(nbins=len(obs), nbinsmasked=0, betavar=None,
                               sumw=tf.constant(w), sumw2=tf.constant(w2), dtype=tf.as_dtype(obs.dtype))
        bb = BinByBinStat(data, args, chisqFit=False, covarianceFit=False, data_cov_inv=None)
        assert bb.binByBinStatType == TYPES[variant]
        mu, profiled, beta = bb.profile_and_apply(
            tf.constant(pred.sum(1)), tf.constant(pred), obs, None, np.log(np.where(obs > 0, obs, 1)),
            profile=True, compute_norm=True, full=False)
        beta_penalty = float(bb.lbeta(beta))
        beta, mu, profiled = beta.numpy(), mu.numpy(), profiled.numpy()
        active, k = ~bb.betamask.numpy(), bb.kstat.numpy()
        pull = (beta - 1) * np.sqrt(k)
        delta = profiled - pred
        finite = np.isfinite(beta) & np.isfinite(profiled) & np.isfinite(pull)

        def summarize(mask):
            sel = mask & active & finite
            return dict(n_cells=mask.sum(), n_active=(mask & active).sum(),
                        n_masked=(mask & ~active).sum(), n_nonfinite=(mask & ~finite).sum(),
                        n_nonpositive=(sel & (beta <= 0)).sum(), n_negative=(sel & (beta < 0)).sum(),
                        min_beta=beta[sel].min() if sel.any() else None,
                        max_beta=beta[sel].max() if sel.any() else None,
                        max_abs_pull=np.abs(pull[sel]).max() if sel.any() else None,
                        max_abs_delta_yield=np.abs(delta[sel]).max() if sel.any() else None,
                        negative_yield=profiled[mask & finite & (profiled < 0)].sum())

        all_cells = np.ones_like(active)
        summary = dict(tag=tag, fit=str(fit), tensor=str(path), variant=variant,
                       bb_type=bb.binByBinStatType, **summarize(all_cells),
                       upsilon_pulls={n: v for n, v in zip(names, values) if n.startswith("CMS_Upsilon")},
                       min_bin_yield=mu.min() if np.isfinite(mu).all() else None,
                       nonpositive_bins=(mu <= 0).sum(), nonfinite_bins=(~np.isfinite(mu)).sum(),
                       by_process={p: summarize(np.broadcast_to(np.arange(len(procs)) == j, active.shape))
                                   for j, p in enumerate(procs)}, extrema={})
        if (not finite.all() or not np.isfinite(mu).all() or np.any(mu <= 0)
                or not np.isfinite(beta_penalty)):
            return summary
        # Profile stationarity in units of the constraint width. Gamma uses
        # an iterative Newton solve, so also check this on the actual output.
        prior_score = pull / beta if variant == "bbgamma" else pull
        score = (1 - obs / mu)[:, None] * pred / np.sqrt(k) + prior_score
        summary["max_abs_profile_score"] = np.abs(score[active]).max()
        for key, metric in (("min_beta", -beta), ("max_beta", beta),
                            ("max_abs_pull", np.abs(pull)), ("max_abs_delta_yield", np.abs(delta))):
            b, j = np.unravel_index(np.where(active, metric, -np.inf).argmax(), active.shape)
            summary["extrema"][key] = dict(**location(b), process=procs[j], kstat=k[b, j],
                beta=beta[b, j], pull=pull[b, j], before=pred[b, j], after=profiled[b, j],
                delta_yield=delta[b, j], total_profiled=mu[b], data=obs[b])

        # Validate against fit output without reading any folds. For kfold the
        # full-sample compensator is exactly what Rabbit removes from the GoF.
        reference = snap_loss if snapshot else float(result["nllvalreduced"])
        if snapshot:
            summary["iteration"] = iteration
        if args.mcStatDebias == "none":
            reference_name = "nllvalreduced"
            nll = (mu - obs - obs * np.log(mu / np.where(obs > 0, obs, 1))).sum()
            replay = nll + beta_penalty + 0.5 * np.dot(f["hconstraintweights"][:], theta**2)
        else:
            reference_name = "bb_compensator"
            reference -= 0.5 * result["mcstat_gof_q"]
            aux = f["auxiliary/initial_params_SmoothExtendedABCDIsoMT_Fake_ch0"]
            initial = aux["params"][:].astype(np.float32).astype(float)
            d = nominal[:, 1:].sum(1) + nominal[:, 0] * fake_scale(None, initial)
            v = d + np.where(active, pred**2 / k, 0).sum(1)
            replay = 0.5 * np.sum(d * (1 / (d + w2.sum(1)) - 1 / v))
        summary.update(validation=reference_name, replay_minus_reference=replay - reference)
        np.testing.assert_allclose(replay, reference, atol=1e-5, rtol=1e-10)
        return summary


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("original_base", type=Path)
    parser.add_argument("bbstudy", type=Path)
    parser.add_argument("tag", choices=[f"{s}_abcd_{t}" for s in ("pre", "post")
                                      for t in ("inflated", "debiased")])
    parser.add_argument("--variant", choices=TYPES, default="bbfull")
    parser.add_argument("--snapshot", action="store_true")
    args = parser.parse_args()
    diagnostics = args.bbstudy / "diagnostics"
    if args.variant != "bbfull":
        diagnostics /= args.variant
    report = diagnose(args.original_base, args.bbstudy, args.tag, args.variant, args.snapshot)
    suffix = f"_snapshot_{report['iteration']}" if args.snapshot else ""
    target = diagnostics / (args.tag + suffix + ".json")
    text = json.dumps(report, indent=2, allow_nan=False, default=lambda x: x.tolist())
    target.parent.mkdir(parents=True, exist_ok=True)
    with target.open("x") as stream:
        stream.write(text + "\n")
    print(target, {k: v for k, v in report.items() if not isinstance(v, dict)})
