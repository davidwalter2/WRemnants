"""Combine the two trigger selections' unfolded helicity cross sections by correlated GLS.

The influence step reconstructs each masked Rabbit fit's local per-bin and
auxiliary-measurement sensitivities. The combine step uses measured event
intersections and exactly additive truth bins. Run the subcommands in the
analysis environment, with the common DY/signal generator reference available.
"""

import argparse
import json
from pathlib import Path

import h5py
import numpy as np
from scipy import linalg, sparse, stats


def measured_jacobian(card, theta):
    """Physical expectation and its derivatives before profiling the per-bin MC nuisance."""
    from setup_upsilon_masked_rabbit import syst_rows
    from setup_upsilon_rabbit import array_from_card

    names = card["hsysts"].asstr()[:].tolist()
    procs = card["hprocs"].asstr()[:].tolist()
    obs = card["hdata_obs"][:]
    nom = array_from_card(card, "hnorm")[: len(obs)]
    variance = array_from_card(card, "hsumw2")[: len(obs)]
    t = 2 * theta
    alpha = np.clip(t * (t**2 * (3 * t**2 - 10) + 15) / 8, -1, 1)
    dalpha = np.where(abs(t) < 1, 15 / 4 * (t * t - 1) ** 2, 0.0)
    z = theta * alpha
    dz = alpha + theta * dalpha
    byproc = nom.copy()
    jac = np.zeros((len(obs), len(theta)))
    for rows, tensor in syst_rows(card, len(obs)):
        coeff = theta if tensor.ndim == 3 else np.r_[theta, z]
        byproc[rows] += tensor.reshape(*tensor.shape[:2], -1) @ coeff
        d = tensor.sum(axis=1)
        jac[rows] = d if tensor.ndim == 3 else d[:, 0] + d[:, 1] * dz
    resp = card["hmeasured_response"]
    for proc, src in resp.items():
        left = [names.index(n) for n in src["linear"].asstr()[:]]
        right = [names.index(n) for n in src["shape"].asstr()[:]]
        nr = len(right)
        for start in range(0, len(obs), 256):
            rows = slice(start, start + 256)
            mixed = src["derivatives"][rows]
            dleft = mixed @ np.r_[theta[right], z[right]]
            dright = np.einsum("bln,l->bn", mixed, theta[left])
            byproc[rows, procs.index(proc)] += dleft @ theta[left]
            jac[rows, left] += dleft
            jac[rows, right] += dright[:, :nr] + dright[:, nr:] * dz[right]
    lumi = names.index(resp.attrs["exposure_parameter"])
    logfactor = np.log(resp.attrs["exposure_up"])
    exposure = np.exp(logfactor * theta[lumi])
    byproc *= exposure
    jac *= exposure
    jac[:, lumi] += byproc.sum(axis=1) * logfactor
    return jac, byproc, nom, variance


def influence(args):
    from rabbit import io_tools
    from setup_upsilon_masked_rabbit import profile_detector_mc_stat

    with (
        h5py.File(args.fit / "upsilon_masked.hdf5") as card,
        h5py.File(args.fit / "fitresults_observed.hdf5") as fit,
        h5py.File(args.fit / "barrel_observed.hdf5") as saved,
    ):
        result, meta = io_tools.get_fitresult(fit, meta=True)
        p = result["parms"].get()
        names = card["hsysts"].asstr()[:].tolist()
        order = [list(p.axes[0]).index(n) for n in names]
        theta = p.values()[order]
        cov = result["cov"].get().values()[np.ix_(order, order)]
        pars = [names.index(n) for n in card["upsilon/names"].asstr()[:]]
        cross = saved["step_pb"][:].ravel()[:, None] * cov[pars]
        hcov = saved["helicity_covariance_pb2"][:]
        np.testing.assert_allclose(
            cross[:, pars] * saved["step_pb"][:].ravel(), hcov, rtol=1e-8, atol=1e-10
        )
        jac, pred, nom, var = measured_jacobian(card, theta)
        obs = saved["observed"][:]
        _, _, byproc = profile_detector_mc_stat(obs, nom, pred, var)
        np.testing.assert_allclose(byproc.T, saved["postfit_by_process"][:], rtol=1e-7, atol=1e-7)
        mean = pred.sum(axis=1)
        scale = np.where(var > 0, pred, 0).sum(axis=1) / np.where(var > 0, nom, 0).sum(axis=1)
        totalvar = mean + var.sum(axis=1) * scale**2
        if np.any(mean <= 0) or np.any(totalvar <= 0):
            raise ValueError("Nonpositive local Poisson or profiled per-bin variance")
        weights = card["hconstraintweights"][:]
        nuisance = weights > 0
        # Fisher implicit-function sensitivities to unit-normal external constraints
        # and to one event in each measured bin, in physical pb.
        syst = cross[:, nuisance] * np.sqrt(weights[nuisance])
        data = (cross @ jac.T) / totalvar
        self_cov = syst @ syst.T + (data * totalvar) @ data.T
        std = np.sqrt(hcov.diagonal())
        corr_resid = (self_cov - hcov) / np.outer(std, std)
        fisher_err = float(np.max(abs(corr_resid)))
        variance_ratio = self_cov.diagonal() / hcov.diagonal()
        mode = meta["meta_info"].get("args", {}).get("covMode", "unspecified")
        print(
            f"{args.fit}: covMode {mode}; Fisher/self-closure max standardized residual {fisher_err}, "
            f"diagonal ratio {variance_ratio.min()}–{variance_ratio.max()}",
            flush=True,
        )
        if mode != "fisher":
            raise ValueError(f"Expected a Fisher covariance, found {mode}")
        np.testing.assert_allclose(
            self_cov / np.outer(std, std), hcov / np.outer(std, std), atol=1e-7, rtol=5e-7
        )
        tmp = args.output.with_suffix(".part.hdf5")
        with h5py.File(tmp, "w") as f:
            f.attrs.update(
                fit=str(args.fit),
                covariance_mode=str(mode),
                fisher_closure=fisher_err,
                min_self_variance_ratio=variance_ratio.min(),
                max_self_variance_ratio=variance_ratio.max(),
            )
            for k in (
                "helicity_pb",
                "reference_pb",
                "helicity_covariance_pb2",
                "gen_pt_edges",
                "gen_absy_edges",
                "states",
                "observed",
            ):
                saved.copy(k, f)
            for key, val in dict(
                mean=mean,
                bb_scale=scale,
                mc_sumw2=var.sum(axis=1),
                yield_response=data,
                prior_response=syst,
                nuisance_names=np.asarray(np.asarray(names)[nuisance], dtype="S"),
            ).items():
                f[key] = val
        tmp.replace(args.output)


def bin_design(edges, target, shape):
    if not set(edges).issubset(target):
        raise ValueError("Reporting bins must align with all source boundaries")
    fine = np.arange(len(target) - 1)
    idx = np.searchsorted(target, edges)
    integrate = (idx[:-1, None] <= fine) & (fine < idx[1:, None])
    return np.kron(np.eye(shape[0]), np.kron(integrate, np.eye(shape[2] * shape[3])))


def reference_model(args, pt, y):
    from compare_singlemu_lepton_pt import dy_moments
    from export_upsilon_reweighting import reference

    inventory = json.loads(args.inventory.read_text())
    native, dy = dy_moments(inventory)
    ix = np.abs(native[:, None] - pt[None, :-1]).argmin(axis=0)
    np.testing.assert_allclose(native[ix], pt[:-1], atol=1e-10, rtol=0)
    rates = np.zeros((4, len(pt) - 1, len(y) - 1, 4))
    rates[-1] = np.add.reduceat(dy[..., :4], ix, axis=0)
    for i, state in enumerate(("Y1S", "Y2S", "Y3S")):
        xsec = next(r["fit_xsec_pb"] for r in inventory["shards"] if r["process"] == state)
        rates[i, ..., 0], _, _ = reference(args.reference, i + 1, pt, y, 4, xsec)
        rates[i, ..., 1] = rates[i, ..., 0] * 2 / 3
    return rates


def fit_gls(A, z, V):
    std = np.sqrt(V.diagonal())
    corr = V / np.outer(std, std)
    L = linalg.cholesky(corr, lower=True)
    whitening = linalg.solve_triangular(L, np.diag(1 / std), lower=True)
    X = whitening @ A
    scale = np.linalg.norm(X, axis=0)
    if np.any(scale == 0):
        raise ValueError("Unmeasured output bin")
    Q, R = linalg.qr(X / scale, mode="economic")
    singular = linalg.svdvals(R)
    if singular.min() < np.finfo(float).eps * singular.max() * max(A.shape):
        raise ValueError("Rank-deficient common-bin response")
    W = (linalg.solve_triangular(R, Q.T) / scale[:, None]) @ whitening
    closure = float(np.max(abs(W @ A - np.eye(A.shape[1]))))
    np.testing.assert_allclose(W @ A, np.eye(A.shape[1]), rtol=1e-8, atol=2e-8)
    h = W @ z
    invR = linalg.solve_triangular(R, np.eye(len(R))) / scale[:, None]
    cov = invR @ invR.T
    np.testing.assert_allclose(W @ V @ W.T, cov, rtol=1e-7, atol=1e-10)
    resid = z - A @ h
    chisq = float(np.sum((whitening @ resid) ** 2))
    dof = A.shape[0] - A.shape[1]
    return (
        h,
        cov,
        W,
        dict(
            rank=A.shape[1],
            n_observables=A.shape[0],
            dof=dof,
            chi2=chisq,
            p_value=float(stats.chi2.sf(chisq, dof)),
            max_abs_identity_residual=closure,
            condition_scaled_design=float(singular.max() / singular.min()),
            min_joint_correlation_eigenvalue=float(
                linalg.eigvalsh(corr, subset_by_index=(0, 0))[0]
            ),
        ),
    )


def overlap_cross(fm, fs, overlap, mc):
    dm, ds = fm["yield_response"][:], fs["yield_response"][:]
    size = (dm.shape[1], ds.shape[1])
    for fit, key in [(fm, "muonia_data"), (fs, "singlemu_data")]:
        np.testing.assert_equal(fit["observed"][:], overlap[key][:])

    def scaled(f):
        obs = f["observed"][:]
        return np.sqrt(
            np.divide(f["mean"][:], obs, out=np.zeros_like(obs, dtype=float), where=obs > 0)
        )

    def matrix(f, key):
        return sparse.csr_matrix(
            (f[key][:], (f["muonia_bin"][:], f["singlemu_bin"][:])), shape=size
        )

    shared_count = matrix(overlap, "count")
    pieces = {"data": ((dm * scaled(fm)) @ shared_count) @ (ds * scaled(fs)).T}
    nm = fm["nuisance_names"].asstr()[:].tolist()
    ns = fs["nuisance_names"].asstr()[:].tolist()
    common = sorted(set(nm) & set(ns))
    pieces["systematic"] = (
        fm["prior_response"][:][:, [nm.index(k) for k in common]]
        @ fs["prior_response"][:][:, [ns.index(k) for k in common]].T
    )
    xm, xs = dm * fm["bb_scale"][:], ds * fs["bb_scale"][:]
    pieces["mc"] = (xm @ matrix(mc, "sum_weight_product")) @ xs.T
    return pieces, common, int(shared_count.sum())


def consistency(z, V, pm, ps, states, source_shape):
    # The independent measurement residuals are one difference of integrated
    # helicity per state/rapidity/component in every matched common interval.
    transform = np.concatenate((pm, -ps), axis=1)
    diff = transform @ z
    vc = transform @ V @ transform.T
    std = np.sqrt(vc.diagonal())
    residual = diff / std
    iv = np.argmax(abs(residual))
    si, pi, yi, hi = np.unravel_index(iv, source_shape)
    by_state = {}
    for si1, state in enumerate(states):
        sub = np.arange(len(diff)).reshape(source_shape)[si1].ravel()
        chi = float(diff[sub] @ linalg.solve(vc[np.ix_(sub, sub)], diff[sub], assume_a="pos"))
        by_state[state] = dict(chi2=chi, dof=len(sub), p_value=float(stats.chi2.sf(chi, len(sub))))
    checks = []
    vleft = V[: pm.shape[1], : pm.shape[1]]
    vright = V[pm.shape[1] :, pm.shape[1] :]
    mu = pm @ z[: pm.shape[1]]
    sm = ps @ z[pm.shape[1] :]
    ul = np.arange(len(diff)).reshape(source_shape)[..., 0].ravel()
    errors_mu = np.sqrt(np.diag(pm @ vleft @ pm.T))
    errors_sm = np.sqrt(np.diag(ps @ vright @ ps.T))
    for ix in ul:
        state, pt, y, _ = np.unravel_index(ix, source_shape)
        checks.append(
            dict(
                state=states[state],
                common_pt_index=int(pt),
                rapidity_index=int(y),
                muonia_pb=float(mu[ix]),
                muonia_err_pb=float(errors_mu[ix]),
                singlemu_pb=float(sm[ix]),
                singlemu_err_pb=float(errors_sm[ix]),
                difference_pb=float(diff[ix]),
                difference_err_pb=float(std[ix]),
                pull=float(residual[ix]),
            )
        )
    total = float(diff @ linalg.solve(vc, diff, assume_a="pos"))
    return dict(
        by_state=by_state,
        chi2=total,
        sigmaUL_common_bins=checks,
        largest_marginal_pull=dict(
            state=states[si],
            common_pt_index=int(pi),
            rapidity_index=int(yi),
            component=["sigmaUL", "sigma0", "sigma1", "sigma2"][hi],
            pull=float(residual[iv]),
            difference_pb=float(diff[iv]),
            error_pb=float(std[iv]),
        ),
    )


def combine(args):
    from export_upsilon_covariance import coefficient_covariance, ratios

    with (
        h5py.File(args.muonia) as fm,
        h5py.File(args.singlemu) as fs,
        h5py.File(args.overlap) as fo,
        h5py.File(args.mc_overlap) as fc,
    ):
        edges = [f["gen_pt_edges"][:] for f in (fm, fs)]
        target = np.union1d(*edges)
        shared_edges = np.intersect1d(*edges)
        cut = args.singlemu_min
        if cut not in shared_edges:
            raise ValueError("The single-muon lower boundary must also be measured by MuOnia")
        shared_edges = shared_edges[shared_edges >= cut]
        states = fm["states"].asstr()[:].tolist()
        y = fm["gen_absy_edges"][:]
        np.testing.assert_equal(y, fs["gen_absy_edges"][:])
        np.testing.assert_equal(states, fs["states"].asstr()[:].tolist())
        central = [f["helicity_pb"][:] for f in (fm, fs)]
        designs = [bin_design(e, target, h.shape) for e, h in zip(edges, central)]
        ids = [np.arange(h.size).reshape(h.shape) for h in central]
        ids = [ids[0].ravel(), ids[1][:, edges[1][:-1] >= cut].ravel()]
        A = np.concatenate([d[i] for d, i in zip(designs, ids)])
        z = np.concatenate([h.ravel()[i] for h, i in zip(central, ids)])
        native_cov = [f["helicity_covariance_pb2"][:][np.ix_(i, i)] for f, i in zip((fm, fs), ids)]
        pieces, common, count = overlap_cross(fm, fs, fo, fc)
        pieces = {k: v[np.ix_(*ids)] for k, v in pieces.items()}
        cross = sum(pieces.values())
        V = np.block([[native_cov[0], cross], [cross.T, native_cov[1]]])
        h, cov, W, report = fit_gls(A, z, V)
        h = h.reshape(len(states), len(target) - 1, len(y) - 1, 4)
        # Sum measured bins to common edges for signed, mutually correlated comparisons.
        project = []
        for e, info, i in zip(edges, central, ids):
            full = np.unique(np.r_[e[e < cut], shared_edges])
            mat = bin_design(full, e, info.shape)
            project.append(
                mat.reshape(len(states), len(full) - 1, len(y) - 1, 4, -1)[
                    :, full[:-1] >= cut
                ].reshape(-1, mat.shape[-1])[:, i]
            )
        report["compatibility"] = consistency(
            z, V, *project, states, (len(states), len(shared_edges) - 1, len(y) - 1, 4)
        )
        np.testing.assert_allclose(report["compatibility"]["chi2"], report["chi2"], rtol=1e-10)
        with h5py.File(args.reference_model) as ref:
            np.testing.assert_equal(ref["gen_pt_edges"][:], target)
            np.testing.assert_equal(ref["gen_absy_edges"][:], y)
            pre = ref["helicity_pb"][:]
        report["effect_of_omitting_shared_MC"] = {}
        covariance_without_mc = V.copy()
        nmu = native_cov[0].shape[0]
        covariance_without_mc[:nmu, nmu:] -= pieces["mc"]
        covariance_without_mc[nmu:, :nmu] -= pieces["mc"].T
        h0, cov0, _, test = fit_gls(A, z, covariance_without_mc)
        report["effect_of_omitting_shared_MC"].update(
            chi2=test["chi2"],
            max_abs_shift_in_combined_sigma=float(
                np.max(abs(h.ravel() - h0) / np.sqrt(cov.diagonal()))
            ),
            max_fractional_error_change=float(
                np.max(abs(np.sqrt(cov0.diagonal() / cov.diagonal()) - 1))
            ),
        )

        aligned_pre = (designs[1] @ pre.ravel()).reshape(central[1].shape)
        np.testing.assert_allclose(aligned_pre, fs["reference_pb"][:], rtol=2e-8, atol=1e-7)
        mu_pre = fm["reference_pb"][:]
        model_ratio = (designs[0] @ pre.ravel()).reshape(mu_pre.shape)[..., 0] / mu_pre[..., 0]
        report.update(
            common_pt_edges=[float(v) if np.isfinite(v) else None for v in shared_edges],
            reporting_pt_edges=[float(v) if np.isfinite(v) else None for v in target],
            rapidity_edges=y.tolist(),
            states=states,
            shared_data_events=count,
            common_gaussian_constraints=common,
            singlemu_min_pt_GeV=cut,
            singlemu_model_over_native_muonia_model_range_sigmaUL={
                s: [float(v.min()), float(v.max())] for s, v in zip(states, model_ratio)
            },
            cross_source_max_abs_correlation={
                k: float(
                    np.max(
                        abs(v)
                        / np.sqrt(np.outer(native_cov[0].diagonal(), native_cov[1].diagonal()))
                    )
                )
                for k, v in pieces.items()
            },
            sources={
                n: {k: v.item() if isinstance(v, np.generic) else v for k, v in f.attrs.items()}
                for n, f in [("muonia", fm), ("singlemu", fs)]
            },
            model="Single-muon unconditional native quarkonium MC, unpolarized and literature normalized; DY production PDF, high-pT scales (10–50 GeV), and vacuum polarization.",
            shared_MC_intersection_metadata={
                k: v.item() if isinstance(v, np.generic) else v
                for k, v in fc.attrs.items()
                if isinstance(v, (str, int, float, np.integer, np.floating))
            },
            estimator="Postfit generalized least squares of integrated physical helicity rates. Exact common-bin sums, Gaussian linear propagation for coefficients. Statistical cross-covariance uses local fit influences with shared-event empirical correlations and matched MC event-weight products. Identical Gaussian auxiliary nuisances are fully shared.",
        )
        tmp = args.output.with_suffix(".part.hdf5")
        with h5py.File(tmp, "w") as f:
            f["gen_pt_edges"] = target
            f["gen_absy_edges"] = y
            f["resonances"] = np.array(states, dtype="S")
            f.attrs.update(
                order="resonance, pT, |Y|, component",
                propagation=report["estimator"],
                model=report["model"],
                dy_gen_mass_edges_GeV=np.array([8.0, 12.0]),
            )
            for name, components, units, ref, post, c in [
                ("helicity", ["sigmaUL", "sigma0", "sigma1", "sigma2"], ["pb"] * 4, pre, h, cov),
                (
                    "coefficients",
                    ["sigmaUL", "A0", "A1", "A2"],
                    ["pb", "1", "1", "1"],
                    ratios(pre),
                    ratios(h),
                    coefficient_covariance(h, cov),
                ),
            ]:
                g = f.create_group(name)
                for k, val in dict(
                    components=np.array(components, dtype="S"),
                    units=np.array(units, dtype="S"),
                    prefit=ref,
                    postfit=post,
                    covariance=c,
                    correlation=c / np.sqrt(np.outer(c.diagonal(), c.diagonal())),
                ).items():
                    g[k] = val
            g = f.create_group("combination")
            g["weights"] = W
            g["design"] = A
            g["observations"] = z
            g["native_covariance"] = V
            for k, val in pieces.items():
                g["cross_covariance_" + k] = val
            g["muonia_indices"] = ids[0]
            g["singlemu_indices"] = ids[1]
        tmp.replace(args.output)
        args.summary.write_text(json.dumps(report, indent=2, allow_nan=False) + "\n")
        print(
            json.dumps(
                {k: report[k] for k in ("rank", "dof", "chi2", "p_value", "compatibility")},
                indent=2,
            )
        )


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    sub = parser.add_subparsers(dest="stage", required=True)
    one = sub.add_parser("influence")
    one.add_argument("fit", type=Path)
    one.add_argument("output", type=Path)
    ref = sub.add_parser("reference")
    for key in ["muonia", "singlemu", "inventory", "reference", "output"]:
        ref.add_argument("--" + key, type=Path, required=True)
    both = sub.add_parser("combine")
    for key in [
        "muonia",
        "singlemu",
        "overlap",
        "mc-overlap",
        "reference-model",
        "output",
        "summary",
    ]:
        both.add_argument("--" + key, type=Path, required=True)
    both.add_argument("--singlemu-min", type=float, default=32.0)
    args = parser.parse_args()
    if args.stage == "influence":
        influence(args)
    elif args.stage == "reference":
        with h5py.File(args.muonia) as fm, h5py.File(args.singlemu) as fs:
            pt = np.union1d(fm["gen_pt_edges"][:], fs["gen_pt_edges"][:])
            y = fm["gen_absy_edges"][:]
            np.testing.assert_array_equal(y, fs["gen_absy_edges"][:])
        rates = reference_model(args, pt, y)
        tmp = args.output.with_suffix(".part.hdf5")
        with h5py.File(tmp, "w") as out:
            out["helicity_pb"] = rates
            out["gen_pt_edges"] = pt
            out["gen_absy_edges"] = y
        tmp.replace(args.output)
    else:
        combine(args)
