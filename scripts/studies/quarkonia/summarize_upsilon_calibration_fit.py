"""Compare two observed Rabbit unfolding fits to the same detector bins."""

import argparse
import json
from pathlib import Path

import h5py
import numpy as np
from scipy.linalg import solve_triangular
from scipy.special import xlogy
from wums import ioutils


def project(cells, counts, columns):
    """Recompute the Poisson deviance after summing the fitted bins."""
    keys, group = np.unique(cells[:, columns], axis=0, return_inverse=True)
    data, pre, post = (np.bincount(group, weights=values) for values in counts)
    def deviance(prediction):
        return float(2 * (prediction - data + xlogy(data, data / prediction)).sum())
    return {
        "group_values": [[float(x) if np.isfinite(x) else None for x in row] for row in keys],
        "data": data.tolist(), "prefit": pre.tolist(), "postfit": post.tolist(),
        "prefit_poisson_deviance": deviance(pre), "postfit_poisson_deviance": deviance(post),
    }


def read_result(directory):
    with h5py.File(directory / "fitresults_observed.hdf5") as native:
        fit = ioutils.pickle_load_h5py(native["results"])
        parms = fit["parms"].get()
        order = list(parms.axes[0])
        covariance = fit["cov"].get().values()
        summary = dict(deviance=2 * float(fit["nllvalreduced"]), ndof=int(fit["ndfsat"]),
                       edm=float(fit["edmval"]), minimizer=fit["minimizer_status"])
    checks = json.loads((directory / "masked_observed.json").read_text())["tests"]["observed"]
    np.testing.assert_allclose(checks["deviance"], summary["deviance"])
    summary["constraint_deviance"] = checks["nuisance_constraint_deviance"]
    closure_file = directory / "masked_asimov.json"
    closure = json.loads(closure_file.read_text())["tests"] if closure_file.exists() else {}
    summary["asimov"] = {
        name: {key: result[key] for key in ("ndof", "deviance", "edm", "max_abs_injection_pull")}
        for name, result in closure.items()
    }
    with h5py.File(directory / "upsilon_masked.hdf5") as card:
        model = card["upsilon"]
        helicity_order = [order.index(n) for n in model["names"].asstr()[:]]
        steps = model["step_pb"][:].reshape(-1)
    with h5py.File(directory / "barrel_observed.hdf5") as diag:
        cells = diag["detector_cells"][:]
        observed = diag["observed"][:]
        n_angular = len(observed) // len(cells)
        counts = [diag[k][:].reshape(len(cells), n_angular).sum(axis=1)
                  for k in ("observed", "prefit", "postfit")]
        summary["projections"] = {
            name: project(cells, counts, cols) for name, cols in
            {"mass_bin": [5], "abs_y": [1, 2], "pt_GeV": [3, 4], "abs_y_mass_bin": [1, 2, 5]}.items()
        }
        summary["minimum_postfit_expectation"] = float(diag["postfit"][:].min())
        dev = diag["deviance"][:].reshape(len(cells), n_angular).sum(axis=1)
        np.testing.assert_allclose(dev.sum()+summary["constraint_deviance"], summary["deviance"], rtol=1e-8)
        labels = np.unique(cells[:, 1:3], axis=0)
        summary["detector_deviance_by_rapidity"] = [
            float(dev[(cells[:, 1:3] == region).all(axis=1)].sum()) for region in labels
        ]
        helicity = diag["helicity_pb"][:]
        h_cov = diag["helicity_covariance_pb2"][:]
        np.testing.assert_allclose(covariance[np.ix_(helicity_order, helicity_order)] *
                                   np.outer(steps, steps), h_cov, atol=1e-8, rtol=1e-7)
        states = list(diag["states"].asstr()[:])
        pt = diag["gen_pt_edges"][:]
        y = diag["gen_absy_edges"][:]
    return dict(summary=summary, cells=cells, observed=observed, order=order, pulls=checks["nuisance_pulls"],
                parameter_values=parms.values(), directory=directory,
                covariance=covariance, helicity_order=helicity_order, steps=steps, helicity=helicity,
                h_cov=h_cov, states=states, pt=pt, y=y)


def physical_observables(helicity, covariance):
    """Propagate the within-cell helicity covariance to sigma_UL and angular coefficients."""
    flat = helicity.reshape(-1, 4)
    if np.any(flat[:, 0] == 0):
        raise ValueError("Zero sigma_UL in a generator cell")
    values = flat.copy()
    values[:, 1:] /= flat[:, 0, None]
    jacobians = np.tile(np.eye(4), (len(flat), 1, 1))
    jacobians[:, 1:, 1:] /= flat[:, 0, None, None]
    jacobians[:, 1:, 0] = -values[:, 1:] / flat[:, 0, None]
    block = covariance.reshape(len(flat), 4, len(flat), 4)
    blocks = block[np.arange(len(flat)), :, np.arange(len(flat)), :]
    variances = np.einsum("bik,bkl,bil->bi", jacobians, blocks, jacobians)
    return values.reshape(helicity.shape), np.sqrt(np.maximum(variances, 0)).reshape(helicity.shape)


def deviance_at_parameters(card_path, values):
    """Evaluate the same gamma BB-lite profile as Rabbit at specified physics/nuisance coordinates."""
    from setup_upsilon_masked_rabbit import (
        adjust_measured_processes, array_from_card, profile_detector_mc_stat, syst_rows,
    )

    with h5py.File(card_path) as card:
        obs = card["hdata_obs"][:]
        prefit = array_from_card(card, "hnorm")[:len(obs)]
        variances = array_from_card(card, "hsumw2")[:len(obs)]
        yields = prefit.copy()
        theta = np.array([values.get(str(n), 0.) for n in card["hsysts"].asstr()[:]])
        x = 2 * theta
        interp = np.clip(x * (x**2 * (3*x**2 - 10) + 15) / 8, -1, 1)
        for rows, tensor in syst_rows(card, len(obs)):
            coeff = theta if tensor.ndim == 3 else np.concatenate((theta, theta*interp))
            yields[rows] += tensor.reshape(*tensor.shape[:2], -1) @ coeff
        adjust_measured_processes(card, yields, theta, coeff)
        penalty = np.dot(theta**2, card["hconstraintweights"][:])
    mu = yields.sum(axis=1)
    if np.any(mu <= 0):
        raise ValueError("Nonpositive detector expectation at requested coordinates")
    kstat, beta, by_process = profile_detector_mc_stat(obs, prefit, yields, variances)
    post = by_process.sum(axis=1)
    return float(2 * np.sum(post - obs + xlogy(obs, obs/post) + kstat*(beta - 1 - np.log(beta))) + penalty)


def compare(baseline, calibrated, evaluate_central=False):
    for key in ("cells", "observed", "states", "pt", "y"):
        np.testing.assert_array_equal(baseline[key], calibrated[key], err_msg=key)
    previous = set(baseline["order"])
    names = calibrated["order"]
    if not previous.issubset(names):
        raise ValueError("Expected the calibrated fit to retain existing fit coordinates")
    added = [name for name in names if name not in previous]
    i = [names.index(name) for name in added]
    cov = calibrated["covariance"]
    # Difference in Gaussian error with calibration profiled versus held fixed;
    # use the joint covariance including the constraints from this fit.
    hk = cov[np.ix_(calibrated["helicity_order"], i)] * calibrated["steps"][:, None]
    if added:
        standardized = solve_triangular(np.linalg.cholesky(cov[np.ix_(i, i)]), hk.T, lower=True)
        component = standardized.T @ standardized
    else:
        component = np.zeros_like(calibrated["h_cov"])
    old, err_old = physical_observables(baseline["helicity"], baseline["h_cov"])
    new, err_new = physical_observables(calibrated["helicity"], calibrated["h_cov"])
    _, err_cal = physical_observables(calibrated["helicity"], component)
    np.testing.assert_array_less(err_cal, err_new * (1 + 1e-9))
    result = {
        "baseline": baseline["summary"], "calibrated": calibrated["summary"],
        "calibration_nuisances": [p for p in calibrated["pulls"] if p["name"] in added],
        "generator_axes": {"state": calibrated["states"], "pt_edges_GeV": [
            float(x) if np.isfinite(x) else None for x in calibrated["pt"]],
            "abs_y_edges": calibrated["y"].tolist(), "component": ["sigmaUL_pb", "A0", "A1", "A2"]},
        "unfolded_baseline": old.tolist(), "unfolded_calibrated": new.tolist(),
        "baseline_errors": err_old.tolist(), "calibrated_errors": err_new.tolist(),
        "calibration_error_component": err_cal.tolist(),
        "change_in_baseline_errors": ((new - old) / err_old).tolist(),
    }
    if evaluate_central:
        card = calibrated["directory"] / "upsilon_masked.hdf5"
        previous = dict(zip(baseline["order"], baseline["parameter_values"]))
        central = deviance_at_parameters(card, previous)
        best = deviance_at_parameters(card, dict(zip(calibrated["order"], calibrated["parameter_values"])))
        np.testing.assert_allclose(best, calibrated["summary"]["deviance"], rtol=3e-8)
        result["calibrated"]["deviance_at_baseline_parameters_and_central_calibration"] = central
    return result


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("baseline", type=Path)
    parser.add_argument("calibrated", type=Path)
    parser.add_argument("output", type=Path)
    parser.add_argument("--evaluate-central", action="store_true",
                        help="Evaluate the calibrated central response at the old fit parameters")
    args = parser.parse_args()
    result = compare(read_result(args.baseline), read_result(args.calibrated), args.evaluate_central)
    args.output.write_text(json.dumps(result, indent=2, allow_nan=False) + "\n")
