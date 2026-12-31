"""Check J/psi masked fits and report closure and spin-density diagnostics."""

import argparse
import warnings
from pathlib import Path

import h5py
import numpy as np

from rabbit import io_tools
from scripts.studies.quarkonia.masked_quarkonia import checked_array, spin_diagnostics


def check_masked(card, result, ref, step):
    model = card["jpsi"]
    names = list(model["names"].asstr()[:])
    if len(names) != ref.size or len(set(names)) != ref.size:
        raise ValueError("Expected one unique parameter per masked bin")
    p = result["parms"].get()
    labels = list(p.axes[0])
    order = [labels.index(n) for n in names]
    checked_array("fit parameters", p.values(), (len(labels),))
    expected = ref + step * p.values()[order].reshape(ref.shape)
    par_cov = result["cov"].get()
    if any(list(axis) != labels for axis in par_cov.axes):
        raise ValueError("Covariance axes disagree with fit parameters")
    cov = par_cov.values()[np.ix_(order, order)] * np.outer(step, step)
    checked_array("helicity covariance", cov, (ref.size, ref.size))
    np.testing.assert_allclose(cov, cov.T, rtol=2e-7, atol=1e-9)
    np.linalg.cholesky(cov)

    mapping = result["mappings"]["Select"]
    h = mapping["channels"]["JPsi_masked"]["hist_postfit_inclusive"].get()
    if h.axes.name != ("ptVGen", "absYVGen", "helicitySig"):
        raise ValueError(f"Unexpected masked histogram axes {h.axes.name}")
    edges = model["gen_pt_edges"][:]
    if np.isposinf(edges[-1]):
        edges[-1] = max(edges[-2] * 1.5, 100.0)
    np.testing.assert_equal(h.axes[0].edges, edges)
    np.testing.assert_equal(h.axes[1].edges, model["gen_absy_edges"][:])
    np.testing.assert_equal(h.axes[2].edges, [-1, 0, 1, 2, 3])
    values = checked_array("helicity fit", h.values(), ref.shape)
    variances = checked_array("helicity variances", h.variances(), ref.shape)
    np.testing.assert_allclose(values, expected, rtol=1e-8, atol=1e-9)
    np.testing.assert_allclose(variances, cov.diagonal().reshape(ref.shape), rtol=1e-7)
    written_cov = mapping["hist_postfit_inclusive_cov"].get().values()
    np.testing.assert_allclose(written_cov, cov, rtol=2e-7, atol=1e-9)

    # Count the actual free background parameters, including alternate axis choices.
    nfree = len(labels) - len(card["hsysts"]) + ref.size
    if result["ndfsat"] != len(card["hdata_obs"]) - nfree or result["ndfsat"] <= 0:
        raise ValueError("Fit degrees of freedom disagree with the card")
    return values, np.sqrt(variances)


def report_observed(values, ref):
    ul = values[..., 0]
    print(
        f"  H_UL range [{ul.min():.4f}, {ul.max():.4f}] pb, total {ul.sum():.2f} pb "
        f"(Pythia reference {ref[..., 0].sum():.2f} pb)"
    )
    print("  Spin diagnostics", spin_diagnostics(values))


def check_result(card, fit, ref, step, label=None, target=None):
    if label is None and "results" not in fit:
        raise ValueError("Missing observed result")
    result = io_tools.get_fitresult(fit, result=label)
    tag = label or "observed"
    edm = float(result["edmval"])
    dev = 2 * float(result["nllvalreduced"])
    if not 0 <= edm <= 1e-4 or not np.isfinite(dev):
        raise ValueError(f"{tag} invalid fit, EDM={edm}, deviance={dev}")
    status = result.get("minimizer_status")
    if status and not status["success"]:
        warnings.warn(
            f"{tag} minimizer status {status['status']} ({status['message']}). "
            f"Rabbit judges convergence by EDM, which passed at {edm:.3e}.",
            stacklevel=2,
        )
    values, errors = check_masked(card, result, ref, step)
    if target is not None:
        diff = np.abs(values - target)
        pull = np.max(diff / errors)
        print(
            f"[{tag}] EDM={edm:.3e} max|diff|={diff.max():.3e} pb max|pull|={pull:.3e}"
        )
        if not np.isfinite(pull) or pull > 0.01:
            raise ValueError(f"{tag} failed masked-bin closure with pull {pull}")
    else:
        # Check the measured spectrum against this card before reporting the fit.
        mappings = result["mappings"]
        data = mappings["Project jpsi absy mass"]["channels"]["jpsi"][
            "hist_data_obs"
        ].get()
        np.testing.assert_equal(data.axes["mass"].edges, card["jpsi/det_mass_edges"][:])
        pt_bins = len(card["jpsi/det_pt_edges"]) - 1
        expected = (
            card["hdata_obs"][:].reshape(pt_bins, *data.shape, -1).sum(axis=(0, 3))
        )
        np.testing.assert_allclose(data.values(), expected, equal_nan=False)
        ndf = int(result["ndfsat"])
        print(
            f"[observed] EDM={edm:.3e} deviance={dev:.1f} ndf={ndf} "
            f"dev/ndf={dev/ndf:.2f}"
        )
        report_observed(values, ref)
        p = result["parms"].get()
        labels = list(p.axes[0])
        priors = card["hconstraintweights"][:]
        pulls = {
            n: p.values()[labels.index(n)] * np.sqrt(w)
            for n, w in zip(card["hsysts"].asstr()[:], priors)
            if w > 0
        }
        for name, pull in sorted(pulls.items(), key=lambda pair: -abs(pair[1]))[:5]:
            print(f"  {name} pull {pull:+.2f} sigma")


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("directory", type=Path)
    parser.add_argument(
        "--postfix", default="", help="Fit tag without leading underscore"
    )
    parser.add_argument(
        "--skip-asimov", action="store_true", help="Check only the observed fit"
    )
    args = parser.parse_args()
    if "/" in args.postfix:
        parser.error("The fit postfix must not contain a slash")
    suffix = f"_{args.postfix}" if args.postfix else ""
    with h5py.File(args.directory / "jpsi_masked.hdf5") as card:
        model = card["jpsi"]
        if list(model["components"].asstr()[:]) != ["UL", "0", "1", "2"]:
            raise ValueError("Unexpected helicity order")
        shape = (len(model["gen_pt_edges"]) - 1, len(model["gen_absy_edges"]) - 1, 4)
        ref = checked_array("reference", model["reference_pb"][:], shape)
        step = checked_array("step", model["step_pb"][:], shape)
        if np.any(step <= 0):
            raise ValueError("Expected positive helicity parameter steps")
        if not args.skip_asimov:
            inj = checked_array("injection", model["injected_pb"][:], shape)
            with h5py.File(args.directory / f"fitresults_asimov{suffix}.hdf5") as fit:
                check_result(card, fit, ref, step, "nominalAsimov", ref)
                check_result(card, fit, ref, step, "injectedAsimov", inj)
        with h5py.File(args.directory / f"fitresults_observed{suffix}.hdf5") as fit:
            check_result(card, fit, ref, step)


if __name__ == "__main__":
    main()
