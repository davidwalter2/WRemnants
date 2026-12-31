"""Check a W pre-FSR UL, 0, 4 unfolding histmaker file without modifying it.

Run after sourcing setup.sh:
    python scripts/tests/check_w_helicity_unfolding.py path/to/mw_with_mu_eta_pt.hdf5

All yield comparisons use histograms from the same sample, so they also work
with --noScaleToData. The three signed response contributions share events.
Only their yields, not their separate sums of squared weights, add to nominal.
"""

import argparse

import h5py
import hist
import numpy as np

from wremnants.utilities import common
from wums import ioutils


TRUTH = ("ptVGen", "absYVGen", "qVGen", "helicitySig")
RESPONSE = "nominal_prefsr_yieldsUnfolding"


def check_axes(h, name):
    names = tuple(a for a in h.axes.name if a in TRUTH)
    if set(names) != set(TRUTH):
        raise ValueError(f"{name} has truth axes {names}, expected {TRUTH}")
    for key, edges in (
        ("ptVGen", [0, 6, 12, 20, 28, 44, np.inf]),
        ("absYVGen", [0, 0.5, 1.5, 2.5, np.inf]),
        ("qVGen", [-2, 0, 2]),
    ):
        np.testing.assert_array_equal(h.axes[key].edges, edges, err_msg=f"{name} {key}")
    helicity = h.axes["helicitySig"]
    if not isinstance(helicity, hist.axis.IntCategory) or list(helicity) != [-1, 0, 4]:
        raise ValueError(f"{name} has unexpected helicity labels {helicity}")
    for key in TRUTH:
        axis = h.axes[key]
        if axis.traits.underflow or axis.traits.overflow:
            raise ValueError(f"{name} has unexpected flow bins on {key}")


def check_empty(h, name, axis, index):
    # Slice the underlying arrays to avoid copying the detector response.
    position = h.axes.name.index(axis)
    arrays = [h.values(flow=True)]
    if h.storage_type == hist.storage.Weight:
        arrays.append(h.variances(flow=True))
    for values in arrays:
        if np.moveaxis(values, position, 0)[index].any():
            raise ValueError(f"{name} has entries in forbidden {axis} bin {index}")


def check_close(actual, expected, label):
    np.testing.assert_allclose(
        actual, expected, rtol=1e-9, atol=1e-10, equal_nan=False, err_msg=label
    )


def check_sample(output, charge):
    def read(key):
        h = common.sum_mc_stat_folds(output[key].get())
        if not np.isfinite(h.values(flow=True)).all():
            raise ValueError(f"{key} has non-finite yields")
        return h

    nominal = read("nominal")
    response = read(RESPONSE)
    truth = read("prefsr")
    full = read("prefsr_full")
    gen = read("gen")
    for name, h in ((RESPONSE, response), ("prefsr", truth), ("prefsr_full", full)):
        check_axes(h, name)
        check_empty(h, name, "qVGen", h.axes["qVGen"].index(-charge))

    if set(truth.axes.name) != {"count", *TRUTH} or truth.axes != full.axes:
        raise ValueError(f"Unexpected pre-FSR axes {truth.axes.name} or {full.axes.name}")
    check_close(truth.values(), full.values(), "prefsr differs from prefsr_full")
    ul_hist = full[{"helicitySig": hist.loc(-1)}]
    ul = ul_hist.values().sum()
    check_close(ul, gen.values(flow=True).sum(), "UL differs from inclusive gen")
    if ul_hist.storage_type == gen.storage_type == hist.storage.Weight:
        check_close(
            ul_hist.variances().sum(),
            gen.variances(flow=True).sum(),
            "UL sum of squared weights differs from inclusive gen",
        )
    if ul == 0 or not nominal.values(flow=True).any():
        raise ValueError("Empty signal or inclusive generator histogram")

    if not isinstance(response.axes["acceptance"], hist.axis.Boolean):
        raise ValueError("Expected a Boolean acceptance axis")
    check_empty(response, RESPONSE, "acceptance", 0)
    for name, h in ((RESPONSE, response), ("prefsr", truth)):
        by_component = np.moveaxis(h.values(), h.axes.name.index("helicitySig"), 0)
        for label, values in zip(h.axes["helicitySig"], by_component):
            if not values.any():
                raise ValueError(f"{name} has an empty helicity component {label}")
    summed = (*TRUTH, "acceptance")
    if tuple(a for a in response.axes if a.name not in summed) != tuple(nominal.axes):
        raise ValueError("The detector axes of the response and nominal differ")
    positions = tuple(response.axes.name.index(a) for a in summed)
    reco = response.values(flow=True).sum(axis=positions)
    check_close(reco, nominal.values(flow=True), "Response does not close to nominal")

    # Only materialize a few small truth-level systematics, never the full set.
    checked = 0
    for base in ("prefsr", "prefsr_full"):
        for suffix in ("massWeightW", "qcdScale", "pdfCT18Z"):
            key = f"{base}_{suffix}"
            if key in output:
                check_axes(read(key), key)
                checked += 1
    residual = np.max(np.abs(reco - nominal.values(flow=True)))
    return f"UL={ul:.9g}, max |reco - nominal|={residual:.3g}, {checked} theory checks"


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("input", help="W histmaker HDF5 file")
    args = parser.parse_args()
    found = False
    with h5py.File(args.input, "r") as source:
        for sample in source:
            if sample.startswith("Wplusmunu"):
                charge = 1
            elif sample.startswith("Wminusmunu"):
                charge = -1
            else:
                continue
            found = True
            try:
                result = check_sample(
                    ioutils.pickle_load_h5py(source[sample])["output"], charge
                )
            except (KeyError, ValueError, AssertionError) as exc:
                parser.error(f"{sample} failed: {exc}")
            print(f"{sample} passed, {result}")
    if not found:
        parser.error("No Wplusmunu or Wminusmunu samples found")


if __name__ == "__main__":
    main()
