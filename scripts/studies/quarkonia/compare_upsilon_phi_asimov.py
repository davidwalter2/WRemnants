"""Compare masked-channel Asimov errors for four and six physical azimuth bands."""

import argparse
import csv
from pathlib import Path

import h5py
import numpy as np
from rabbit import io_tools

from compare_upsilon_folded import expected_covariance
from export_upsilon_covariance import STATES, coefficient_covariance


def load_fit(directory, ncos, nphi):
    with h5py.File(directory / "barrel_response.hdf5") as model:
        for key, size in (("n_costheta_bins", ncos), ("n_phi_bins", nphi)):
            if model.attrs.get(key, model.attrs.get("nquantiles")) != size:
                raise ValueError(f"{key} mismatch for {directory}")
        phi_edges = model["abs_phi_edges_over_pi"][:]
        expected_edges = [0, 0.25, 0.5, 0.75, 1] if nphi == 4 else [0, 0.25, 0.375, 0.5, 0.625, 0.75, 1]
        np.testing.assert_array_equal(phi_edges, expected_edges)
        gen_pt = model["gen_pt_edges"][:]
        reference = model["reference_ul_pb"][:][..., None] * [1, 2 / 3, 0, 0]
        gen_y = model["gen_absy_edges"][:] if reference.ndim == 4 else None
        analytic = expected_covariance(
            model["response_per_pb"][:], model["nominal_pb"][:].sum(axis=0), model["sumw2_pb2"][:].sum(axis=0)
        )
        detector_bins = model["response_per_pb"].shape[-1]
        map_hash = model.attrs["map_sha256"]
    with h5py.File(directory / "fitresults_asimov.hdf5") as f:
        result, metadata = io_tools.get_fitresult(f, "nominalAsimov", meta=True)
        saved_map = metadata["meta_info_input"]["meta_info"]["detector_angular_binning"]
        if saved_map["map_sha256"] != map_hash:
            raise ValueError(f"Wrong angular map in {directory} Asimov fit")
        mapping = result["mappings"]["CompositeMapping"]
        if list(mapping["channels"]) != [f"Select {s}_masked" for s in STATES]:
            raise ValueError(f"Unexpected channel order for {directory}")
        values = []
        for ch in mapping["channels"].values():
            h = ch["hist_postfit_inclusive"].get()
            np.testing.assert_array_equal(h.axes[0].edges, gen_pt)
            if gen_y is not None:
                np.testing.assert_array_equal(h.axes.name, ("ptVGen", "absYVGen", "helicitySig"))
                np.testing.assert_array_equal(h.axes[1].edges, gen_y)
            np.testing.assert_array_equal(h.axes[-1].edges, [-1, 0, 1, 2, 3])
            values.append(h.values())
        values = np.stack(values)
        np.testing.assert_allclose(values, reference, rtol=1e-8, atol=1e-9)
        if int(result["ndfsat"]) != detector_bins - reference.size:
            raise ValueError(f"Masked channels entered likelihood in {directory}")
        native = mapping["hist_postfit_inclusive_cov"].get().values()
        np.linalg.cholesky(native)
        sigma = np.sqrt(native.diagonal())
        fisher_check = np.max(np.abs(analytic - native) / np.outer(sigma, sigma))
        np.testing.assert_allclose(fisher_check, 0, atol=1e-8)
        covariances = dict(helicity=native, coefficients=coefficient_covariance(values, native))
        return gen_pt, reference, covariances, float(result["edmval"]), fisher_check


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("barrel", type=Path)
    parser.add_argument("out", type=Path)
    parser.add_argument("--ncos", type=int, nargs="+", default=[4, 6, 8], choices=(4, 6, 8))
    args = parser.parse_args()
    args.out.mkdir(parents=True, exist_ok=True)
    prepared = {}
    for ncos in args.ncos:
        old = "phi_folded" if ncos == 4 else f"phi_folded_c{ncos}"
        prepared[ncos] = {}
        for nphi, directory in ((4, old), (6, f"phi_split_c{ncos}")):
            prepared[ncos][nphi] = directory, load_fit(args.barrel / directory, ncos, nphi)
    fields = ["ncos", "state", "pt_low_GeV", "pt_high_GeV", "basis", "component", "error_phi4",
              "error_phi6", "error_ratio", "rho_UL_phi4", "rho_UL_phi6"]
    with h5py.File(args.out / "asimov_covariances.hdf5", "w") as f, (args.out / "asimov_precision.csv").open("w", newline="") as c:
        f.attrs["order"] = "resonance, gen_pt, component; component varies fastest"
        f.attrs["covariance"] = "Nominal Asimov with profiled nominal MC statistics and fixed DY/feed-in"
        f["states"] = np.asarray(STATES, dtype="S")
        f["components_helicity"] = np.asarray(["UL", "H0", "H1", "H2"], dtype="S")
        f["components_coefficients"] = np.asarray(["UL", "A0", "A1", "A2"], dtype="S")
        writer = csv.writer(c)
        writer.writerow(fields)
        for ncos, layouts in prepared.items():
            fits = {}
            for nphi, (directory, result) in layouts.items():
                edges, values, covariances, edm, discrepancy = result
                if "gen_pt_edges" in f:
                    np.testing.assert_array_equal(edges, f["gen_pt_edges"])
                    np.testing.assert_allclose(values, f["reference_helicity_pb"])
                else:
                    f["gen_pt_edges"] = edges
                    f["reference_helicity_pb"] = values
                group = f.create_group(f"cos{ncos}_phi{nphi}")
                group.attrs.update(edm=edm, fisher_crosscheck=discrepancy, input_directory=directory)
                fits[nphi] = {}
                for basis, cov in covariances.items():
                    g = group.create_group(basis)
                    sig = np.sqrt(cov.diagonal())
                    corr = cov / np.outer(sig, sig)
                    g["covariance"] = cov
                    g["correlation"] = corr
                    idx = np.arange(sig.size).reshape(values.shape)
                    fits[nphi][basis] = (sig.reshape(values.shape), corr[idx[..., :1], idx])
            for basis, (sig4, rho4) in fits[4].items():
                sig6, rho6 = fits[6][basis]
                for s, pt, hel in np.ndindex(values.shape):
                    i = (s, pt, hel)
                    writer.writerow([ncos, STATES[s], edges[pt], edges[pt + 1], basis, ["UL", "0", "1", "2"][hel],
                                     sig4[i], sig6[i], sig6[i] / sig4[i], rho4[i], rho6[i]])


if __name__ == "__main__":
    main()
