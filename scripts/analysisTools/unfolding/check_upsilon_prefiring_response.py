"""Check the muon-prefiring helicity response against selected ALCARECO events."""
import argparse
import json
from pathlib import Path
import sys

import h5py
import numpy as np

sys.path.insert(0, str(Path(__file__).resolve().parents[2] / "studies/quarkonia"))
from build_upsilon_barrel import AngularMap, PB_PER_GEN_WEIGHT, basis, sample_chunks
from wremnants.upsilon_prefiring import muon_map_weight_names


def check(args):
    with h5py.File(args.input / "barrel_response.hdf5") as corrected, h5py.File(args.baseline) as old:
        for key in ("gen_pt_edges", "gen_absy_edges", "data", "detector_cells",
                    "reference_ul_pb", "reference_ul_cov_pb2", "gen_moment_estimates_pb"):
            np.testing.assert_array_equal(old[key][:], corrected[key][:], err_msg=key)
        pt, y = corrected["gen_pt_edges"][:], corrected["gen_absy_edges"][:]
        with h5py.File(args.helicity) as post:
            np.testing.assert_array_equal(pt, post["gen_pt_edges"][:])
            np.testing.assert_array_equal(y, post["gen_absy_edges"][:])
            helicity = post["helicity_pb"][:]
        inclusive = corrected["reference_ul_pb"][:]
        weight_coefficients = helicity / inclusive[..., None]
        names = muon_map_weight_names()
        central = corrected["response_per_pb"][:]
        nr = central.shape[-1]
        fitted = helicity.reshape(3, -1)
        project = lambda response: np.einsum("si,sir->sr", fitted, response.reshape(3, -1, nr))
        nominal = project(central)
        predicted = np.stack([project(corrected["signal_prefiring_response_per_pb"][name][:])
                              for name in names])
        feed = corrected["nominal_pb"][-1]
        feed_shifts = np.stack([corrected["detector_systematics_pb/UpsilonFeedIn"][name][:]
                                for name in names])
        nominal_old, nominal_new = [np.asarray(h["nominal_pb"])[[0, 1, 2, 5]] for h in (old, corrected)]
        variance_new = corrected["sumw2_pb2"][:][[0, 1, 2, 5]]
    lookup = AngularMap.load(args.input / "angular_map.hdf5")
    unweighted = np.zeros_like(nominal_old)
    sumw2 = np.zeros_like(variance_new)
    actual = np.zeros((len(names) + 1, 4, nr))
    selected = 0
    for sample in PB_PER_GEN_WEIGHT:
        cols = ["prefireNom", "systWeights", "genpt", "geny", "gencostheta", "genphi"]
        for events, production in sample_chunks(args.skims, sample, cols, lookup):
            coords = [events[k] for k in ("cat", "pt", "y", "mass", "costheta", "phi")]
            cell, theta, phi = lookup.indices(*coords)
            reco = (cell * lookup.n_costheta_bins + theta) * lookup.n_phi_bins + phi
            gen_pt = np.searchsorted(pt, events["genpt"], side="right") - 1
            gen_y = np.searchsorted(y, abs(events["geny"]), side="right") - 1
            inside = (gen_pt >= 0) & (gen_pt < len(pt)-1) & (gen_y >= 0) & (gen_y < len(y)-1)
            proc = np.where(inside, events["state"] - 1, 3)
            idx = proc * nr + reco
            angle = basis(events["gencostheta"][inside], events["genphi"][inside])
            physics = production.copy()
            physics[inside] *= np.sum(angle * weight_coefficients[proc[inside],gen_pt[inside],gen_y[inside]], axis=1)
            central = events["prefireNom"]
            unweighted += np.bincount(idx, weights=production, minlength=4*nr).reshape(4,nr)
            sumw2 += np.bincount(idx, weights=(production*central)**2, minlength=4*nr).reshape(4,nr)
            varied = np.stack(events["systWeights"])
            selected += len(idx)
            for j, w in enumerate([central, *varied.T]):
                actual[j] += np.bincount(idx, weights=physics*w, minlength=4*nr).reshape(4,nr)
    np.testing.assert_allclose(nominal_old, unweighted, rtol=5e-10, atol=1e-13)
    np.testing.assert_allclose(variance_new, sumw2, rtol=5e-10, atol=1e-17)
    np.testing.assert_allclose(actual[0, :3], nominal, rtol=5e-10, atol=1e-13)
    np.testing.assert_allclose(actual[0, 3], feed, rtol=5e-10, atol=1e-13)
    delta = actual[1:] - actual[:1]
    np.testing.assert_allclose(delta[:, :3], predicted, rtol=5e-9, atol=1e-13)
    np.testing.assert_allclose(delta[:, 3], feed_shifts, rtol=5e-9, atol=1e-13)
    return dict(selected_matched_candidates=selected, tested_helicity_spectrum=str(args.helicity),
                bins=nr, endpoint_count=len(names), process_order=["Y1S","Y2S","Y3S","UpsilonFeedIn"],
                old_prefit_pb=nominal_old.sum(1).tolist(), corrected_prefit_pb=nominal_new.sum(1).tolist(),
                signal_max_endpoint_error_pb=float(abs(delta[:,:3]-predicted).max()),
                feedin_max_endpoint_error_pb=float(abs(delta[:,3]-feed_shifts).max()))


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("input", type=Path, help="Unrefined corrected signal response directory")
    p.add_argument("skims", type=Path)
    p.add_argument("baseline", type=Path, help="Unrefined response without prefiring")
    p.add_argument("helicity", type=Path, help="Measured helicities away from the isotropic reference")
    p.add_argument("--output", type=Path, required=True)
    args = p.parse_args()
    args.output.write_text(json.dumps(check(args), indent=2, allow_nan=False) + "\n")
