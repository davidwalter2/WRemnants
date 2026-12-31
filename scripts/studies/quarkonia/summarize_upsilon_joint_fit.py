"""Summarize the combined observed barrel and highPT fit and check spin positivity."""
import argparse
import json
from pathlib import Path

import h5py
import numpy as np

from diagnose_upsilon_barrel import density_matrices


def summarize(directory):
    validated = json.loads((directory / "masked_observed.json").read_text())["tests"]["observed"]
    with h5py.File(directory / "barrel_observed.hdf5") as f:
        h = f["helicity_pb"][:]
        cov = f["helicity_covariance_pb2"][:]
        pt, y = f["gen_pt_edges"][:], f["gen_absy_edges"][:]
        category = f["detector_cells"][:, 0]
        if h.shape != (3, len(pt)-1, len(y)-1, 4) or len(f["observed"]) % len(category):
            raise ValueError("Inconsistent generator or detector axes")
        category = np.repeat(category, len(f["observed"])//len(category))
        spectra = {key: f[key][:] for key in ("observed", "prefit", "postfit", "deviance")}
    np.testing.assert_array_equal(np.unique(category), [1, 2])
    channels = {}
    for index, label in ((1, "barrel"), (2, "highPT")):
        rows = category == index
        channels[label] = {"bins": int(rows.sum()), **{key: float(v[rows].sum()) for key,v in spectra.items()}}
    constraint=validated.get("nuisance_constraint_deviance",0.)
    np.testing.assert_allclose(sum(c["deviance"] for c in channels.values())+constraint, validated["deviance"])
    np.testing.assert_equal(len(category)-h.size, validated["ndof"])

    # For a symmetric spin matrix, the derivative of a simple eigenvalue
    # with normalized eigenvector v is v.T d(rho) v.
    spin = density_matrices(h.reshape(-1,4))
    eigenvalues, vectors = np.linalg.eigh(spin)
    np.testing.assert_allclose(spin.trace(axis1=1,axis2=2), h[...,0].ravel())
    deriv = density_matrices(np.eye(4))
    invalid = []
    for i in np.flatnonzero(eigenvalues[:, 0] < 0):
        s, b, r = np.unravel_index(i, h.shape[:-1])
        vec = vectors[i, :, 0]
        gradient = np.einsum("a,kab,b->k", vec, deriv, vec)
        block = slice(4*i,4*i+4)
        uncertainty = np.sqrt(gradient @ cov[block, block] @ gradient)
        entry=dict(resonance=f"Y{s+1}S", gen_pt_low=pt[b],
                            gen_pt_high=pt[b+1] if np.isfinite(pt[b+1]) else None,
                            gen_absY_low=y[r], gen_absY_high=y[r+1], sigmaUL_pb=h[s,b,r,0],
                            eigenvalue_pb=eigenvalues[i,0], linearized_postfit_error_pb=uncertainty)
        if not validated.get("n_profiled_nuisances"):
            entry["linearized_stat_error_pb"]=uncertainty
        invalid.append(entry)
    return dict(measured_channels=channels, n_parameters=h.size, deviance=validated["deviance"],
                n_profiled_nuisances=validated.get("n_profiled_nuisances",0),
                nuisance_constraint_deviance=constraint,
                ndof=validated["ndof"], edm=validated["edm"], min_reco_prediction=validated["min_reco_mean"],
                generator_cells=len(spin), negative_rates=int((h[...,0]<0).sum()),
                nonphysical_spin_cells=invalid)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("directory", type=Path)
    directory = parser.parse_args().directory
    (directory / "combined_observed_diagnostics.json").write_text(
        json.dumps(summarize(directory), indent=2, allow_nan=False) + "\n"
    )
