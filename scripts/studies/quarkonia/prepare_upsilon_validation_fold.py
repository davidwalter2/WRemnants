"""Build the observed-fold response for a joint unfolding independent of scale training."""

import argparse
import os
from pathlib import Path

import h5py
import numpy as np

from build_upsilon_barrel import sample_chunks
from calibrate_upsilon_mass_response import event_hash
from wremnants.upsilon_quantiles import AngularMap
from wremnants.upsilon_samples import LUMINOSITY_FB


def counts(data_dir, angular_map):
    lookup = AngularMap.load(angular_map)
    nr = len(lookup.cells) * lookup.n_costheta_bins * lookup.n_phi_bins
    result = np.zeros((2, nr), dtype=np.int64)
    cols = ("cat", "pt", "y", "mass", "costheta", "phi")
    for a, _ in sample_chunks(data_dir, "data", ["run", "luminosityBlock"], lookup):
        cell, polar, azimuth = lookup.indices(*(a[k] for k in cols))
        if np.any(cell < 0):
            raise ValueError("Selected data outside the detector grid")
        reco = (cell * lookup.n_costheta_bins + polar) * lookup.n_phi_bins + azimuth
        fold = event_hash(a["event"], a["run"], a["luminosityBlock"]) % 2
        result += np.bincount(fold.astype(int) * nr + reco, minlength=2*nr).reshape(2, nr)
    return result


def make_response(source, out, fold_counts):
    out.mkdir(parents=True, exist_ok=True)
    filename = out / "barrel_response.hdf5"
    tmp = filename.with_suffix(".tmp.hdf5")
    with h5py.File(source) as src:
        np.testing.assert_array_equal(fold_counts.sum(axis=0), src["data"][:])
        full_lumi = float(src.attrs.get("luminosity_pb_inverse", 1000 * LUMINOSITY_FB))
        with h5py.File(tmp, "w") as dest:
            dest.attrs.update(src.attrs)
            dest.attrs["luminosity_pb_inverse"] = 0.5 * full_lumi
            dest.attrs["data_fold"] = "low bit 1 of event_hash(event, run, luminosityBlock)"
            dest["data"] = fold_counts[1]
            # The same simulated events enter at half the exposure. The card builder
            # converts pb and pb^2 to event yields and variances using L and L^2.
            for key in src:
                if key != "data":
                    dest[key] = h5py.ExternalLink(os.path.relpath(source.resolve(), out.resolve()), "/" + key)
    tmp.replace(filename)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("source", type=Path, help="Full-exposure barrel_response.hdf5")
    parser.add_argument("out", type=Path, help="Output fit directory")
    parser.add_argument("--fold-counts", required=True, type=Path)
    parser.add_argument("--data-dir", type=Path, default=Path(".upsilon_kalman"))
    parser.add_argument("--angular-map", type=Path, default=Path(".upsilon_barrel/highpt_125/angular_map.hdf5"))
    args = parser.parse_args()
    if not args.fold_counts.exists():
        hist = counts(args.data_dir, args.angular_map)
        args.fold_counts.parent.mkdir(parents=True, exist_ok=True)
        with args.fold_counts.open("xb") as output:
            np.save(output, hist, allow_pickle=False)
    make_response(args.source, args.out, np.load(args.fold_counts, allow_pickle=False))
