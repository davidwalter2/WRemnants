"""Measure the shared data count in every MuOnia × SingleMuon reconstructed bin."""

import argparse
import json
from pathlib import Path

import h5py
import numpy as np
import uproot

from singlemu_upsilon_binning import DetectorGrid, RECO_COLUMNS
from wremnants.upsilon_quantiles import AngularMap


IDENTITY = ("run", "luminosityBlock", "event")
MUONIA_COLUMNS = ("cat", "pt", "y", "mass", "costheta", "phi")
KEY_DTYPE = np.dtype([("run", "u4"), ("luminosityBlock", "u4"), ("event", "u8")])


def selected_events(paths, columns, indices, nbins):
    ids, bins = [], []
    counts = np.zeros(nbins, dtype=np.int64)
    for path in paths:
        with uproot.open(path, handler=uproot.source.file.MemmapSource) as src:
            for chunk in src["Events"].iterate([*IDENTITY, *columns], step_size="12 MB", library="np"):
                index = indices(*(chunk[k] for k in columns))
                valid = index >= 0
                index = index[valid].astype(np.int32)
                counts += np.bincount(index, minlength=nbins)
                key = np.empty(len(index), dtype=KEY_DTYPE)
                for field in IDENTITY:
                    key[field] = chunk[field][valid]
                ids.append(key)
                bins.append(index)
    ids, bins = np.concatenate(ids), np.concatenate(bins)
    order = np.argsort(ids)
    ids, bins = ids[order], bins[order]
    if np.any(ids[:-1] == ids[1:]):
        raise ValueError("A selected event appears more than once in an input sample")
    return ids, bins, counts


def main(args):
    mu_map = AngularMap.load(args.muonia_grid)
    sm_map = DetectorGrid.read(args.singlemu / "grid.hdf5")
    inventory = json.loads((args.singlemu / "inventory.json").read_text())
    if not inventory["complete"]:
        raise ValueError("Require a complete SingleMuon inventory")
    sm_data = [entry["path"] for entry in inventory["shards"] if entry["is_data"]]
    with h5py.File(args.muonia_fit / "barrel_response.hdf5") as f:
        mu_observed = f["data"][:]
    with h5py.File(args.singlemu / "fit/barrel_response.hdf5") as f:
        sm_observed = f["data"][:]

    def muonia_indices(*kinematics):
        cell, theta, phi = mu_map.indices(*kinematics)
        return np.where(cell >= 0, (cell * mu_map.n_costheta_bins + theta) * mu_map.n_phi_bins + phi, -1)

    mu_ids, mu_bins, mu_counts = selected_events(
        sorted(args.muonia_data.glob("data_*.root")), MUONIA_COLUMNS, muonia_indices, len(mu_observed)
    )
    sm_ids, sm_bins, sm_counts = selected_events(sm_data, RECO_COLUMNS, sm_map.indices, len(sm_observed))
    np.testing.assert_array_equal(mu_counts, mu_observed)
    np.testing.assert_array_equal(sm_counts, sm_observed)
    # Since each event contributes one entry in each fit, the shared-event counts
    # estimate the cross-Poisson covariance. Store only nonzero detector-bin pairs.
    position = np.searchsorted(mu_ids, sm_ids)
    shared = (position < len(mu_ids)) & (mu_ids[np.minimum(position, len(mu_ids)-1)] == sm_ids)
    shared_mu, shared_sm = mu_bins[position[shared]], sm_bins[shared]
    pair, count = np.unique(shared_mu.astype(np.int64) * len(sm_counts) + shared_sm, return_counts=True)
    mu_index, sm_index = np.divmod(pair, len(sm_counts))
    args.output.parent.mkdir(parents=True, exist_ok=True)
    with h5py.File(args.output, "w") as f:
        for key, arr in (("muonia_bin", mu_index), ("singlemu_bin", sm_index), ("count", count),
                         ("muonia_data", mu_counts), ("singlemu_data", sm_counts)):
            f.create_dataset(key, data=arr, compression="gzip")
        f.attrs["muonia_fit"] = str(args.muonia_fit.resolve())
        f.attrs["muonia_grid"] = str(args.muonia_grid.resolve())
        f.attrs["muonia_skims"] = str(args.muonia_data.resolve())
        f.attrs["singlemu_fit"] = str((args.singlemu / "fit").resolve())
    print(f"MuOnia {len(mu_ids):,}, SingleMuon {len(sm_ids):,}, overlap {shared.sum():,} in {len(pair):,} bin pairs")
    mcat = mu_map.cells[mu_index // (mu_map.n_costheta_bins * mu_map.n_phi_bins), 0]
    for cat in (1, 2):
        print(f"MuOnia category {cat}: {count[mcat == cat].sum():,} shared events")


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("output", type=Path)
    parser.add_argument("--muonia-fit", type=Path, default=Path(".upsilon_barrel/kalman_calibrated"))
    parser.add_argument("--muonia-grid", type=Path, default=Path(".upsilon_barrel/highpt_125/angular_map.hdf5"))
    parser.add_argument("--muonia-data", type=Path, default=Path(".upsilon_kalman"))
    parser.add_argument("--singlemu", type=Path, default=Path(".upsilon_singlemu_pt200"))
    main(parser.parse_args())
