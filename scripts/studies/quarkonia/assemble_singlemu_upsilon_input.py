"""Assemble data and fixed backgrounds with the four-process single-muon response."""

import argparse
import hashlib
import json
from pathlib import Path

import h5py
import awkward as ak
import numpy as np
import uproot

from singlemu_upsilon_binning import DetectorGrid
from wremnants.upsilon_prefiring import muon_map_weight_names


KINEMATICS = ("ptll", "absYll", "mll", "cosThetaStarll", "phiStarll")
MEASURED = ("Y1S", "Y2S", "Y3S", "DY")
FIXED = ("Top", "Diboson", "Wmunu", "Wtaunu", "Ztautau", "PhotonInducedGG", "PhotonInducedQG", "Charmonium")
PREFIRE = {"singleMuPrefire": muon_map_weight_names(),
           "singleMuEcalPrefire": ["ecalL1PrefireDown", "ecalL1PrefireUp"]}


def fill_fixed(grid, shards):
    data = np.zeros(grid.nreco, np.int64)
    rates = np.zeros((len(FIXED), grid.nreco))
    variances = np.zeros_like(rates)
    deltas = {proc: {name: np.zeros(grid.nreco) for names in PREFIRE.values() for name in names} for proc in FIXED}
    seen = set()
    for shard in shards:
        proc = shard["process"]
        if proc in MEASURED:
            continue
        is_data = shard["is_data"]
        seen.add("data" if is_data else proc)
        cols = list(KINEMATICS)
        if not is_data:
            ip = FIXED.index(proc)
            cols += ["nominal_weight", *PREFIRE]
        with uproot.open(shard["path"], handler=uproot.source.file.MemmapSource) as src:
            for chunk in src["Events"].iterate(cols, step_size="50 MB", library="ak", how=dict):
                a = {key: ak.to_numpy(values) for key, values in chunk.items()}
                idx = grid.indices(*(a[k] for k in KINEMATICS))
                keep = idx >= 0
                if not np.all(keep):
                    raise ValueError(f"Skim event outside detector grid in {shard['path']}")
                idx = idx[keep]
                if is_data:
                    data += np.bincount(idx, minlength=grid.nreco)
                    continue
                w = a["nominal_weight"][keep].astype(float) * shard["pb_per_weight"]
                rates[ip] += np.bincount(idx, w, minlength=grid.nreco)
                variances[ip] += np.bincount(idx, w*w, minlength=grid.nreco)
                if not len(w):
                    continue
                for column, names in PREFIRE.items():
                    ratios = np.asarray(a[column][keep], dtype=float)
                    if ratios.shape != (len(w), len(names)) or not np.isfinite(ratios).all():
                        raise ValueError(f"Invalid {column} in {shard['path']}")
                    for j, name in enumerate(names):
                        deltas[proc][name] += np.bincount(idx, w*(ratios[:, j]-1.), minlength=grid.nreco)
    if seen != {*FIXED, "data"}:
        raise ValueError(f"Incomplete data and fixed background inventory: {seen}")
    return data, rates, variances, deltas


def assemble(inventory, map_path, model_path, destination):
    metadata = json.loads(inventory.read_text())
    if not metadata["complete"]:
        raise ValueError("The observed fit requires the full frozen inventory")
    shards = metadata["shards"]
    if not shards or len({s["path"] for s in shards}) != len(shards):
        raise ValueError("Empty or duplicated event inventory")
    grid = DetectorGrid.read(map_path)
    lumi = metadata["lumi_fb"] * 1000
    if not (lumi > 0 and np.isfinite(lumi)):
        raise ValueError("Missing integrated luminosity")
    destination.parent.mkdir(parents=True, exist_ok=True)
    tmp = destination.with_suffix(".part.hdf5")
    with h5py.File(model_path) as model:
        for attr, path in (("map_sha256", map_path), ("inventory_sha256", inventory)):
            if model.attrs[attr] != hashlib.sha256(path.read_bytes()).hexdigest():
                raise ValueError(f"Different {attr} on modeled and fixed samples")
        measured = tuple(json.loads(model.attrs["processes"]))
        if measured != (*MEASURED, "DYFeedIn", "UpsilonFeedIn"):
            raise ValueError(f"Unexpected response process order {measured}")
        np.testing.assert_array_equal(model["gen_pt_edges"][:], grid.gen_pt_edges)
        np.testing.assert_array_equal(model["gen_absy_edges"][:], grid.abs_y_edges)
        data, rates, variances, deltas = fill_fixed(grid, shards)
        with h5py.File(tmp, "w") as out:
            for key in model:
                if key not in ("nominal_pb", "sumw2_pb2"):
                    model.copy(key, out)
            out.attrs.update(model.attrs)
            cap = float(metadata.get("lepton_pt_max_GeV", 60))
            out.attrs.update(processes=json.dumps(measured + FIXED), luminosity_pb_inverse=lumi,
                             lepton_pt_max_GeV=cap,
                             n_phi_bins=grid.nphi, n_costheta_bins=grid.cos_cuts.shape[-1]+1, phi_origin_rad=0.,
                             phi_binning="merged_fixed_abs_phi_over_pi",
                             detector_channel_names=json.dumps({"1": "singleMuon"}),
                             detector_selection=f"2016 post-VFP mz_dilepton, isolated single-muon trigger, "
                                                f"26 < tag pT < {cap:g} GeV, 3 < probe pT < {cap:g} GeV")
            out["data"] = data
            for key, values in (("detector_cells", grid.cells), ("detector_cell_offsets", grid.cell_offsets),
                                ("abs_phi_edges_over_pi", grid.phi_edges), ("reco_pt_edges", grid.reco_pt_edges),
                                ("reco_mass_edges", grid.mass_edges)):
                if key in out:
                    np.testing.assert_array_equal(out[key][:], values)
                else:
                    out[key] = values
            if "reference_ul_pb" not in out:
                out["reference_ul_pb"] = out["reference_helicity_pb"][..., 0]
            for key, fixed in (("nominal_pb", rates), ("sumw2_pb2", variances)):
                full = np.concatenate([model[key][:], fixed])
                if full.shape != (len(measured + FIXED), grid.nreco) or not np.isfinite(full).all():
                    raise ValueError(f"Invalid shape or values in {key}")
                out.create_dataset(key, data=full, compression="lzf")
            group = out.require_group("detector_systematics_pb")
            for proc, variations in deltas.items():
                g = group.create_group(proc)
                for name, delta in variations.items():
                    g.create_dataset(name, data=delta, compression="lzf")
            if not data.sum() or np.any(out["nominal_pb"][:].sum(axis=0) <= 0):
                raise ValueError("Empty observed sample or nonpositive total predicted cell")
            with h5py.File(map_path) as trained:
                np.testing.assert_allclose(out["nominal_pb"][:].sum(axis=0)*lumi,
                                           trained["leaves"][:, -2], rtol=2e-8, atol=1e-8)
                np.testing.assert_allclose(out["sumw2_pb2"][:].sum(axis=0)*lumi**2,
                                           trained["leaves"][:, -1], rtol=2e-8, atol=1e-8)
    tmp.replace(destination)
    print(f"{data.sum()} observed events in {grid.nreco} detector bins. Wrote {destination}")


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    for key in ("inventory", "map", "model", "destination"):
        parser.add_argument(key, type=Path)
    args = parser.parse_args()
    assemble(args.inventory, args.map, args.model, args.destination)
