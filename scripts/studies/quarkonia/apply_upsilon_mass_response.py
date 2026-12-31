"""Apply a measured dimuon-mass response to Υ signal and its helicity derivatives.

Use the same frozen signal shards, fitted observables and angular map as the
source joint response. Complement the skims with run_upsilon_mass_sidebands.sh
for true inward migrations. Each accepted MC event contributes its original
weight, squared weight, and angular derivatives to its new measured bin.
"""

import argparse
import fcntl
import hashlib
import json
import shutil
from pathlib import Path

import h5py
import numpy as np
import uproot

from build_upsilon_barrel import basis, sample_chunks, signal_prefiring_metadata
from build_upsilon_quantiles import AngularMap, inputs
from wremnants.upsilon_samples import PB_PER_GEN_WEIGHT


STATES = ("Y1S", "Y2S", "Y3S")
PROCESSES = (*STATES, "UpsilonFeedIn")
CENTRAL = "central"


def directions(payload):
    central = np.asarray(payload["parameters"])
    covariance = np.asarray(payload["covariance"])
    if (central.shape[-1] != 2 or payload["parameter_order"] != ["fractional_shift", "width_ratio"]
            or covariance.shape != (central.size, central.size)
            or not np.isfinite(central).all() or not np.isfinite(covariance).all()):
        raise ValueError("Invalid mass-scale/width calibration")
    # Diagonalize the correlation matrix so the choice of fractional vs percent
    # units does not change the nuisance directions.
    std = np.sqrt(covariance.diagonal())
    eigenvalues, eigenvectors = np.linalg.eigh(covariance / np.outer(std, std))
    if eigenvalues.min() <= 0:
        raise ValueError("Non-positive covariance in the mass-response calibration")
    vectors = (std[:, None] * eigenvectors * np.sqrt(eigenvalues))[:, ::-1]
    np.testing.assert_allclose(vectors @ vectors.T, covariance, rtol=1e-9, atol=1e-18)
    endpoints = {CENTRAL: central}
    for i, vector in enumerate(vectors.T):
        for side, sign in (("Up", 1), ("Down", -1)):
            name = f"CMS_upsilonMassResponseEig{i+1:02}{side}"
            endpoints[name] = central + sign * vector.reshape(central.shape)
    endpoints = {name: np.broadcast_to(value, (len(STATES), *central.shape))
                 for name, value in endpoints.items()}
    for transfer in payload["resonance_transfer_directions"].values():
        state = transfer["state"]
        delta = np.asarray(transfer["delta"])
        if state not in (2, 3) or delta.shape != central.shape or not np.isfinite(delta).all():
            raise ValueError("Invalid excited-state transfer uncertainty")
        for side, sign in (("Up", 1), ("Down", -1)):
            shape = endpoints[CENTRAL].copy()
            shape[state-1] += sign * delta
            endpoints[f"CMS_upsilonMassResponseTransferY{state}S{side}"] = shape
    if len(endpoints) != 1 + 2 * (central.size + 2):
        raise ValueError("Expected both excited-state transfer uncertainties")
    if any((v[..., 1] <= 0).any() for v in endpoints.values()):
        raise ValueError("Calibration endpoint would reverse the mass ordering")
    return endpoints, vectors


def detector_index(grid, events, mass, select):
    c, polar, phi = grid.indices(events["cat"][select], events["pt"][select], events["y"][select],
                                 mass, events["costheta"][select], events["phi"][select])
    return np.where(c >= 0, (c * grid.n_costheta_bins + polar) * grid.n_phi_bins + phi, -1)


def remap(grid, events, old_mass_bin, old_reco, new_mass):
    mass_bin = np.searchsorted(grid.mass_edges, new_mass, side="right") - 1
    affected = old_mass_bin != mass_bin
    reco = old_reco.copy()
    if np.any(affected):
        reco[affected] = detector_index(grid, events, new_mass[affected], affected)
    return reco, mass_bin


class Migration:
    """Changes to measured yields and the four accepted cross-section responses."""

    def __init__(self, truth_shape, nr):
        self.yield_pb = np.zeros((len(PROCESSES), nr))
        self.angular_pb = np.zeros((*truth_shape, 4, nr))
        self.entries = 0

    def add(self, old, new, weights, proc, gen, angular):
        move = (old != new) & (weights != 0)
        self.entries += int(np.count_nonzero(move))
        for endpoint, sign in ((old, -1), (new, 1)):
            take = move & (endpoint >= 0)
            if not np.any(take):
                continue
            np.add.at(self.yield_pb, (proc[take], endpoint[take]), sign * weights[take])
            take &= proc < len(STATES)
            s, ip, iy = (v[take] for v in gen)
            for i in range(4):
                np.add.at(self.angular_pb[..., i, :], (s, ip, iy, endpoint[take]),
                          sign * weights[take] * angular[take, i])


def apply(args):
    payload = json.loads(args.calibration.read_text())
    endpoints, vectors = directions(payload)
    poles = np.asarray(payload["pole_masses_GeV"])
    ycal = np.asarray(payload["abs_y_edges"])
    ptcal = np.array([np.inf if p is None else p for p in payload["pt_edges_GeV"]])
    grid = AngularMap.load(args.angular_map)
    nr = len(grid.cells) * grid.n_costheta_bins * grid.n_phi_bins
    map_hash = hashlib.sha256(args.angular_map.read_bytes()).hexdigest()
    nominal_mask = slice(None)
    with h5py.File(args.baseline) as base:
        if map_hash != base.attrs["map_sha256"]:
            raise ValueError("Angular map does not match baseline")
        if "kalman_mass_response" in base.attrs:
            raise ValueError("Calibration already applied to baseline")
        processes = json.loads(base.attrs["processes"])
        pidx = [processes.index(p) for p in PROCESSES]
        pt = base["gen_pt_edges"][:]
        yy = base["gen_absy_edges"][:]
        sigma = base["reference_ul_pb"][:3]
        original = base["nominal_pb"][:][pidx]
        original_variance = base["sumw2_pb2"][:][pidx]
        prefire_names = set(base["signal_prefiring_response_per_pb"])
    shape = (len(STATES), len(pt) - 1, len(yy) - 1)
    results = {n: Migration(shape, nr) for n in [*endpoints, *sorted(prefire_names)]}
    raw = np.zeros_like(original)
    raw_w2 = np.zeros_like(original)
    variance_delta = np.zeros_like(original)
    strip_delta = np.zeros(shape)
    flow = np.zeros((3, 2))
    sideband = np.zeros(3, dtype=int)
    min_margin = np.inf
    for sample in PB_PER_GEN_WEIGHT:
        paths = inputs(args.source, sample)
        side_paths = inputs(args.sidebands, sample)
        meta, names = signal_prefiring_metadata(paths)
        if not meta or set(names) != prefire_names or (meta, names) != tuple(signal_prefiring_metadata(side_paths)):
            raise ValueError(f"Inconsistent central/sideband prefiring metadata for {sample}")
        for core_path, side_path in zip(paths, side_paths):
            with uproot.open(core_path) as core, uproot.open(side_path) as side:
                core_meta = json.loads(str(core["metadata"]))
                side_meta = json.loads(str(side["metadata"]))
                if Path(side_meta["mass_sidebands_of"]).resolve() != core_path.resolve():
                    raise ValueError(f"Unmatched supplemental shard {side_path}")
                expected_quality = payload["inputs"].get("require_high_purity", False)
                if any(m.get("require_high_purity", False) != expected_quality for m in (core_meta, side_meta)):
                    raise ValueError(f"Calibration highPurity selection does not match the {sample} inputs")
        for directory in (args.source, args.sidebands):
            for a, weights in sample_chunks(directory, sample, ["genpt", "geny", "gencostheta", "genphi",
                                                                 "prefireNom", "systWeights"], grid):
                mass = a["mass"]
                s = a["state"].astype(int) - 1
                pole = poles[s]
                ip = np.searchsorted(pt, a["genpt"], side="right") - 1
                iy = np.searchsorted(yy, abs(a["geny"]), side="right") - 1
                good = (ip >= 0) & (ip < shape[1]) & (iy >= 0) & (iy < shape[2])
                proc = np.where(good, s, len(STATES))
                angular = basis(a["gencostheta"], a["genphi"])
                if not np.isfinite(angular[good]).all():
                    raise ValueError("Missing decay angle for an in-domain signal")
                survival = a["prefireNom"]
                w = weights * survival
                gen = (s, ip, iy)
                old = detector_index(grid, a, mass, nominal_mask)
                oldmass = np.searchsorted(grid.mass_edges, mass, side="right") - 1
                valid = old >= 0
                if np.any(valid != (directory == args.source)):
                    raise ValueError(f"Mass sideband partition or detector region mismatch in {directory}")
                np.add.at(raw, (proc[valid], old[valid]), w[valid])
                np.add.at(raw_w2, (proc[valid], old[valid]), w[valid] ** 2)
                if directory == args.sidebands:
                    sideband += np.bincount(s, minlength=3)
                py = np.searchsorted(ycal, abs(a["y"]), side="right") - 1
                pp = np.searchsorted(ptcal, a["pt"], side="right") - 1
                if ((py < 0) | (py >= len(ycal)-1) | (pp < 0) | (pp >= len(ptcal)-1)).any():
                    raise ValueError("Uncovered detector calibration region")
                for name, params in endpoints.items():
                    shift, stretch = params[s, py, pp].T
                    newmass = pole * (1 + shift) + stretch * (mass - pole)
                    if name == CENTRAL:
                        central, centralmass = remap(grid, a, oldmass, old, newmass)
                        results[name].add(old, central, w, proc, gen, angular)
                    else:
                        varied, _ = remap(grid, a, centralmass, central, newmass)
                        results[name].add(central, varied, w, proc, gen, angular)
                changed = old != central
                for r, sign in ((old, -1), (central, 1)):
                    keep = changed & (r >= 0)
                    np.add.at(variance_delta, (proc[keep], r[keep]), sign * w[keep] ** 2)
                inward = (~valid) & (central >= 0)
                outward = valid & (central < 0)
                np.add.at(flow[:, 0], s[inward], w[inward])
                np.add.at(flow[:, 1], s[outward], w[outward])
                for sel, sign in ((inward, 1), (outward, -1)):
                    keep = sel & good & (abs(a["geny"]) >= 1.25)
                    np.add.at(strip_delta, (s[keep], ip[keep], iy[keep]), sign * w[keep])
                if changed.any():
                    varied_survival = np.stack(a["systWeights"][changed])
                    for j, name in enumerate(names):
                        delta = weights[changed] * (varied_survival[:, j] - survival[changed])
                        results[name].add(old[changed], central[changed], delta, proc[changed],
                                          tuple(v[changed] for v in gen), angular[changed])
            print(f"{sample} {directory} complete", flush=True)

    np.testing.assert_allclose(raw, original, rtol=1e-9, atol=5e-13)
    np.testing.assert_allclose(raw_w2, original_variance, rtol=1e-9, atol=2e-16)
    # Inverse maps at all fit-window endpoints must be supported by the original
    # 8.5--11.4 GeV ALCARECO selection (daughter-mass difference is sub-MeV).
    for varied in endpoints.values():
        for pole, params in zip(poles, varied):
            inverse = pole + (grid.mass_edges[[0, -1]] - pole * (1 + params[..., 0, None])) / params[..., 1, None]
            min_margin = min(min_margin, float(np.min(inverse[..., 0] - 8.5)),
                             float(np.min(11.4 - inverse[..., 1])))
    if min_margin < .002:
        raise ValueError("A calibrated endpoint requires masses outside the original ALCARECO skim")
    if args.output.resolve() == args.baseline.resolve():
        raise ValueError("Choose an output independent of the baseline")
    args.output.parent.mkdir(parents=True, exist_ok=True)
    tmp = args.output.with_suffix(".part.hdf5")
    shutil.copyfile(args.baseline, tmp)
    central_result = results[CENTRAL]
    with h5py.File(tmp, "r+") as out:
        for i, index in enumerate(pidx):
            out["nominal_pb"][index] += central_result.yield_pb[i]
            new_w2 = out["sumw2_pb2"][index] + variance_delta[i]
            if new_w2.min() < -1e-13:
                raise ValueError("Invalid squared event weights after migration")
            out["sumw2_pb2"][index] = np.maximum(new_w2, 0.)
        out["response_per_pb"][:3] += central_result.angular_pb / sigma[..., None, None]
        out["quarkonium_generator_checks/selected_strip_pb"][:] += strip_delta
        out.move("signal_prefiring_response_per_pb", "signal_response_systematics_per_pb")
        syst = out["signal_response_systematics_per_pb"]
        for name, delta in results.items():
            if name == CENTRAL:
                continue
            response = delta.angular_pb / sigma[..., None, None]
            if name in prefire_names:
                syst[name][:] += response
            else:
                syst.create_dataset(name, data=response, compression="lzf")
            for i, proc_name in enumerate(PROCESSES):
                group = out["detector_systematics_pb"][proc_name]
                if name in prefire_names:
                    group[name][:] += delta.yield_pb[i]
                else:
                    group.create_dataset(name, data=delta.yield_pb[i], compression="lzf")
        out.attrs["kalman_mass_response"] = json.dumps(dict(
            payload=str(args.calibration.resolve()), sha256=hashlib.sha256(args.calibration.read_bytes()).hexdigest(),
            model="dimuon-level affine transform about each resonance mass; phi and cos(theta) remapped at the shifted mass",
            processes=PROCESSES, require_high_purity=payload["inputs"].get("require_high_purity", False),
            sideband_selected_events=sideband.tolist(),
            inward_outward_pb=flow.tolist(), min_mass_support_margin_GeV=min_margin,
            eigenvectors=vectors.tolist(), covariance=payload["covariance"], parameters=payload["parameters"],
            resonance_transfer_directions=payload["resonance_transfer_directions"],
        ))
    tmp.replace(args.output)
    print(f"Wrote {args.output}; inward/outward yields (pb): {flow.tolist()}", flush=True)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    for key in ("baseline", "angular-map", "source", "sidebands", "calibration", "output"):
        parser.add_argument("--" + key, type=Path, required=True)
    args = parser.parse_args()
    args.output.parent.mkdir(parents=True, exist_ok=True)
    with args.output.with_suffix(".hdf5.lock").open("a") as lock:
        fcntl.flock(lock, fcntl.LOCK_EX)
        if args.output.exists():
            with h5py.File(args.output) as output:
                saved = json.loads(output.attrs["kalman_mass_response"])
                if saved["sha256"] != hashlib.sha256(args.calibration.read_bytes()).hexdigest():
                    raise ValueError("Existing response uses a different calibration")
        else:
            apply(args)
