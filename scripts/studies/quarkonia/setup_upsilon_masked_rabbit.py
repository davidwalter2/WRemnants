"""Unfold four pre-FSR helicity cross sections per process and truth cell.

Run build DIRECTORY, then fit the card with these additional Rabbit options:

  --saveHists --computeHistErrors --computeHistCov --noChi2 --compositeMapping
  -m Select Y1S_masked -m Select Y2S_masked -m Select Y3S_masked

Include -m Select DY_masked for a continuum-unfolding card. The fit and
coefficient-projection wrappers select the masked channels from the card.

For closure pass --pseudoData nominalAsimov injectedAsimov and --postfix asimov.
Use --postfix observed for MuOnia data. Run check DIRECTORY after the fits.
"""

import argparse
import json
from pathlib import Path

import h5py
import hist
import numpy as np

from rabbit import io_tools, tensorwriter
from scripts.studies.quarkonia.masked_quarkonia import (
    UPSILON_LUMINOSITY_FB,
    check_templates,
    checked_array,
    detector_variations,
    spin_diagnostics,
    staged_output,
    validate_edges,
)

BACKGROUND_NORMS = {
    "Top": ("CMS_Top", 1.06),
    "Diboson": ("CMS_VV", 1.16),
    "PhotonInducedQG": ("CMS_PhotonInducedQG", 1.25),
    "PhotonInducedGG": ("CMS_PhotonInducedGG", 1.10),
}
PREFIRE_NAMES = {
    "ecalL1Prefire": "CMS_prefire_ecal",
    "muonL1PrefireStat": "CMS_prefire_stat_m",
    "muonL1PrefireSyst": "CMS_prefire_syst_m",
    **{
        f"muonL1PrefireStatEtaPhiRegion{i}": f"CMS_prefire_stat_m_etaPhiReg{i}"
        for i in range(12)
    },
}


def array_from_card(card, key):
    """TensorWriter stores dense tensors flat with their original dimensions."""
    d = card[key]
    return d[:].reshape(d.attrs["original_shape"])


STATES = ("Y1S", "Y2S", "Y3S")
COMPONENTS = ("UL", "0", "1", "2")
PROCESSES = (*STATES, "DY2to10", "DY10to50", "UpsilonFeedIn")
ASIMOV = ("nominalAsimov", "injectedAsimov")


def syst_rows(card, nrows):
    """Read rows without duplicating the full systematic tensor."""
    ds = card["hlogk"]
    shape = tuple(ds.attrs["original_shape"])
    stride = int(np.prod(shape[1:]))
    for start in range(0, nrows, 512):
        stop = min(start + 512, nrows)
        rows = slice(start, stop)
        yield rows, ds[slice(start * stride, stop * stride)].reshape(
            (stop - start,) + shape[1:]
        )


def measured_systematics(src, processes):
    targets = {}
    if "detector_systematics_pb" not in src:
        return targets
    for proc, name, key, up, down in detector_variations(src, processes, PREFIRE_NAMES):
        if name in PREFIRE_NAMES:
            group = "prefire"
        elif name.startswith("CMS_upsilonMassResponse"):
            group = "muonCalibration"
        else:
            group = "DYtheory"
        targets.setdefault(key, {})[proc] = (up, down, group)
    for proc, (name, factor) in BACKGROUND_NORMS.items():
        if proc not in processes:
            continue
        if name in targets:
            raise ValueError(f"Duplicate background normalization {name}")
        nominal = src["nominal_pb"][processes.index(proc)]
        targets[name] = {
            proc: (nominal * (factor - 1), nominal * (1 / factor - 1), "CMS_background")
        }
    return targets


def assemble_dy_response(destination, baseline, continuum):
    """Replace the two fixed DY slices by a measured continuum and its feed-in."""
    with staged_output(destination) as tmp:
        with h5py.File(baseline) as old, h5py.File(continuum) as dy, h5py.File(
            tmp, "w"
        ) as out:
            processes = json.loads(old.attrs["processes"])
            if tuple(processes[: len(PROCESSES)]) != PROCESSES:
                raise ValueError("Expected three resonances and two DY slices")
            order = dy.attrs.get("projection_order", "UL,A0,A1,A2").split(",")
            if order[:4] != ["UL", "A0", "A1", "A2"]:
                raise ValueError("Unexpected DY projection order")
            for axis in ("gen_pt_edges", "gen_absy_edges"):
                np.testing.assert_array_equal(dy[axis][:], old[axis][:])
            for name in ("detector_cells", "detector_cell_offsets"):
                if name in dy:
                    np.testing.assert_array_equal(
                        dy[name][:],
                        old[name][:],
                        err_msg=f"Continuum and resonance {name} disagree",
                    )
            if dy.attrs["map_sha256"] != old.attrs["map_sha256"]:
                raise ValueError("Different continuum and resonance angular maps")
            np.testing.assert_array_equal(dy["dy_gen_mass_edges_GeV"][:], [8, 12])
            new_names = (*STATES, "DY", "DYFeedIn", *processes[5:])
            replaced = {
                "nominal_pb",
                "sumw2_pb2",
                "response_per_pb",
                "reference_ul_pb",
                "detector_systematics_pb",
                "gen_moment_estimates_pb",
            }
            upsilon_checks = {
                "reference_strip_pb",
                "selected_strip_pb",
                "reference_ul_cov_pb2",
            }
            if "reference_helicity_pb" in old or "DY" in processes:
                raise ValueError("Expected a three-resonance baseline")
            for key in old:
                if key in upsilon_checks:
                    old.copy(key, out.require_group("quarkonium_generator_checks"))
                elif key not in replaced:
                    old.copy(key, out)
            out.attrs.update(old.attrs)
            out.attrs.update(
                processes=json.dumps(new_names),
                unfolded_states=json.dumps([*STATES, "DY"]),
                dy_phase_space=dy.attrs["dy_phase_space"],
            )
            dy.copy("dy_gen_mass_edges_GeV", out)
            ref_y = old["reference_ul_pb"][:][..., None] * np.array(
                [1.0, 2 / 3, 0.0, 0.0]
            )
            ref_dy = dy["reference_helicity_pb"][:]
            np.testing.assert_equal(ref_dy.shape, ref_y.shape[1:])
            if np.any(ref_dy[..., 0] <= 0) or not np.isfinite(ref_dy).all():
                raise ValueError(
                    "Undefined reference helicity coordinates in the DY generator grid"
                )
            ref = np.concatenate([ref_y, ref_dy[None]])
            out["reference_helicity_pb"] = ref
            out["reference_ul_pb"] = ref[..., 0]
            # Preserve the resonance moment diagnostic.
            out["gen_moment_estimates_pb"] = np.concatenate(
                [old["gen_moment_estimates_pb"][:], ref_dy[None]]
            )
            for key, dy_key in (
                ("nominal_pb", "measured_pb"),
                ("sumw2_pb2", "sumw2_pb2"),
            ):
                original = old[key][:]
                split = np.stack([dy[dy_key][p][:] for p in ("DY", "DYFeedIn")])
                np.testing.assert_allclose(
                    split.sum(axis=0),
                    original[3:5].sum(axis=0),
                    rtol=2e-6,
                    atol=2e-9,
                    err_msg=f"DY sample closure: {key}",
                )
                out.create_dataset(
                    key,
                    data=np.concatenate([original[:3], split, original[5:]]),
                    compression="lzf",
                )
            reco = old["response_per_pb"].shape[-1]
            response = checked_array(
                "continuum response_per_pb",
                dy["response_per_pb"][:],
                (*ref_dy.shape, reco),
            )
            out.create_dataset(
                "response_per_pb",
                data=np.concatenate(
                    [
                        old["response_per_pb"][:],
                        response[None],
                    ]
                ),
                compression="lzf",
            )
            variations = out.create_group("detector_systematics_pb")
            for p in processes[:3] + processes[5:]:
                if p in old["detector_systematics_pb"]:
                    old.copy("detector_systematics_pb/" + p, variations, name=p)
            for p in ("DY", "DYFeedIn"):
                dy.copy("detector_systematics_pb/" + p, variations, name=p)
            if "dy_response_systematics_per_pb" in dy:
                dy.copy("dy_response_systematics_per_pb", out)


def response_endpoints(source, state, index):
    if state == "DY":
        variations = source.get("dy_response_systematics_per_pb")
        return variations, None
    if "signal_response_systematics_per_pb" in source:
        return source["signal_response_systematics_per_pb"], index
    return source.get("signal_prefiring_response_per_pb"), index


def endpoint_array(dataset, index):
    return dataset[:] if index is None else dataset[index]


def write_measured_response(card, source, names, ref, step, lumi, factor):
    """Store L(theta) and the mixed terms in L(theta) R(theta) H."""
    group = card.create_group("hmeasured_response")
    group.attrs.update(exposure_parameter="lumi", exposure_up=factor)
    with h5py.File(source) as src:
        nreco = len(src["data"])
        nleft = ref[0].size
        states = json.loads(src.attrs.get("unfolded_states", json.dumps(STATES)))
        for i, state in enumerate(states):
            variations, index = response_endpoints(src, state, i)
            if variations is None:
                continue
            raw = sorted(key[:-2] for key in variations if key.endswith("Up"))
            if not raw or set(variations) != {
                key + side for key in raw for side in ("Up", "Down")
            }:
                raise ValueError(f"Incomplete response endpoints for {state}")
            if len(card["hlogk"].attrs["original_shape"]) != 4:
                raise ValueError("Mixed response requires paired detector shifts")
            proc = group.create_group(state)
            proc["linear"] = np.asarray(
                names[slice(i * nleft, (i + 1) * nleft)], dtype=h5py.string_dtype()
            )
            proc["shape"] = np.asarray(
                [PREFIRE_NAMES.get(n, n) for n in raw], dtype=h5py.string_dtype()
            )
            matrix = proc.create_dataset(
                "derivatives",
                (nreco, nleft, 2 * len(raw)),
                dtype="f8",
                chunks=(min(256, nreco), nleft, 1),
                compression="lzf",
            )
            for j, name in enumerate(raw):
                mapped = PREFIRE_NAMES.get(name, name)
                if (
                    mapped not in card["hsysts"].asstr()[:]
                    or f"detector_systematics_pb/{state}/{name}Up" not in src
                ):
                    raise ValueError(f"No corresponding nuisance for {state}/{name}")
                up, down = [
                    checked_array(
                        f"{state}/{name}{side}",
                        endpoint_array(variations[name + side], index),
                        (*ref[i].shape, nreco),
                    ).reshape(nleft, nreco)
                    for side in ("Up", "Down")
                ]
                if state in STATES:
                    for response, side in ((up, "Up"), (down, "Down")):
                        expected = src[f"detector_systematics_pb/{state}/{name}{side}"][
                            :
                        ]
                        np.testing.assert_allclose(
                            ref[i].ravel() @ response, expected, atol=2e-10, rtol=2e-8
                        )
                scale = 0.5 * lumi * step[i].reshape(-1, 1)
                matrix[:, :, j] = ((up - down) * scale).T
                matrix[:, :, j + len(raw)] = ((up + down) * scale).T


def adjust_measured_processes(card, by_process, theta, interpolation):
    """Independently reconstruct the fitted process yields in NumPy."""
    if "hmeasured_response" not in card:
        return
    group = card["hmeasured_response"]
    names = card["hsysts"].asstr()[:].tolist()
    procs = card["hprocs"].asstr()[:].tolist()
    for proc, source in group.items():
        left = theta[[names.index(n) for n in source["linear"].asstr()[:]]]
        right_index = [names.index(n) for n in source["shape"].asstr()[:]]
        right = interpolation[right_index + [i + len(names) for i in right_index]]
        products = np.outer(left, right).ravel()
        data = source["derivatives"]
        for start in range(0, len(data), 512):
            block = slice(start, min(start + 512, len(data)))
            rows = data[block]
            by_process[block, procs.index(proc)] += (
                rows.reshape(len(rows), -1) @ products
            )
    by_process *= (
        group.attrs["exposure_up"]
        ** theta[names.index(group.attrs["exposure_parameter"])]
    )


def check_signal_response(directory, card, h, theta, alpha, by_process):
    """Compare the fitted yields to a direct contraction in physical pb."""
    names = card["hsysts"].asstr()[:].tolist()
    procs = card["hprocs"].asstr()[:].tolist()
    model = card["hmeasured_response"]
    exposure = (
        card["upsilon"].attrs["luminosity_pb_inverse"]
        * model.attrs["exposure_up"]
        ** theta[names.index(model.attrs["exposure_parameter"])]
    )
    residual = {}
    with h5py.File(directory / "barrel_response.hdf5") as f:
        ref = card["upsilon/reference_pb"][:]
        states = json.loads(f.attrs.get("unfolded_states", json.dumps(STATES)))
        systematics = measured_systematics(f, json.loads(f.attrs["processes"]))
        for i, proc in enumerate(states):
            delta = (h[i] - ref[i]).ravel()
            pred = f["nominal_pb"][i] + delta @ f["response_per_pb"][i].reshape(
                len(delta), -1
            )
            for name, affected in systematics.items():
                if proc not in affected:
                    continue
                j = names.index(name)
                up, down, _ = affected[proc]
                pred += 0.5 * theta[j] * ((up - down) + alpha[j] * (up + down))
            variations, index = response_endpoints(f, proc, i)
            if variations is not None:
                for key, data in variations.items():
                    up = key.endswith("Up")
                    name = key[:-2] if up else key[:-4]
                    j = names.index(PREFIRE_NAMES.get(name, name))
                    mixed = delta @ endpoint_array(data, index).reshape(len(delta), -1)
                    pred += 0.5 * theta[j] * (alpha[j] + (1 if up else -1)) * mixed
            pred *= exposure
            fitted = by_process[:, procs.index(proc)]
            np.testing.assert_allclose(pred, fitted, rtol=1e-8, atol=1e-8)
            residual[proc] = float(np.max(np.abs(pred - fitted)))
    return residual


def check_identifiability(
    path, names, scale, response, nominal, sumw2, lumi, lumi_factor, systematics
):
    """Check Fisher information after profiling nuisances and BB-lite."""
    expected = lumi * nominal.sum(axis=0)
    noise = np.sqrt(expected + lumi**2 * sumw2.sum(axis=0))
    signal = (lumi * scale.ravel()[:, None] * response.reshape(len(names), -1)) / noise
    nuisance = []
    for name, affected in systematics.items():
        if name == "lumi":
            nuisance.append(np.log(lumi_factor) * expected / noise)
        else:
            nuisance.append(
                lumi * sum((up - down) / 2 for up, down, _ in affected.values()) / noise
            )
    nuisance = np.stack(nuisance)
    coupling = signal @ nuisance.T
    fisher = signal @ signal.T - coupling @ np.linalg.solve(
        np.eye(len(nuisance)) + nuisance @ nuisance.T, coupling.T
    )
    fisher = (fisher + fisher.T) / 2
    norm = np.sqrt(np.maximum(fisher.diagonal(), 0))
    normalized = fisher / np.outer(
        np.where(norm > 0, norm, 1), np.where(norm > 0, norm, 1)
    )
    eig, vec = np.linalg.eigh(normalized)
    rank = int(np.count_nonzero(eig > eig[-1] * len(eig) * np.finfo(float).eps))
    terms = np.argsort(-abs(vec[:, 0]))[:8]
    result = dict(
        n_coordinates=len(names),
        rank=rank,
        smallest_normalized_eigenvalue=float(eig[0]),
        largest_normalized_eigenvalue=float(eig[-1]),
        empty_columns=[names[i] for i in np.flatnonzero(norm == 0)],
        weakest_direction={names[i]: float(vec[i, 0]) for i in terms},
    )
    if rank == len(names):
        cov = np.linalg.inv(fisher)
        result["expected_error_pb"] = (
            (np.sqrt(cov.diagonal()) * scale.ravel()).reshape(scale.shape).tolist()
        )
        result["normalized_condition_number"] = float(eig[-1] / eig[0])
    path.write_text(json.dumps(result, indent=2, allow_nan=False) + "\n")
    if rank < len(names):
        raise ValueError(
            f"The requested {len(names)} helicities have rank {rank}; see {path}"
        )


def build(directory):
    from wremnants.postprocessing.datagroups.datagroups import Datagroups

    lumi_factor = Datagroups.lumi_uncertainties["2016PostVFP"]
    with h5py.File(directory / "barrel_response.hdf5") as src:
        lumi = float(
            src.attrs.get("luminosity_pb_inverse", 1000 * UPSILON_LUMINOSITY_FB)
        )
        mass_calibration = src.attrs.get("kalman_mass_response")
        if not np.isfinite(lumi) or lumi <= 0:
            raise ValueError(f"Invalid observed exposure {lumi} pb^-1")
        processes = tuple(json.loads(src.attrs["processes"]))
        states = tuple(json.loads(src.attrs.get("unfolded_states", json.dumps(STATES))))
        if states not in (STATES, (*STATES, "DY")):
            raise ValueError(f"Unexpected measured processes {states}")
        expected_prefix = (
            (*states, "DYFeedIn", "UpsilonFeedIn") if "DY" in states else PROCESSES
        )
        if (
            processes[: len(expected_prefix)] != expected_prefix
            or len(set(processes)) != len(processes)
            or tuple(json.loads(src.attrs["helicity_order"]))
            != ("UL", "A0", "A1", "A2")
        ):
            raise ValueError("Unexpected barrel process or helicity order")
        systematics = measured_systematics(src, processes)
        dy_vp = src.attrs.get("dy_vacuum_polarization")
        data = src["data"][:]
        nominal = src["nominal_pb"][:]
        sumw2 = src["sumw2_pb2"][:]
        pt_edges = src["gen_pt_edges"][:]
        ul = src["reference_ul_pb"][:]
        ref = (
            src["reference_helicity_pb"][:]
            if "reference_helicity_pb" in src
            else ul[..., None] * np.array([1.0, 2 / 3, 0.0, 0.0])
        )
        dy_metadata = (
            dict(
                dy_gen_mass_edges_GeV=src["dy_gen_mass_edges_GeV"][:].tolist(),
                dy_phase_space=src.attrs["dy_phase_space"],
                dy_response_model="Nref+R(H-Href) with fixed higher moments",
                dy_theory_variations="Detector shifts at fixed helicities",
            )
            if "DY" in states
            else {}
        )
        if ul.ndim not in (2, 3):
            raise ValueError("Expected state, pT and optional rapidity axes")
        rapidity = src["gen_absy_edges"][:] if "gen_absy_edges" in src else None
        if (
            ul.ndim == 3
            and rapidity is None
            or ul.ndim == 2
            and rapidity is not None
            and rapidity.shape != (2,)
        ):
            raise ValueError("Inconsistent rapidity edges")
        y_edges = rapidity if ul.ndim == 3 else None
        response = src["response_per_pb"][:]
        det_cells = src["detector_cells"][:]
        angular_binning = {
            "phi_binning": src.attrs.get("phi_binning", "signed_phi_quantiles"),
            "phi_origin_rad": float(src.attrs["phi_origin_rad"]),
            "map_sha256": src.attrs["map_sha256"],
            "n_costheta_bins": int(
                src.attrs.get("n_costheta_bins", src.attrs.get("nquantiles"))
            ),
            "n_phi_bins": int(src.attrs.get("n_phi_bins", src.attrs.get("nquantiles"))),
        }
        if "detector_cell_offsets" in src:
            offsets = src["detector_cell_offsets"][:]
            angular_binning["variable_bins_by_cell"] = True
        else:
            stride = angular_binning["n_costheta_bins"] * angular_binning["n_phi_bins"]
            offsets = np.arange(len(det_cells) + 1) * stride
        if (
            offsets.shape != (len(det_cells) + 1,)
            or offsets.dtype.kind not in "iu"
            or offsets[0] != 0
            or offsets[-1] != len(data)
            or np.any(offsets[1:] <= offsets[:-1])
        ):
            raise ValueError(
                "Angular bin offsets disagree with the measured detector histogram"
            )
        channel_names = json.loads(
            src.attrs.get("detector_channel_names", '{"1":"barrel","2":"highPT"}')
        )
        selection = src.attrs.get("detector_selection")
        lepton_pt_max = src.attrs.get("lepton_pt_max_GeV")
        if "abs_phi_edges_over_pi" in src:
            angular_binning["abs_phi_edges_over_pi"] = src["abs_phi_edges_over_pi"][
                :
            ].tolist()
    # Each internal Rabbit coordinate gives delta H / reference UL, so zero
    # interference at the reference still admits signed additive variations.
    validate_edges("gen_pt", pt_edges, open_pt=True)
    if rapidity is not None:
        validate_edges("gen_absy", rapidity)
    if (
        det_cells.ndim != 2
        or not det_cells.shape[1]
        or len(set(channel_names.values())) != len(channel_names)
        or not np.all(np.isfinite(det_cells[:, 0]))
    ):
        raise ValueError("Invalid detector cells or repeated channel name")
    check_templates(data, processes, nominal, sumw2, ul, response, len(states))
    checked_array("reference_helicity_pb", ref, (*ul.shape, 4))
    np.testing.assert_allclose(ref[..., 0], ul, rtol=1e-10)
    scale = np.broadcast_to(ul[..., None], ref.shape)
    nreco = len(data)
    np.testing.assert_allclose(
        np.einsum(
            "sk,skr->sr", ref[:3].reshape(3, -1), response[:3].reshape(3, -1, nreco)
        ),
        nominal[:3],
        atol=2e-10,
        rtol=2e-8,
    )
    if not np.all(nominal.sum(axis=0) > 0) or np.any(sumw2 < 0):
        raise ValueError("Invalid probability or MC variance in a measured bin")

    gen_pt = hist.axis.Variable(
        pt_edges, name="ptVGen", underflow=False, overflow=False
    )
    helicity = hist.axis.Integer(
        -1, 3, name="helicitySig", underflow=False, overflow=False
    )
    gen_axes = [gen_pt]
    if y_edges is not None:
        gen_axes.append(
            hist.axis.Variable(
                y_edges, name="absYVGen", underflow=False, overflow=False
            )
        )
    gen_axes.append(helicity)
    if tuple(len(a) for a in gen_axes) != ref.shape[1:]:
        raise ValueError("Generator bin edges do not match the response shape")
    writer = tensorwriter.TensorWriter(
        systematic_type="normal",
        allow_negative_expectation=True,
        # Signed continuum contributions can cancel in a single-muon cell
        # while its linear angular or theory derivative is nonzero.
        allow_empty_bin_migrations=True,
    )
    # The luminosity multiplies the complete measured expectation, including
    # signed fitted helicity departures and background shape variations.
    writer.book_systematic(
        "lumi", constrained=True, groups=["luminosity", "experiment", "expNoCalib"]
    )
    # Mixed response products require the two-plane Rabbit format. Only
    # force paired signal shifts when no other template already requests it.
    # Encoding one-sided PDFs as pairs adds roundoff to the zero half-sum.
    all_symmetric = all(
        np.array_equal(up, -down)
        for affected in systematics.values()
        for up, down, _ in affected.values()
    )
    systematics["lumi"] = {}
    # The flattened response groups cells by exclusive reconstructed category.
    # Give each category its own measured channel and preserve the flat row order.
    reco_category = np.repeat(det_cells[:, 0], np.diff(offsets.astype(np.int64)))
    measured = {}
    for code, channel in channel_names.items():
        rows = np.flatnonzero(reco_category == int(code))
        if not len(rows):
            continue
        start = sum(block.stop - block.start for block in measured.values())
        block = slice(start, start + len(rows))
        np.testing.assert_array_equal(rows, np.arange(block.start, block.stop))
        measured[channel] = block
        recoil = hist.axis.Integer(
            block.start, block.stop, name="reco_bin", underflow=False, overflow=False
        )
        writer.add_channel([recoil], channel)
        writer.add_data(data[block], channel)
        for proc, values, var in zip(processes, nominal, sumw2):
            writer.add_process(
                lumi * values[block], proc, channel, variances=lumi**2 * var[block]
            )
        for name, affected in systematics.items():
            for proc, (up, down, group) in affected.items():
                shape = lumi * up[block]
                # Hessian members are single signed directions, all other
                # endpoints, including the seven-point envelope, retain their asymmetry.
                if (all_symmetric and proc in states) or not np.array_equal(up, -down):
                    shape = [shape, lumi * down[block]]
                writer.add_systematic(
                    shape,
                    name,
                    proc,
                    channel,
                    as_difference=True,
                    symmetrize=None,
                    groups=[group],
                    constrained=True,
                )
    if sum(block.stop - block.start for block in measured.values()) != nreco:
        raise ValueError("Unexpected reconstructed category in the response")
    names = []
    for s, state in enumerate(states):
        masked = state + "_masked"
        writer.add_channel(gen_axes, masked, masked=True)
        # The masked histogram is the observable in pb. Only the detector
        # response carries event-count units and the statistical observation.
        writer.add_process(ref[s], state, masked, variances=np.zeros_like(ref[s]))
        for idx in np.ndindex(ref[s].shape):
            name = f"{state}_H{COMPONENTS[idx[-1]]}_pt{pt_edges[idx[0]]:g}"
            if y_edges is not None:
                name += f"_absy{y_edges[idx[1]]:g}"
            name = name.replace(".", "p")
            names.append(name)
            step = scale[s][idx]
            gen_variation = np.zeros_like(ref[s])
            gen_variation[idx] = step
            variations = [(masked, gen_variation)] + [
                (channel, lumi * step * response[s][idx][block])
                for channel, block in measured.items()
            ]
            for channel, shape in variations:
                writer.add_systematic(
                    shape,
                    name,
                    state,
                    channel,
                    as_difference=True,
                    noi=True,
                    constrained=False,
                )
    nparams = ref.size
    if "DY" in states:
        check_identifiability(
            directory / "identifiability.json",
            names,
            scale,
            response,
            nominal,
            sumw2,
            lumi,
            lumi_factor,
            systematics,
        )
    i = np.arange(nparams)
    displacements = ((-1.0) ** (i // 3) * (0.02 + 0.01 * (i % 4))).reshape(ref.shape)
    injected = ref + displacements * scale
    for name, target in zip(ASIMOV, (ref, injected)):
        expectation = lumi * (
            nominal.sum(axis=0) + (target - ref).ravel() @ response.reshape(-1, nreco)
        )
        if not np.isfinite(expectation).all() or np.any(expectation <= 0):
            raise ValueError(f"Nonpositive {name} detector expectation")
        for channel, block in measured.items():
            writer.add_pseudodata(expectation[block], name, channel)

    path = directory / "upsilon_masked.hdf5"
    with staged_output(path) as tmp:
        writer.write(
            str(tmp.parent),
            tmp.name,
            meta_data_dict={
                "meta_info": {
                    "detector_angular_binning": angular_binning,
                    **(
                        {"gen_absy_edges": rapidity.tolist()}
                        if rapidity is not None
                        else {}
                    ),
                    **({"detector_selection": selection} if selection else {}),
                    **(
                        {"lepton_pt_max_GeV": float(lepton_pt_max)}
                        if lepton_pt_max is not None
                        else {}
                    ),
                    "luminosity_pb_inverse": lumi,
                    "luminosity_uncertainty_factor": lumi_factor,
                    "masked_units": "pb per bin, sigma*BR times [1,A0,A1,A2]",
                    "reference": (
                        "isotropic quarkonium decays; DY uses its MC angular moments"
                        if "DY" in states
                        else "isotropic [1,2/3,0,0] times sigma*BR"
                    ),
                    "model": "Masked helicities with detector nuisances",
                    "unfolded_states": list(states),
                    **dy_metadata,
                    **(
                        {"kalman_mass_response": json.loads(mass_calibration)}
                        if mass_calibration
                        else {}
                    ),
                    "detector_systematics": sorted(systematics),
                    **({"dy_vacuum_polarization": json.loads(dy_vp)} if dy_vp else {}),
                    "background_norm_factors": {
                        p: v for p, v in BACKGROUND_NORMS.items() if v[0] in systematics
                    },
                    "detector_nuisance_interpolation": "Additive, Gaussian priors",
                }
            },
        )
        with h5py.File(tmp, "r+") as f:
            write_measured_response(
                f,
                directory / "barrel_response.hdf5",
                names,
                ref,
                scale,
                lumi,
                lumi_factor,
            )
            m = f.create_group("upsilon")
            m["names"] = np.array(names, dtype=h5py.string_dtype())
            m["detector_nuisances"] = np.array(
                sorted(systematics), dtype=h5py.string_dtype()
            )
            m["components"] = np.array(COMPONENTS, dtype=h5py.string_dtype())
            m["states"] = np.array(states, dtype=h5py.string_dtype())
            if dy_metadata:
                m["dy_gen_mass_edges_GeV"] = dy_metadata["dy_gen_mass_edges_GeV"]
                m.attrs["dy_phase_space"] = dy_metadata["dy_phase_space"]
            m["reference_pb"] = ref
            m["step_pb"] = scale
            m["injected_pb"] = injected
            m["gen_pt_edges"] = pt_edges
            if y_edges is not None:
                m["gen_absy_edges"] = y_edges
            m["detector_cells"] = det_cells
            m["detector_cell_offsets"] = offsets
            m.attrs["detector_channel_names"] = json.dumps(channel_names)
            if selection:
                m.attrs["detector_selection"] = selection
            m.attrs["luminosity_pb_inverse"] = lumi
            if mass_calibration:
                m.attrs["kalman_mass_response"] = mass_calibration
            m.attrs["luminosity_uncertainty_factor"] = lumi_factor
            if dy_vp:
                m.attrs["dy_vacuum_polarization"] = dy_vp

            # Verify the exact tensors seen by the fitter. In particular H1 and H2
            # have zero nominal and nonzero derivatives at the isotropic reference.
            np.testing.assert_equal(f["hdata_obs"][:], data)
            ordered_proc = list(f["hprocs"].asstr()[:])
            porder = [ordered_proc.index(p) for p in processes]
            names_rabbit = list(f["hsysts"].asstr()[:])
            pcols = [names_rabbit.index(n) for n in names]
            if set(names_rabbit) != set(names) | set(systematics):
                raise ValueError(
                    "Unexpected systematic names in the written Rabbit input"
                )
            weights = f["hconstraintweights"][:]
            np.testing.assert_equal(
                weights, [float(n in systematics) for n in names_rabbit]
            )
            np.testing.assert_equal(set(f["hnoiidxs"][:]), set(pcols))
            expected = array_from_card(f, "hnorm")[:, porder]
            variances = array_from_card(f, "hsumw2")[:, porder]
            np.testing.assert_allclose(expected[:nreco].T, nominal * lumi)
            np.testing.assert_allclose(variances[:nreco].T, sumw2 * lumi**2)
            np.testing.assert_array_equal(variances[nreco:], 0.0)
            np.testing.assert_allclose(expected[nreco:].sum(axis=1), ref.ravel())
            # The masked spectra have derivatives only with respect to the free
            # helicity shifts. Detected-background and prefire nuisance correlations
            # enter them via the profiled covariance.
            truth_size = ref[0].size
            for rows, tensor in syst_rows(f, len(expected)):
                if tensor.ndim == 3:
                    tensor = tensor[:, :, None, :]
                nobs = max(0, min(nreco, rows.stop) - rows.start)
                observed = slice(rows.start, rows.start + nobs)
                modes = np.array(pcols)
                for i, proc in enumerate(processes):
                    avg = tensor[:, porder[i], 0, :]
                    test = np.zeros((len(tensor), nparams))
                    if i < len(states):
                        group = slice(i * truth_size, (i + 1) * truth_size)
                        if nobs:
                            test[:nobs, group] = (
                                scale[i][..., None] * response[i][..., observed]
                            ).reshape(truth_size, nobs).T * lumi
                        gi = np.arange(max(nreco, rows.start), rows.stop) - nreco
                        take = (gi >= group.start) & (gi < group.stop)
                        test[nobs + np.flatnonzero(take), gi[take]] = scale.ravel()[
                            gi[take]
                        ]
                    np.testing.assert_allclose(avg[:, modes], test, atol=1e-9)
                    if tensor.shape[2] == 2:
                        np.testing.assert_equal(
                            tensor[:, porder[i], 1, :][:, modes], 0.0
                        )
                    for name, affected in systematics.items():
                        col = names_rabbit.index(name)
                        a = avg[:, col]
                        b = (
                            tensor[:, porder[i], 1, col]
                            if tensor.shape[2] == 2
                            else np.zeros_like(a)
                        )
                        if proc not in affected:
                            np.testing.assert_equal(a, 0.0)
                            np.testing.assert_equal(b, 0.0)
                            continue
                        up, down, _ = affected[proc]
                        np.testing.assert_allclose(
                            (a + b)[:nobs], lumi * up[observed], atol=1e-9
                        )
                        np.testing.assert_allclose(
                            (-a + b)[:nobs], lumi * down[observed], atol=1e-9
                        )
                        np.testing.assert_equal(a[nobs:], 0.0)
                        np.testing.assert_equal(b[nobs:], 0.0)

    print(f"Wrote {path} with {nreco} observed and {nparams} masked bins", flush=True)


def profile_detector_mc_stat(obs, prefit_processes, by_process, process_variance):
    """Profile gamma BB-lite, retaining shifted yields in zero-variance processes."""
    active = process_variance > 0
    variance = process_variance.sum(axis=1)
    total = np.where(active, prefit_processes, 0.0).sum(axis=1)
    k = np.divide(
        total**2, variance, where=variance > 0, out=np.zeros_like(total, dtype=float)
    )
    fixed = np.where(active, 0.0, by_process).sum(axis=1)
    moving = by_process.sum(axis=1) - fixed
    qa = moving * (moving + k)
    qb = moving * (fixed - obs - k) + k * fixed
    qc = -k * fixed
    # Rabbit masks bins without MC uncertainty and those with a zero
    # nominal sum of the finite-variance components.
    enabled = (k > 0) & (moving != 0)
    if np.any(moving[enabled] < 0):
        raise ValueError("Cannot profile a negative active MC yield")
    beta = np.ones_like(k)
    disc = np.sqrt((qb**2 - 4 * qa * qc)[enabled])
    beta[enabled] = (disc - qb[enabled]) / (2 * qa[enabled])
    if not np.all(np.isfinite(beta) & (beta > 0)):
        raise ValueError("Invalid MC statistical profile")
    return k, beta, by_process * np.where(active, beta[:, None], 1.0)


def check(directory, observed):
    from scipy.special import xlogy

    file_name = "fitresults_observed.hdf5" if observed else "fitresults_asimov.hdf5"
    with h5py.File(directory / "upsilon_masked.hdf5") as card, h5py.File(
        directory / file_name
    ) as f:
        model = card["upsilon"]
        states = tuple(model["states"].asstr()[:]) if "states" in model else STATES
        names = list(model["names"].asstr()[:])
        ref = model["reference_pb"][:]
        step = model["step_pb"][:]
        edges = model["gen_pt_edges"][:]
        y_edges = model["gen_absy_edges"][:] if "gen_absy_edges" in model else None
        targets = (
            {"observed": None}
            if observed
            else dict(zip(ASIMOV, (ref, model["injected_pb"][:])))
        )
        report = {
            "pt_edges_GeV": [float(e) if np.isfinite(e) else None for e in edges],
            "state_order": list(states),
            "component_order": ["UL", "0", "1", "2"],
            "tests": {},
        }
        if y_edges is not None:
            report["gen_absy_edges"] = y_edges.tolist()
        for tag, target in targets.items():
            if observed and "results" not in f:
                raise ValueError("The observed fit is missing its results group")
            out = io_tools.get_fitresult(f, None if observed else tag)
            p = out["parms"].get()
            order = [list(p.axes[0]).index(n) for n in names]
            params = p.values()[order].reshape(ref.shape)
            expected = ref + step * params
            fit_cov = out["cov"].get()
            if any(list(axis) != list(p.axes[0]) for axis in fit_cov.axes):
                raise ValueError("Covariance axes disagree with fit parameters")
            par_cov = fit_cov.values()[np.ix_(order, order)]
            checked_array("helicity covariance", par_cov, (ref.size, ref.size))
            np.testing.assert_allclose(par_cov, par_cov.T, rtol=2e-7, atol=1e-9)
            cov = par_cov * np.outer(step, step)
            np.linalg.cholesky(par_cov)
            mapping = out["mappings"]["CompositeMapping"]
            projected = []
            for s, state in enumerate(states):
                matching = [
                    x
                    for k, x in mapping["channels"].items()
                    if k.endswith(state + "_masked")
                ]
                if len(matching) != 1:
                    raise ValueError(f"Expected one masked histogram for {state}")
                h = matching[0]["hist_postfit_inclusive"].get()
                axes = (
                    ("ptVGen", "absYVGen", "helicitySig")
                    if y_edges is not None
                    else ("ptVGen", "helicitySig")
                )
                if h.axes.name != axes:
                    raise ValueError(f"Unexpected masked histogram axes in {state}")
                np.testing.assert_equal(h.axes[0].edges, edges)
                if y_edges is not None:
                    np.testing.assert_equal(h.axes[1].edges, y_edges)
                np.testing.assert_equal(h.axes[-1].edges, [-1, 0, 1, 2, 3])
                np.testing.assert_allclose(
                    h.values(), expected[s], rtol=1e-8, atol=1e-9
                )
                np.testing.assert_allclose(
                    h.variances(), cov.diagonal().reshape(ref.shape)[s], rtol=1e-7
                )
                projected.append(h.values())
            written_cov = mapping["hist_postfit_inclusive_cov"].get().values()
            np.testing.assert_allclose(written_cov, cov, rtol=2e-7, atol=1e-9)
            values = np.stack(projected)
            ndf = int(out["ndfsat"])
            nreco = len(card["hdata_obs"])
            if ndf != nreco - len(names):
                raise ValueError(
                    "Masked observable bins entered the detector likelihood"
                )
            test = dict(
                ndof=ndf,
                deviance=float(2 * out["nllvalreduced"]),
                edm=float(out["edmval"]),
                helicity_pb=values.tolist(),
                error_pb=np.sqrt(cov.diagonal()).reshape(ref.shape).tolist(),
            )
            if not 0 <= test["edm"] <= 1e-4 or not np.isfinite(test["deviance"]):
                raise ValueError(f"Invalid fit for {tag}, EDM={test['edm']}")
            if target is not None:
                pull = np.max(
                    np.abs((values - target).ravel()) / np.sqrt(cov.diagonal())
                )
                if not np.isfinite(pull) or pull > 0.01:
                    raise ValueError(
                        f"Failed masked-bin injection test for {tag}: {pull} sigma"
                    )
                test["max_abs_injection_pull"] = float(pull)
            else:
                test["spin_diagnostics"] = {
                    state: spin_diagnostics(v) for state, v in zip(states, values)
                }
                # Profile nominal BB-lite to reconstruct the measured projections.
                obs = card["hdata_obs"][:]
                prefit_processes = array_from_card(card, "hnorm")[:nreco]
                norm = prefit_processes.sum(axis=1)
                process_variance = array_from_card(card, "hsumw2")[:nreco]
                order_all = [
                    list(p.axes[0]).index(n) for n in card["hsysts"].asstr()[:]
                ]
                theta = p.values()[order_all]
                twice = 2.0 * theta
                alpha = np.clip(
                    twice * (twice**2 * (3 * twice**2 - 10) + 15) / 8, -1, 1
                )
                by_process = prefit_processes.copy()
                interpolation = np.concatenate([theta, theta * alpha])
                for rows, tensor in syst_rows(card, nreco):
                    coeff = theta if tensor.ndim == 3 else interpolation
                    by_process[rows] += tensor.reshape(*tensor.shape[:2], -1) @ coeff
                adjust_measured_processes(card, by_process, theta, interpolation)
                if "hmeasured_response" in card:
                    test["physical_signal_response_max_diff_events"] = (
                        check_signal_response(
                            directory, card, values, theta, alpha, by_process
                        )
                    )
                priors = card["hconstraintweights"][:]
                constraint = float(np.dot(priors, theta**2))
                param_errors = np.sqrt(p.variances()[order_all])
                nuisance_names = card["hsysts"].asstr()[:]
                profiled = np.flatnonzero(priors > 0)
                pulls = theta * np.sqrt(priors)
                test["n_profiled_nuisances"] = len(profiled)
                test["nuisance_pulls"] = [
                    dict(
                        name=nuisance_names[i],
                        pull=float(pulls[i]),
                        postfit_error_in_prior_sigma=float(
                            param_errors[i] * np.sqrt(priors[i])
                        ),
                    )
                    for i in profiled[np.argsort(-np.abs(pulls[profiled]))]
                ]
                if "hmeasured_response" in card:
                    exposure = card["hmeasured_response"].attrs["exposure_parameter"]
                    i = list(p.axes[0]).index(exposure)
                    cov_x = out["cov"].get().values()
                    # Exact Gaussian conditional variance difference between
                    # profiling and fixing the luminosity coordinate.
                    luminosity_component = (
                        step.ravel() * cov_x[order, i] / np.sqrt(cov_x[i, i])
                    )
                    test["luminosity"] = dict(
                        nuisance=exposure,
                        prior_up=float(card["hmeasured_response"].attrs["exposure_up"]),
                        pull=float(p.values()[i]),
                        postfit_error=float(np.sqrt(cov_x[i, i])),
                        measured_processes=card["hprocs"].asstr()[:].tolist(),
                        signed_uncertainty_pb=luminosity_component.reshape(
                            ref.shape
                        ).tolist(),
                    )
                k, beta, by_process = profile_detector_mc_stat(
                    obs, prefit_processes, by_process, process_variance
                )
                post = by_process.sum(axis=1)
                if not np.all(np.isfinite(post) & (post > 0)):
                    raise ValueError("Invalid postfit measured expectation")
                process_names = list(card["hprocs"].asstr()[:])
                dy_processes = (
                    ("DY", "DYFeedIn") if "DY" in states else ("DY2to10", "DY10to50")
                )
                dy_columns = [process_names.index(proc) for proc in dy_processes]
                dy_prefit = prefit_processes[:, dy_columns].sum(axis=1)
                dy_postfit = by_process[:, dy_columns].sum(axis=1)
                test["dy_continuum"] = dict(
                    prefit_events=float(dy_prefit.sum()),
                    postfit_events=float(dy_postfit.sum()),
                    negative_prefit_bins=int((dy_prefit < 0).sum()),
                    negative_postfit_bins=int((dy_postfit < 0).sum()),
                    min_postfit_events=float(dy_postfit.min()),
                )
                dev = 2 * (
                    post - obs + xlogy(obs, obs / post) + k * (beta - 1 - np.log(beta))
                )
                # Near an Asimov minimum the saturated deviance subtracts
                # O(sum of events) terms with a result close to zero.
                np.testing.assert_allclose(
                    dev.sum() + constraint,
                    test["deviance"],
                    rtol=3e-8,
                    atol=32 * np.finfo(float).eps * norm.sum(),
                )
                test["nuisance_constraint_deviance"] = constraint
                test["min_reco_mean"] = float(post.min())
                product = directory / "barrel_observed.hdf5"
                with staged_output(product) as tmp, h5py.File(tmp, "w") as save:
                    save["states"] = np.asarray(states, dtype=h5py.string_dtype())
                    if "dy_gen_mass_edges_GeV" in model:
                        save["dy_gen_mass_edges_GeV"] = model["dy_gen_mass_edges_GeV"][
                            :
                        ]
                        save.attrs["dy_phase_space"] = model.attrs["dy_phase_space"]
                    save["observed"] = obs
                    save["prefit"] = norm
                    save["postfit"] = post
                    save["processes"] = np.array(
                        process_names, dtype=h5py.string_dtype()
                    )
                    save["postfit_by_process"] = by_process.T
                    save["detector_cells"] = model["detector_cells"][:]
                    if "detector_cell_offsets" in model:
                        save["detector_cell_offsets"] = model["detector_cell_offsets"][
                            :
                        ]
                    save["deviance"] = dev
                    save["nuisance_constraint_deviance"] = constraint
                    save["helicity_pb"] = values
                    save["helicity_covariance_pb2"] = written_cov
                    save["gen_pt_edges"] = edges
                    if y_edges is not None:
                        save["gen_absy_edges"] = y_edges
                    save["reference_pb"] = ref
                    save["step_pb"] = step
            report["tests"][tag] = test
    stage = "observed" if observed else "asimov"
    (directory / f"masked_{stage}.json").write_text(
        json.dumps(report, indent=2, allow_nan=False) + "\n"
    )
    print(
        {
            t: {
                k: v
                for k, v in r.items()
                if k not in ("helicity_pb", "error_pb", "nuisance_pulls", "luminosity")
            }
            for t, r in report["tests"].items()
        }
    )


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("stage", choices=("build", "check"))
    parser.add_argument("directory", type=Path)
    parser.add_argument("--observed", action="store_true")
    parser.add_argument(
        "--dy-response",
        type=Path,
        help="8–12 GeV continuum response, combined with --baseline",
    )
    parser.add_argument(
        "--baseline", type=Path, help="Current three-resonance barrel_response.hdf5"
    )
    args = parser.parse_args()
    if args.observed and args.stage != "check":
        parser.error("Use --observed only with check")
    if (args.baseline is None) != (args.dy_response is None) or (
        args.dy_response and args.stage != "build"
    ):
        parser.error("Use --baseline and --dy-response together in the build stage")
    if args.stage == "build":
        if args.observed:
            parser.error("--observed requires check")
        if args.dy_response:
            args.directory.mkdir(parents=True, exist_ok=True)
            destination = args.directory / "barrel_response.hdf5"
            if destination.resolve() in (
                args.baseline.resolve(),
                args.dy_response.resolve(),
            ):
                parser.error("Choose a separate joint fit directory")
            assemble_dy_response(destination, args.baseline, args.dy_response)
        build(args.directory)
    else:
        check(args.directory, args.observed)
