"""Detector templates for the additional Υ backgrounds and their correlated variations."""
import hashlib
import json
from pathlib import Path

import h5py
import numpy as np
import uproot

from build_upsilon_quantiles import AngularMap, fold, inputs
from wremnants.upsilon_prefiring import muon_map_weight_names
from wremnants.upsilon_systematics import ALPHAS_NAMES, PDF_NAMES, SCALE_NAMES

DY_PROCESSES = {"dy2to10": "DY2to10", "dy10to50": "DY10to50"}
BACKGROUND_NORMS = {"Top": ("CMS_Top", 1.06), "Diboson": ("CMS_VV", 1.16),
                    "PhotonInducedQG": ("CMS_PhotonInducedQG", 1.25),
                    "PhotonInducedGG": ("CMS_PhotonInducedGG", 1.10)}
PREFIRE_NAMES = {"ecalL1Prefire": "CMS_prefire_ecal",
                 "muonL1PrefireStat": "CMS_prefire_stat_m",
                 "muonL1PrefireSyst": "CMS_prefire_syst_m"}
for name in muon_map_weight_names():
    if name.startswith("muonL1PrefireStatEtaPhiRegion") and name.endswith("Up"):
        region = name.removeprefix("muonL1PrefireStatEtaPhiRegion").removesuffix("Up")
        PREFIRE_NAMES[name.removesuffix("Up")] = f"CMS_prefire_stat_m_etaPhiReg{region}"


def background_samples(photon_complements=False):
    from wremnants.upsilon_dy_samples import BACKGROUND_GROUPS
    samples = {**DY_PROCESSES, **BACKGROUND_GROUPS}
    if photon_complements:
        from wremnants.upsilon_dy_samples import PHOTON_COMPLEMENT_GROUPS
        samples.update(PHOTON_COMPLEMENT_GROUPS)
    return samples


def check_photon_partition(sample, metadata, photon_complements):
    from wremnants.upsilon_dy_samples import PHOTON_PAIRS
    expected = None
    if photon_complements and (sample in PHOTON_PAIRS or sample in PHOTON_PAIRS.values()):
        expected = "inclusive_complement" if sample in PHOTON_PAIRS else "filtered_interior"
        if metadata.get("photon_partition_version") != "hard-muon-v1_pt16_abseta2p5":
            raise ValueError(f"Unexpected phase-space partition version for {sample}")
    if metadata.get("photon_partition") != expected:
        raise ValueError(f"{sample} requires photon_partition={expected!r}")


def weight_names(sample, metadata):
    names = tuple(metadata["syst_weight_names"])
    expected = {"ecalL1PrefireUp", "ecalL1PrefireDown"}
    if metadata.get("muon_prefiring") == "2016PostVFP_mW_all_loose_Kalman":
        expected.update(muon_map_weight_names())
    elif metadata.get("muon_prefiring") is None:
        expected.update(name + side for name in ("muonL1PrefireSyst", "muonL1PrefireStat")
                        for side in ("Down", "Up"))
    else:
        raise ValueError(f"Unrecognized muon prefiring for {sample}")
    if sample in DY_PROCESSES:
        expected.update((*PDF_NAMES, *ALPHAS_NAMES, *SCALE_NAMES))
    if len(names) != len(expected) or set(names) != expected:
        raise ValueError(f"{sample} weight schema differs: missing {expected - set(names)}; "
                         f"unexpected {set(names) - expected}")
    return names


def fill_background(source, directory, sample, photon_complements=False):
    """Use the event generator weight once and keep the detector weight separate."""
    proc = background_samples(photon_complements)[sample]
    map_path = directory / "angular_map.hdf5"
    grid = AngularMap.load(map_path)
    nreco = len(grid.cells) * grid.n_phi_bins * grid.n_costheta_bins
    counts = np.zeros((2, nreco))
    sumw2 = np.zeros_like(counts)
    delta = names = None
    kin = ("cat", "pt", "y", "mass", "costheta", "phi")
    for path in inputs(source, sample):
        with uproot.open(path, handler=uproot.source.file.MemmapSource) as f:
            m = json.loads(str(f["metadata"]))
            check_photon_partition(sample, m, photon_complements)
            order = weight_names(sample, m)
            if m["sample"] != sample or m["weight_unit"] != "pb":
                raise ValueError(f"Expected normalized {sample} events in pb: {path}")
            if names is None:
                names = order
                vp = m.get("vacuum_polarization")
                muon_prefiring = m.get("muon_prefiring")
                delta = np.zeros((len(names), nreco))
            elif names != order:
                raise ValueError(f"Weight columns reordered in {path}")
            if m.get("vacuum_polarization") != vp or (vp and sample not in DY_PROCESSES):
                raise ValueError(f"Inconsistent DY vacuum polarization in {path}")
            if m.get("muon_prefiring") != muon_prefiring:
                raise ValueError(f"Inconsistent muon prefiring in {path}")
            for a in f["Events"].iterate([*kin, "event", "weight", "prefireNom", "systWeights"],
                                         step_size=30000, library="np"):
                # Out-of-domain events belong to the original full compact collection.
                cell, polar, phi = grid.indices(*(a[k] for k in kin))
                keep = cell >= 0
                if not np.any(keep):
                    continue
                r = (cell[keep] * grid.n_costheta_bins + polar[keep]) * grid.n_phi_bins + phi[keep]
                half = fold(a["event"][keep] ^ np.uint64(0xDF900294D8F554A5))
                det = np.asarray(a["prefireNom"][keep], dtype=float)
                gen = np.asarray(a["weight"][keep], dtype=float)
                variations = np.asarray(a["systWeights"][keep])
                if variations.dtype == object:
                    variations = np.stack(variations)
                if variations.shape != (len(r), len(names)) or not np.all(np.isfinite(variations)):
                    raise ValueError(f"Invalid variation vector in {path}")
                w = gen * det
                if not np.all(np.isfinite(w)):
                    raise ValueError(f"Invalid nominal event weight in {path}")
                indices = half.astype(np.intp) * nreco + r
                for dest, vals in ((counts, w), (sumw2, w*w)):
                    dest += np.bincount(indices, weights=vals, minlength=dest.size).reshape(dest.shape)
                for i, factor in enumerate(variations.T):
                    delta[i] += np.bincount(r, weights=gen * (factor - det), minlength=nreco)
    target = directory / f"fill_{sample}.hdf5"
    tmp = target.with_suffix(".part")
    with h5py.File(tmp, "w") as f:
        f.attrs.update(sample=sample, process=proc, syst_weight_names=json.dumps(names),
                       map_sha256=hashlib.sha256(map_path.read_bytes()).hexdigest())
        if m.get("photon_partition"):
            f.attrs["photon_partition"] = m["photon_partition"]
            f.attrs["photon_partition_version"] = m["photon_partition_version"]
        if vp:
            f.attrs["dy_vacuum_polarization"] = json.dumps(vp, sort_keys=True)
        if muon_prefiring:
            f.attrs["muon_prefiring"] = muon_prefiring
        for k, values in (("nominal_pb", counts), ("sumw2_pb2", sumw2), ("delta_pb", delta)):
            f.create_dataset(k, data=values, compression="lzf")
    tmp.replace(target)
    print(f"{sample}: selected {counts.sum():.8g} pb, squared weights {sumw2.sum():.8g} pb²", flush=True)


def combine_backgrounds(directory, baseline, photon_complements=False):
    """Replace both DY slices and add the other MC to the fixed signal response."""
    samples = background_samples(photon_complements)
    groups = tuple(dict.fromkeys(samples.values()))
    map_hash = hashlib.sha256((directory / "angular_map.hdf5").read_bytes()).hexdigest()
    with h5py.File(baseline) as old:
        if old.attrs["map_sha256"] != map_hash:
            raise ValueError("The background fills and baseline use different angular maps")
        original = tuple(json.loads(old.attrs["processes"]))
        if original != ("Y1S", "Y2S", "Y3S", "DY2to10", "DY10to50", "UpsilonFeedIn"):
            raise ValueError(f"Expected an unrefined signal response, got {original}")
        nreco = len(old["data"])
        processes = original + tuple(g for g in groups if g not in original)
        nominal = np.zeros((len(processes), nreco))
        sumw2 = np.zeros_like(nominal)
        for i, proc in enumerate(original):
            if proc not in groups:
                nominal[i] = old["nominal_pb"][i]
                sumw2[i] = old["sumw2_pb2"][i]
        templates = {g: {} for g in groups}
        dy_vp = set()
        muon_prefiring = set()
        for sample, group in samples.items():
            with h5py.File(directory / f"fill_{sample}.hdf5") as src:
                check_photon_partition(sample, src.attrs, photon_complements)
                muon_prefiring.add(src.attrs.get("muon_prefiring"))
                if sample in DY_PROCESSES:
                    dy_vp.add(src.attrs.get("dy_vacuum_polarization"))
                elif "dy_vacuum_polarization" in src.attrs:
                    raise ValueError(f"Unexpected DY vacuum polarization on {sample}")
                if (src.attrs["map_sha256"] != map_hash or src.attrs["sample"] != sample
                        or src.attrs["process"] != group):
                    raise ValueError(f"Incompatible {sample} template")
                i = processes.index(group)
                nominal[i] += src["nominal_pb"][:].sum(axis=0)
                sumw2[i] += src["sumw2_pb2"][:].sum(axis=0)
                names = weight_names(sample, {"syst_weight_names": json.loads(src.attrs["syst_weight_names"]),
                                              "muon_prefiring": src.attrs.get("muon_prefiring")})
                for j, name in enumerate(names):
                    if name in templates[group]:
                        templates[group][name] += src["delta_pb"][j]
                    else:
                        templates[group][name] = src["delta_pb"][j]
        if len(dy_vp) != 1:
            raise ValueError("Both DY mass slices must use the same vacuum-polarization prescription")
        vp = dy_vp.pop()
        if len(muon_prefiring) != 1:
            raise ValueError("Mixed muon prefiring prescriptions across background samples")
        muon_prefiring = muon_prefiring.pop()
        signal_syst = "detector_systematics_pb"
        if bool(muon_prefiring) != ("signal_prefiring_response_per_pb" in old):
            raise ValueError("Use the same post-VFP muon prefiring map for signal and backgrounds")
        # Pick the common scale point on the combined continuum for each reco bin.
        # Each constituent then follows that same point in that bin, including
        # the central scale if it is an endpoint of the seven-point envelope.
        continuum = tuple(DY_PROCESSES.values())
        scale = {g: np.stack([np.zeros(nreco), *(templates[g].pop(k) for k in SCALE_NAMES)])
                 for g in continuum}
        total = sum(scale.values())
        for side, indices in (("Down", total.argmin(axis=0)), ("Up", total.argmax(axis=0))):
            for g in continuum:
                templates[g]["DYscale" + side] = scale[g][indices, np.arange(nreco)]
        if not np.all(np.isfinite(nominal + sumw2)) or np.any(nominal.sum(axis=0) <= 0):
            raise ValueError("Invalid total bin expectation")
        new = directory / "barrel_response.hdf5"
        if new.resolve() == Path(baseline).resolve():
            raise ValueError("Use a separate directory for the refined response")
        tmp = new.with_suffix(".part")
        with h5py.File(tmp, "w") as out:
            for k in old:
                if k not in ("nominal_pb", "sumw2_pb2", signal_syst):
                    old.copy(k, out)
            out.attrs.update(dict(old.attrs))
            out.attrs["processes"] = json.dumps(processes)
            out.attrs["fit_model"] = "Linear pre-FSR helicity cross sections with profiled measured-channel backgrounds"
            out.attrs["background_samples"] = json.dumps(samples)
            out.attrs["photon_complements"] = photon_complements
            if vp:
                out.attrs["dy_vacuum_polarization"] = vp
            if muon_prefiring:
                out.attrs["background_muon_prefiring"] = muon_prefiring
            out["nominal_pb"] = nominal
            out["sumw2_pb2"] = sumw2
            syst = out.create_group(signal_syst)
            if signal_syst in old:
                for proc in old[signal_syst]:
                    if proc in groups or proc not in original:
                        raise ValueError(f"Unexpected baseline signal variations for {proc}")
                    old.copy(old[signal_syst][proc], syst, name=proc)
            for group, variations in templates.items():
                channel = syst.create_group(group)
                for name, variation in variations.items():
                    if not np.isfinite(variation).all():
                        raise ValueError(f"Invalid aggregated variation {group}/{name}")
                    channel.create_dataset(name, data=variation, compression="lzf")
    tmp.replace(new)
    print("Wrote", new, list(zip(processes, nominal.sum(axis=1))), flush=True)
