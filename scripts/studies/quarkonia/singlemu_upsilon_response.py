"""Construct the pre-FSR linear helicity response for the single-muon selection."""

import argparse
import hashlib
import json
from pathlib import Path

import awkward as ak
import h5py
import numpy as np
import uproot

from build_upsilon_dy_response import angular
from export_upsilon_reweighting import reference
from singlemu_upsilon_binning import DetectorGrid, RECO_COLUMNS
from wremnants.upsilon_prefiring import muon_map_weight_names
from wremnants.upsilon_systematics import PDF_NAMES, ALPHAS_NAMES, SCALE_NAMES
from wremnants.vacuum_polarization import load_vacuum_polarization


STATES = ["Y1S", "Y2S", "Y3S", "DY"]
PROCESSES = [*STATES, "DYFeedIn", "UpsilonFeedIn"]
TRUTH = ["singleMuTruth" + s for s in ("Pt", "AbsY", "Mass", "Cos", "Phi", "Valid")]
PREFIRE = [*muon_map_weight_names(), "ecalL1PrefireDown", "ecalL1PrefireUp"]
THEORY = [*PDF_NAMES, *ALPHAS_NAMES, *SCALE_NAMES]
TURNON_EDGES = [0., 20., 23., 25., 28., 30., 35., np.inf]


def generator(shards, grid, source):
    from wums import ioutils

    pt, y = grid.gen_pt_edges, grid.abs_y_edges
    np.testing.assert_array_equal(y, [0, .55, 1.25, 2.4])
    if pt[0] != 0 or not np.isposinf(pt[-1]):
        raise ValueError("The generator grid must cover all pT")
    shape = (len(pt)-1, len(y)-1)
    href = np.zeros((4, *shape, 9))
    dy = np.zeros((*shape, 441))
    dy_band_rates = np.zeros((len(TURNON_EDGES)-1, len(y)-1))
    xsecs, sources, tables = {}, {}, {}
    covariances = []
    for row in shards:
        proc = row["process"]
        with h5py.File(row["stats"]) as f:
            result = ioutils.pickle_load_h5py(f[row["sample"]])
            xs = result["dataset"]["xsec"]
            if xs != row["xsec_pb"]:
                raise ValueError(f"Histmaker and inventory catalog cross sections differ for {row['sample']}")
            fit_xs = row["fit_xsec_pb"]
            np.testing.assert_allclose(row["pb_per_weight"]*row["dataset_signed_denominator"], fit_xs,
                                       rtol=2e-14, atol=0)
            if proc != "DY":
                if xsecs.setdefault(proc, fit_xs) != fit_xs:
                    raise ValueError(f"Inconsistent filtered reference cross section for {proc}")
                continue
            config = ioutils.pickle_load_h5py(f["meta_info"])["args"]
            path = config["dyVacuumPolarization"]
            if path not in tables:
                tables[path] = load_vacuum_polarization(path).sha256
            if config["pdfs"] or config["theoryCorr"] or not config["noScaleToData"]:
                raise ValueError(f"Unexpected theory/normalization configuration: {row['stats']}")
            if row["sample"].startswith("Zmumu10to50") and not config["largePtScales"]:
                raise ValueError("Missing 10–50 GeV high-pT-scale reweighting")
            h = result["output"]["singleMuDYGenMoments"].get()
            np.testing.assert_array_equal(h.axes[1].edges, y)
            native = h.axes[0].edges
            # Regular-axis edges can differ from their decimal values by one ULP.
            # Match an existing edge without moving the cut into the next 0.5 GeV bin.
            low = np.abs(native[:, None] - pt[None, :-1]).argmin(axis=0)
            if not np.allclose(native[low], pt[:-1], atol=1e-10, rtol=0):
                raise ValueError("pT boundary does not lie on the preselection generator grid")
            values = h.values(flow=True)
            np.testing.assert_equal(values.shape, (len(native), len(y)-1, 441))
            # The last row is the overflow pT>=300. The final output bin is open.
            dy += np.add.reduceat(values, low, axis=0) * row["pb_per_weight"]
            bands = np.abs(native[:, None] - np.asarray(TURNON_EDGES[:-1])).argmin(axis=0)
            np.testing.assert_allclose(native[bands], TURNON_EDGES[:-1], atol=1e-10, rtol=0)
            dy_band_rates += np.add.reduceat(values[..., 0], bands, axis=0)*row["pb_per_weight"]
    if len(set(tables.values())) != 1:
        raise ValueError(f"DY skims use different VP tables: {tables}")
    # Preserve the pT composition of the first, trigger-threshold-spanning
    # generator bin. Its bulk at low pT can have vanishing selected acceptance.
    fine_pt = np.unique(np.r_[pt, TURNON_EDGES])
    coarse_idx = np.searchsorted(pt, fine_pt[:-1], side="right")-1
    merge = np.eye(shape[0])[coarse_idx].T
    linear_merge = np.kron(merge, np.eye(shape[1]))
    for i, p in enumerate(STATES[:3]):
        rates, cov, info = reference(source, i+1, fine_pt, y, 4, xsecs[p])
        sub_threshold = np.asarray(info["cell_rates_from_pthat_below_8_fraction"])*rates
        info["filtered_reference_xsec_pb"] = info.pop("filtered_catalog_xsec_pb")
        info["prefilter_reference_xsec_times_BR_pb"] = info.pop("prefilter_catalog_xsec_times_BR_pb")
        info["native_filtered_catalog_xsec_pb"] = next(x["xsec_pb"] for x in shards if x["process"] == p)
        info["source_subbins_pt_edges"] = [float(x) if np.isfinite(x) else None for x in fine_pt]
        info["source_subbins_absy_rates_pb"] = rates.tolist()
        rates = merge @ rates
        cov = linear_merge @ cov @ linear_merge.T
        info["cell_rates_from_pthat_below_8_fraction"] = ((merge @ sub_threshold)/rates).tolist()
        href[i, ..., 0] = rates
        href[i, ..., 1] = rates * (2/3)
        sources[p] = info
        covariances.append(cov)
    href[-1] = dy[..., :9]
    if not np.isfinite(href).all() or np.any(href[..., 0] <= 0):
        raise ValueError("Invalid unconditional rates or angular moments; coarsen the generator grid")
    return href, dy[..., 9:].reshape(*shape, len(THEORY), 4), covariances, sources, tables, dy_band_rates


def fill_state(grid, state, shards, href):
    nr = grid.nreco
    ng = len(href)
    count = np.zeros((2, nr))
    w2 = np.zeros_like(count)
    true_counts = np.zeros((ng, nr))
    band_counts = np.zeros((ng, 7))  # selected yield by true pT covering the trigger turn-on
    outside = np.zeros((5, nr))
    response = np.zeros((ng, 4, nr))
    variation = np.zeros((2, len(PREFIRE), nr))
    varied_response = np.zeros((len(PREFIRE), ng, 4, nr))
    theory = np.zeros((2, len(THEORY), nr)) if state == "DY" else None
    dy = state == "DY"
    min_density = np.inf
    for row in shards:
        columns = [*RECO_COLUMNS, *TRUTH, "nominal_weight", "singleMuPrefire", "singleMuEcalPrefire"]
        if dy:
            columns.append("singleMuDYVariations")
        with uproot.open(row["path"], handler=uproot.source.file.MemmapSource) as f:
            for arr in f["Events"].iterate(columns, step_size="48 MB", library="ak", how=dict):
                if not len(arr["mll"]):
                    continue
                a = {k: ak.to_numpy(v) for k, v in arr.items()}
                ri = grid.indices(*(a[k] for k in RECO_COLUMNS))
                if np.any(ri < 0):
                    raise ValueError(f"Frozen signal selection and grid acceptance disagree for {row['path']}")
                pt, y, mass, c, phi, valid = (a[k] for k in TRUTH)
                gpt = np.searchsorted(grid.gen_pt_edges, pt, side="right")-1
                gy = np.searchsorted(grid.abs_y_edges, y, side="right")-1
                fid = valid.astype(bool) & (gpt >= 0) & (gpt < len(grid.gen_pt_edges)-1)
                fid &= (gy >= 0) & (gy < len(grid.abs_y_edges)-1) & np.isfinite(c) & np.isfinite(phi)
                if dy:
                    fid &= (mass >= 8) & (mass < 12)
                gf = (gpt[fid] * (len(grid.abs_y_edges)-1) + gy[fid]).astype(int)
                rf = ri[fid]
                w = np.asarray(a["nominal_weight"], dtype=float) * row["pb_per_weight"]
                if np.any(~np.isfinite(w)):
                    raise ValueError(f"Nonfinite nominal weight in {row['path']}")
                delta = np.column_stack((a["singleMuPrefire"], a["singleMuEcalPrefire"])).astype(float)-1
                if delta.shape[1] != len(PREFIRE) or not np.isfinite(delta).all():
                    raise ValueError("Unexpected muon/ECAL prefiring variation schema")
                if dy:
                    dy_delta = a["singleMuDYVariations"].astype(float)-1
                    if dy_delta.shape[1] != len(THEORY) or not np.isfinite(dy_delta).all():
                        raise ValueError("Unexpected DY theory variation schema")
                if np.any(fid):
                    poly, _ = angular(np.clip(c[fid], -1, 1), phi[fid])
                    den = np.einsum("ij,ij->i", href[gf], poly)
                    rel = 0.75*den/href[gf, 0]
                    min_density = min(min_density, np.min(rel))
                    if np.any(rel <= 0) or not np.isfinite(rel).all():
                        raise ValueError(f"Nonpositive {state} source density at a selected event")
                    jac = poly[:, :4] * (w[fid]/den)[:, None]
                    np.add.at(true_counts, (gf, rf), w[fid])
                    band = np.searchsorted(TURNON_EDGES[1:-1], pt[fid], side="right")
                    np.add.at(band_counts, (gf, band), w[fid])
                    for h in range(4):
                        np.add.at(response[:, h], (gf, rf), jac[:, h])
                    for j, ds in enumerate(delta[fid].T):
                        sel = ds != 0
                        if sel.any():
                            target = (gf[sel], rf[sel])
                            dj = jac[sel]*ds[sel, None]
                            for h in range(4):
                                np.add.at(varied_response[j, :, h], target, dj[:, h])
                reason = np.select([fid, (mass < 0) | ~np.isfinite(mass), (mass < 8) & dy,
                                    (mass >= 12) & dy, y >= grid.abs_y_edges[-1]], [-1, 0, 1, 2, 3], default=4)
                np.add.at(outside, (reason[~fid], ri[~fid]), w[~fid])
                for target, use in enumerate((fid, ~fid)):
                    rb, wt = ri[use], w[use]
                    count[target] += np.bincount(rb, wt, minlength=nr)
                    w2[target] += np.bincount(rb, wt**2, minlength=nr)
                    for j, ds in enumerate(delta[use].T):
                        variation[target, j] += np.bincount(rb, wt*ds, minlength=nr)
                    if dy:
                        for j, ds in enumerate(dy_delta[use].T):
                            theory[target, j] += np.bincount(rb, wt*ds, minlength=nr)
    np.testing.assert_allclose(true_counts.sum(axis=0), count[0], rtol=2e-10, atol=2e-12)
    np.testing.assert_allclose(outside.sum(axis=0), count[1], rtol=2e-10, atol=2e-12)
    if not dy:
        np.testing.assert_allclose(np.einsum("ghi,gh->i", response, href[:, :4]), count[0], atol=2e-12, rtol=2e-10)
        np.testing.assert_allclose(np.einsum("vghi,gh->vi", varied_response, href[:, :4]), variation[0],
                                   atol=2e-12, rtol=2e-10)
    return count, w2, true_counts, band_counts, outside, response, variation, varied_response, theory, min_density


def detector_endpoints(out, proc, name, array):
    group = out.require_group("detector_systematics_pb/"+proc)
    if name in group:  # the common Upsilon feed-in is the sum over its three productions
        group[name][:] += array
    else:
        group.create_dataset(name, data=array, compression="lzf")


def conditional_dy(out, raw, response, gen_delta):
    """Evaluate theory variations at fixed unfolded helicities with the nominal response."""
    shift = np.einsum("ghr,gvh->vr", response, gen_delta, optimize=True)
    corr = raw.copy()
    corr[0] -= shift
    np.testing.assert_allclose(corr[0]+shift, raw[0], atol=2e-13)
    endpoint = dict(zip(THEORY[:-6], np.moveaxis(corr[:, :-6], 1, 0)))
    paths = np.concatenate([np.zeros_like(corr[:, :1]), corr[:, -6:]], axis=1)
    total = paths.sum(axis=0)
    for side, pick in (("Down", np.argmin), ("Up", np.argmax)):
        idx = pick(total, axis=0)
        endpoint["DYscale"+side] = paths[:, idx, np.arange(len(idx))]
    for name, shifts in endpoint.items():
        for i, proc in enumerate(("DY", "DYFeedIn")):
            detector_endpoints(out, proc, name, shifts[i])


def build(args):
    inventory = json.loads(args.inventory.read_text())
    shards = [row for row in inventory["shards"] if row["process"] in STATES]
    if set(row["process"] for row in shards) != set(STATES):
        raise ValueError("Expected three distinct Upsilon states and DY in the inventory")
    if len({x["path"] for x in shards}) != len(shards) or len({x["stats"] for x in shards}) != len(shards):
        raise ValueError("Repeated histogram or selected-event shard in inventory")
    grid = DetectorGrid.read(args.grid)
    ref, gen_delta, ref_cov, diagnostics, tables, dy_band_rates = generator(shards, grid, args.source)
    shape = ref.shape[1:3]
    ng, nr = int(np.prod(shape)), grid.nreco
    nom = np.zeros((len(PROCESSES), nr))
    var = np.zeros_like(nom)
    tmp = args.output.with_suffix(".part.hdf5")
    args.output.parent.mkdir(parents=True, exist_ok=True)
    costheta, phi = np.meshgrid(np.linspace(-1, 1, 151), np.linspace(-np.pi, np.pi, 257), indexing="ij")
    polynomial, _ = angular(costheta, phi)
    min_dy = np.min(0.75*polynomial.reshape(-1, 9) @ ref[3].reshape(ng, 9).T, axis=0)/ref[3, ..., 0].ravel()
    if np.any(min_dy <= 0):
        raise ValueError(f"Nonpositive preselection DY angular density in generator cells {np.where(min_dy<=0)[0]}")
    with h5py.File(tmp, "w") as f:
        f.attrs.update(
            processes=json.dumps(PROCESSES), unfolded_states=json.dumps(STATES),
            helicity_order=json.dumps(["UL", "A0", "A1", "A2"]),
            map_sha256=hashlib.sha256(args.grid.read_bytes()).hexdigest(),
            inventory_sha256=hashlib.sha256(args.inventory.read_bytes()).hexdigest(),
            dy_phase_space="8 <= pre-FSR dimuon mass < 12 GeV, |Y| < 2.4; the 2–10 GeV DY sample has bornktmin=10 GeV",
            dy_vacuum_polarization=json.dumps({"table": next(iter(tables)), "sha256": next(iter(tables.values()))}),
            lumi_fb=inventory["lumi_fb"],
            upsilon_source="Native Pythia 8.240 unfiltered forced dimuon decays with four independent replicas "
                           "in seven hard-pT strata. Rates above pThat=8 GeV anchored to the archived validation's "
                           "literature-normalized filtered rate divided by production filter efficiency. Rates below pThat=8 extrapolated "
                           "with native hard-scatter spectrum. The isotropic reference has H0/HUL=2/3.",
            dy_theory="Production PDF and signed normalization, large-pT scale choice and continuum VP. "
                      "Conditional detector shifts remove the varied contribution from the four floated helicities.",
        )
        f["gen_pt_edges"], f["gen_absy_edges"] = grid.gen_pt_edges, grid.abs_y_edges
        f["dy_gen_mass_edges_GeV"] = [8., 12.]
        f["reference_helicity_pb"], f["reference_ul_pb"] = ref[..., :4], ref[..., 0]
        f["reference_dy_all_moments_pb"] = ref[3]
        f["reference_dy_gen_pt_band_edges"] = TURNON_EDGES
        f["reference_dy_gen_pt_band_ul_pb"] = dy_band_rates
        f["dy_minimum_sampled_angular_density_relative_to_isotropic"] = min_dy.reshape(shape)
        f["quarkonium_generator_checks/reference_ul_cov_pb2"] = ref_cov
        f["quarkonium_generator_checks"].attrs["native_reference"] = json.dumps(diagnostics)
        for i, proc in enumerate(STATES):
            rows = [row for row in shards if row["process"] == proc]
            dy = proc == "DY"
            feed = "DYFeedIn" if dy else "UpsilonFeedIn"
            info = fill_state(grid, proc, rows, ref[i].reshape(ng, 9))
            count, w2, migration, band, outside, r, variations, dr, theory, minimum = info
            idx = PROCESSES.index(feed)
            nom[i], var[i] = count[0], w2[0]
            nom[idx] += count[1]
            var[idx] += w2[1]
            f.require_dataset("response_per_pb", (len(STATES), *shape, 4, nr), "f8",
                              compression="lzf")[i] = r.reshape(*shape, 4, nr)
            dg = f.create_group("response_diagnostics/"+proc)
            dg.attrs.update(minimum_selected_density_relative_to_isotropic=minimum,
                            outside_order=json.dumps(["missing decay", "pre-FSR mass below 8", "pre-FSR mass >=12",
                                                      "pre-FSR |Y| >=2.4", "invalid angular or pT information"]))
            dg.create_dataset("truth_to_reco_pb", data=migration.reshape(*shape, nr), compression="lzf")
            dg.create_dataset("selected_gen_pt_bands_pb", data=band.reshape(*shape, -1))
            dg["selected_gen_pt_band_edges"] = TURNON_EDGES
            dg.create_dataset("feed_in_reason_pb", data=outside, compression="lzf")
            dg["detector_nominal_minus_RHref_pb"] = count[0]-np.einsum("ghi,gh->i", r, ref[i, ..., :4].reshape(ng, 4))
            for j, name in enumerate(PREFIRE):
                detector_endpoints(f, proc, name, variations[0, j])
                detector_endpoints(f, feed, name, variations[1, j])
                data = dr[j].reshape(*shape, 4, nr)
                if dy:
                    f.require_group("dy_response_systematics_per_pb").create_dataset(name, data=data, compression="lzf")
                else:
                    f.require_group("signal_response_systematics_per_pb").require_dataset(
                        name, (3, *shape, 4, nr), "f8", compression="lzf")[i] = data
            if dy:
                conditional_dy(f, theory, r, gen_delta.reshape(ng, len(THEORY), 4))
            print(f"{proc}: selected {count.sum(axis=1)} pb (in domain, feed-in)", flush=True)
            del info, dr, r
        f.create_dataset("nominal_pb", data=nom, compression="lzf")
        f.create_dataset("sumw2_pb2", data=var, compression="lzf")
        # Per-generator-cell angular observability for the MC-only resonance+DY
        # mixture. The profiled information from the full likelihood is separate.
        lumi = inventory["lumi_fb"]*1000
        denom = lumi*nom.sum(axis=0) + lumi**2*var.sum(axis=0)
        for i, proc in enumerate(STATES):
            jac = lumi*ref[i, ..., 0, None, None]*f["response_per_pb"][i]
            normed = jac[..., denom>0]/np.sqrt(denom[denom>0])
            norms = np.linalg.norm(normed, axis=-1)
            s = np.linalg.svd(np.divide(normed, norms[..., None], out=np.zeros_like(normed),
                                        where=norms[..., None]>0), compute_uv=False)
            f["response_diagnostics/"+proc+"/normalized_angular_singular_values"] = s
            f["response_diagnostics/"+proc+"/conditional_helicity_information_diagonal"] = norms**2
    tmp.replace(args.output)


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    wd = Path(".upsilon_singlemu")
    p.add_argument("--inventory", type=Path, default=wd/"inventory.json")
    p.add_argument("--grid", type=Path, default=wd/"grid.hdf5")
    p.add_argument("--source", type=Path, default=Path(".upsilon_mz_reweight/reference"))
    p.add_argument("--output", type=Path, default=wd/"modeled.hdf5")
    build(p.parse_args())
