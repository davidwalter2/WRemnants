"""Compare cached resolution weights to paired object smears on a held-out Z shard.

Use the NPZ from muon_flow_resolution_inputs.py and the per-file MuonWeights
cache from muon_flow_cache.py. All paired errors use the original event as
the independent MC unit. The optional rabbit tensor supplies an external
mass-score direction for etaAbsEta x mll; its projection is not a fitted mZ.
"""

import argparse
import json
from pathlib import Path

import numpy as np


ETA = np.array([-2.4, -2, -1.6, -1.4, -1.2, -1, -0.6, 0, 0.6, 1, 1.2, 1.4, 1.6, 2, 2.4])
MASS = np.array([60, 70, 75, 78, 80, 82, 84, 85, 86, 87, 88, 89, 90, 91, 92, 93,
                 94, 95, 96, 97, 98, 100, 102, 105, 110, 120])


def load_score(path):
    import h5py
    import hdf5plugin  # noqa: F401  registers compression plugins for rabbit tensors

    with h5py.File(path) as f:
        iz = f["hprocs"].asstr()[...].tolist().index("Z")
        im = f["hsysts"].asstr()[...].tolist().index("massShiftZ100MeV")
        shape = (len(ETA) - 1, len(MASS) - 1)
        norm = f["hnorm"][...].reshape(f["hnorm"].attrs["original_shape"])[:, iz].reshape(shape)
        score = f["hlogk"][...].reshape(f["hlogk"].attrs["original_shape"])[:, iz, im].reshape(shape)
    return score - np.average(score, axis=1, weights=norm)[:, None]


def pair_indices(d):
    eligible = np.flatnonzero((d["n_object_pt15"] == 2) & (d["pt"] > 15) & d["object_mask"].astype(bool))
    _, starts, counts = np.unique(d["entry"][eligible], return_index=True, return_counts=True)
    starts = starts[counts == 2]
    pairs = np.stack([eligible[starts], eligible[starts + 1]], axis=1)
    return pairs[(d["charge"][pairs[:, 0]] * d["charge"][pairs[:, 1]]) < 0]


def dimuon_mass(pt, eta, phi):
    # Same PtEtaPhiM convention as resolution_bruteforce_templates.py.
    energy = np.sqrt((pt * np.cosh(eta))**2 + 0.105658**2).sum(axis=1)
    momentum2 = sum(component.sum(axis=1)**2 for component in
                    (pt * np.cos(phi), pt * np.sin(phi), pt * np.sinh(eta)))
    return np.sqrt(np.maximum(energy**2 - momentum2, 0))


def accepted(pt, mass):
    return ((pt > 26) & (pt < 60)).all(axis=1) & (mass > 60) & (mass < 120)


def muon_closure(d, weights, selector):
    entries = d["entry"][selector]
    if entries.size == 0:
        return {"count": 0}
    _, starts = np.unique(entries, return_index=True)
    signs = np.sign(d["gen_weight"][selector]).astype(float)
    if signs.sum() == 0:
        return {"count": len(signs), "signed_count": 0}
    residual = weights[selector].astype(float) - 1
    mean = (signs[:, None] * residual).sum(axis=0) / signs.sum()
    influence = np.add.reduceat(signs[:, None] * (residual - mean), starts, axis=0)
    error = np.sqrt((influence**2).sum(axis=0)) / abs(signs.sum())
    return {"count": len(signs), "signed_count": float(signs.sum()),
            "mean_weight_minus_one": mean.tolist(), "paired_se": error.tolist(),
            "unsigned_mean_weight_minus_one": residual.mean(axis=0).tolist()}


def compare(d, weights, variation_scale, score=None):
    nvar = weights.shape[1]
    if nvar != 72 or d["delta_s2"].shape != weights.shape:
        raise ValueError("expected one full set of 72 resolution weights and variance shifts per muon")
    entry, idx = d["entry"], d["muon_index"]
    if np.any(entry[1:] < entry[:-1]) or np.any((entry[1:] == entry[:-1]) & (idx[1:] <= idx[:-1])):
        raise ValueError("expected unique ordered (entry,muon_index) rows")
    loose = d["closure_loose"].astype(bool)
    # The published per-leg closure uses up to two loose matched muons/entry.
    _, starts, counts = np.unique(entry[loose], return_index=True, return_counts=True)
    loose[loose] = np.arange(counts.sum()) - np.repeat(starts, counts) < 2
    closure = {"inclusive": muon_closure(d, weights, loose)}
    for low, high in ((0, 25), (25, 40), (40, 60), (60, 100), (100, np.inf)):
        region = loose & (d["gen_pt"] >= low) & (d["gen_pt"] < high)
        closure[f"gen_pt_{low}_{high}"] = muon_closure(d, weights, region)

    pairs = pair_indices(d)
    pt = d["pt"][pairs].astype(float)
    mass = dimuon_mass(pt, d["eta"][pairs].astype(float), d["phi"][pairs].astype(float))
    loose_pair = (mass > 50) & (mass < 130)
    pairs, pt, mass = pairs[loose_pair], pt[loose_pair], mass[loose_pair]
    good = accepted(pt, mass)
    indices1, indices2 = pairs.T
    sign = np.sign(d["gen_weight"][indices1]).astype(float)
    signed_yield = float(sign[good].sum())
    if signed_yield <= 0:
        raise ValueError("no positive signed dilepton yield after the reference cuts")
    mean_mass = np.average(mass[good], weights=sign[good])
    raw_pt = d["raw_pt"][pairs].astype(float)
    sigma = np.sqrt(np.maximum(d["s2_nom"][pairs], 0.0))
    # k_smeared/k_raw = raw_pt/pt; no recoverable draw if sigma is zero.
    draw = np.divide(raw_pt / pt - 1, sigma, out=np.zeros_like(sigma), where=sigma > 0)
    deltas = d["delta_s2"][pairs] * variation_scale
    eta1, eta2 = d["eta"][pairs].T
    eta_pair = np.where(abs(eta1) > abs(eta2), eta1, eta2)
    eta_bin = np.clip(np.searchsorted(ETA, eta_pair, side="right") - 1, 0, len(ETA) - 2)
    nominal_bin = np.searchsorted(MASS, mass, side="right") - 1
    nmb = len(MASS) - 1
    nominal_flat = (eta_bin * nmb + nominal_bin)[good]
    nbin = (len(ETA) - 1) * nmb
    nominal = np.bincount(nominal_flat, weights=sign[good], minlength=nbin)
    if score is not None:
        denom = float(np.dot(nominal, score.ravel()**2))
        if denom <= 0:
            raise ValueError("mass score has no sensitivity in this sample")
    results = []
    for i in range(nvar):
        pvar = raw_pt / (1 + draw * np.sqrt(np.maximum(sigma**2 + deltas[:, :, i], 0)))
        # WRemnants' paired test propagates the two pT changes to the nominal
        # massive four-vector mass via sqrt(prod(pt_var/pt_nom)).
        # Keep the nominal pT exactly for zero shifts (including float-roundoff).
        pvar = np.where((sigma == 0) | (deltas[:, :, i] == 0), pt, pvar)
        with np.errstate(invalid="ignore"):
            mvar = mass * np.sqrt(np.prod(pvar / pt, axis=1))
        vgood = accepted(pvar, mvar)
        vbin = np.searchsorted(MASS, mvar, side="right") - 1
        w_event = weights[indices1, i].astype(float) * weights[indices2, i]
        w_flow = w_event * good
        difference = w_flow - vgood
        yield_ratio = float(sign @ difference / signed_yield)
        # Ratio-estimator error, using Poisson event contributions; the shared
        # events cancel for a mode with identical varied and nominal weights.
        yield_err = np.linalg.norm(sign * (difference - yield_ratio * good)) / signed_yield
        # Linearized signed first moment about the nominal accepted mean.
        moment = (mass - mean_mass) * w_flow - np.where(vgood, mvar - mean_mass, 0)
        delta_moment = float(sign @ moment / signed_yield)
        row = dict(mode=i, migrations_in=int((vgood & ~good).sum()),
                   migrations_out=int((good & ~vgood).sum()),
                   mll_bin_migrations=int((vgood & good & (vbin != nominal_bin)).sum()),
                   flow_yield_change=float(sign @ (w_flow - good) / signed_yield),
                   brute_yield_change=float(sign @ (vgood.astype(float) - good) / signed_yield),
                   flow_minus_brute_yield=yield_ratio, flow_minus_brute_yield_se=float(yield_err),
                   linearized_first_moment_difference_MeV=1000 * delta_moment,
                   linearized_first_moment_difference_MeV_se=float(1000 * np.linalg.norm(
                       sign * (moment - (delta_moment + yield_ratio * (mass - mean_mass)) * good)
                   ) / signed_yield))
        if score is not None:
            sf = np.zeros_like(sign)
            sb = np.zeros_like(sign)
            sf[good] = score[eta_bin[good], nominal_bin[good]]
            sb[vgood] = score[eta_bin[vgood], vbin[vgood]]
            proj = w_flow * sf - sb
            ratio = float(sign @ proj / denom)
            row.update(flow_projection_MeV=float(100 * (sign @ ((w_flow - good) * sf)) / denom),
                       brute_projection_MeV=float(100 * (sign @ (sb - sf)) / denom),
                       flow_minus_brute_projection_MeV=100 * ratio,
                       flow_minus_brute_projection_MeV_se=float(
                           100 * np.linalg.norm(sign * (proj - ratio * sf**2)) / denom))
        results.append(row)
    summary = {}
    for name, low, high in (("c",0,24), ("mostly_a",24,48), ("mostly_b",48,72), ("all",0,72)):
        group = results[low:high]
        summary[name] = {}
        fields = ["flow_minus_brute_yield", "linearized_first_moment_difference_MeV"]
        if score is not None:
            fields.append("flow_minus_brute_projection_MeV")
        for field in fields:
            summary[name][field + "_rms"] = float(np.sqrt(np.mean([r[field]**2 for r in group])))
            summary[name][field + "_median_se"] = float(np.median([r[field + "_se"] for r in group]))
    return dict(loose_dimuon_pairs=len(pairs), accepted_pairs=int(good.sum()), signed_yield=signed_yield,
                muon_closure=closure, variation_scale=variation_scale, variations=results, groups=summary,
                error_convention="paired event Poisson MC estimate; sparse zero observed migrations "
                                 "can underestimate the brute-force error")


def standalone_projections(data, methods, score, reference_file):
    """Mass projections of weight changes, sharing nominal events for each mode.

    Within each eta bin subtract the signed nominal mean score, as in the
    November object comparison. Each event's influence includes the effects
    of estimating that mean and the denominator on this same sample.
    """
    pairs = pair_indices(data)
    pt, eta, phi = (data[k][pairs].astype(float) for k in ("pt", "eta", "phi"))
    mass = dimuon_mass(pt, eta, phi)
    keep = accepted(pt, mass)
    pairs, eta, mass = pairs[keep], eta[keep], mass[keep]
    eta_bins = np.searchsorted(ETA, np.where(abs(eta[:, 0]) > abs(eta[:, 1]), eta[:, 0], eta[:, 1]),
                               side="right") - 1
    mass_bins = np.searchsorted(MASS, mass, side="right") - 1
    signs = np.sign(data["gen_weight"][pairs[:, 0]]).astype(float)
    event_score = score[eta_bins, mass_bins].copy()
    categories = [eta_bins == i for i in np.unique(eta_bins)]
    for cat in categories:
        event_score[cat] -= np.average(event_score[cat], weights=signs[cat])
    denom = signs @ event_score**2
    if denom <= 0:
        raise ValueError("No signed mass-score sensitivity in the selected events")
    results = {}
    estimates, influences = {}, {}
    for name, matrix in methods.items():
        response = matrix[pairs[:, 0]].astype(float) * matrix[pairs[:, 1]] - 1.
        for cat in categories:
            response[cat] -= np.average(response[cat], axis=0, weights=signs[cat])
        numerator = response * event_score[:, None]
        ratio = (signs @ numerator) / denom
        influence = (100 / denom) * signs[:, None] * (numerator - event_score[:, None]**2 * ratio)
        influences[name] = influence
        estimates[name] = 100 * ratio
        results[name] = dict(per_mode_MeV=estimates[name].tolist(),
                             paired_event_se_MeV=np.linalg.norm(influence, axis=0).tolist())
    comparison = {}
    with np.load(reference_file) as old:
        for key in ("brute", "brute10", "onnx", "splines"):
            reference = old["proj_" + key][:24]
            out = dict(reference_rms_MeV=float(np.sqrt(np.mean(reference**2))))
            rms_influences = {}
            for name, estimate in estimates.items():
                diff = estimate[:24] - reference
                rms = np.sqrt(np.mean(diff**2))
                rms_influences[name] = influences[name][:, :24] @ diff / (len(diff) * rms)
                out[name] = dict(correlation=float(np.corrcoef(estimate[:24], reference)[0, 1]),
                                 rms_difference_MeV=float(rms),
                                 median_weight_se_MeV=float(np.median(np.linalg.norm(influences[name][:, :24],axis=0))),
                                 rms_difference_se_MeV=float(np.linalg.norm(rms_influences[name])))
            out["flow_minus_onnx_rms_MeV"] = out["flow"]["rms_difference_MeV"] - out["onnx"]["rms_difference_MeV"]
            out["flow_minus_onnx_rms_se_MeV"] = float(np.linalg.norm(rms_influences["flow"] - rms_influences["onnx"]))
            comparison[key] = out
    return dict(events=len(pairs), methods=results, c_modes_0_to_23=comparison, reference=str(reference_file),
                unit="MeV per uninflated nuisance unit", centering="empirical signed nominal yield per eta",
                uncertainty="paired event Poisson influence; comparison conditional on fixed November templates")


def main():
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("input", type=Path)
    p.add_argument("cache", type=Path, help="flow ROOT cache or unit-variation production ONNX NPZ")
    p.add_argument("--output", type=Path, required=True)
    p.add_argument("--mass-tensor", type=Path, help="dilepton etaAbsEta x mll rabbit input in reference binning")
    p.add_argument("--onnx", type=Path, help="optional NPZ of production ONNX ratios on the same rows (unit variations)")
    p.add_argument("--reference-projections", type=Path, help="November bruteforce_comparison.npz for standalone weight projections")
    args = p.parse_args()
    if args.reference_projections and not (args.mass_tensor and args.onnx):
        p.error("--reference-projections requires --mass-tensor and --onnx")
    with np.load(args.input, allow_pickle=False) as f:
        data = {k: f[k] for k in f.files}
    source = json.loads(str(data["metadata"]))

    def read_onnx(path):
        with np.load(path, allow_pickle=False) as onnx:
            for key in ("entry", "muon_index", "source_uuid"):
                np.testing.assert_array_equal(onnx[key], data[key], err_msg=f"ONNX cache mismatch: {key}")
            return onnx["weights"]

    if args.cache.suffix == ".npz":
        weights = read_onnx(args.cache)
        meta = {**source, "variation_scale": 1.0, "method": "production_ONNX"}
    else:
        import uproot

        with uproot.open(args.cache) as f:
            meta = json.loads(str(f["Meta"]))
            rows = f["MuonWeights"].arrays(library="np")
        for key in ("source_uuid", "source_entries"):
            if meta[key] != source[key]:
                raise ValueError(f"Cache {key} does not match the input")
        for key in ("entry", "muon_index", "run", "lumi", "event"):
            np.testing.assert_array_equal(rows[key], data[key], err_msg=f"Cache row mismatch: {key}")
        weights = rows["weight"]
    if not np.all(np.isfinite(weights) & (weights > 0)):
        raise ValueError("invalid cached weights")
    score = load_score(args.mass_tensor) if args.mass_tensor else None
    report = compare(data, weights, float(meta["variation_scale"]), score)
    if args.onnx:
        onnx_w = read_onnx(args.onnx)
        if not np.all(np.isfinite(onnx_w) & (onnx_w > 0)):
            raise ValueError("invalid ONNX comparison weight")
        report["onnx"] = compare(data, onnx_w, 1.0, score)
        report["onnx_cache"] = str(args.onnx)
        if args.reference_projections:
            if float(meta["variation_scale"]) != 1.0:
                raise ValueError("Reference projection comparison requires unit-variation weights")
            report["standalone"] = standalone_projections(data, {"flow": weights, "onnx": onnx_w},
                                                           score, args.reference_projections)
    report.update(input=str(args.input), cache=str(args.cache), cache_metadata=meta,
                  mass_tensor=str(args.mass_tensor) if args.mass_tensor else None)
    args.output.parent.mkdir(parents=True, exist_ok=True)
    args.output.write_text(json.dumps(report, indent=2, allow_nan=False) + "\n")
    print(json.dumps({k: report[k] for k in ("accepted_pairs", "signed_yield", "groups")}, indent=2))


if __name__ == "__main__":
    main()
