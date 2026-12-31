"""Aggregate independent Nano files with a common, fixed dilepton mass-score direction.

Example inside the WRemnants container, after sourcing setup.sh:
  python scripts/studies/muon_flow_score_ensemble.py --study <pilot-directory> --first 4 --last 35

--available reports the completed subset. Per-file sufficient statistics are
written atomically and reused only while their input fingerprints match.
"""

import argparse
import hashlib
import json
import os
import time
from pathlib import Path
from tempfile import NamedTemporaryFile

import numpy as np

from muon_flow_cache_closure import ETA, MASS, accepted, dimuon_mass, load_score, pair_indices


AREA = Path("/ceph/submit/data/user/d/david_w/WMassAnalysis")
NOV_HIST = AREA / "histmaker_results/261119_resolutionBruteForce/resolution_bruteforce_scetlib_dyturbo_CT18Z_N3p0LL_N2LO_Corr_maxFiles_m1.hdf5"
MASS_TENSOR = AREA / "rabbit_results/261112_mzBisect/ZMassDilepton_etaAbsEta_mll_u_onnx/ZMassDilepton.hdf5"
NOV_TABLE = Path("/home/submit/david_w/public_html/CMS/ZMass/261119_resolutionBruteForce/bruteforce_comparison.npz")
METHODS = ("flow", "onnx")
GROUPS = {"c": slice(0, 24), "mostly_a": slice(24, 48), "mostly_b": slice(48, 72), "all": slice(72)}


def write_json(path, data):
    path.parent.mkdir(parents=True, exist_ok=True)
    with NamedTemporaryFile("w", dir=path.parent, delete=False) as f:
        try:
            json.dump(data, f, indent=2, allow_nan=False)
            f.write("\n")
            f.flush()
            os.replace(f.name, path)
        finally:
            Path(f.name).unlink(missing_ok=True)


def november_reference(histfile, tensorfile, archived):
    import h5py
    from wums import ioutils

    score = load_score(tensorfile)
    with h5py.File(histfile) as f:
        output = ioutils.pickle_load_h5py(f[next(k for k in f if k.startswith("Zmumu"))])["output"]
        nominal_hist = output["nominal"].get()
        for name, edges in (("etaAbsEta", ETA), ("mll", MASS)):
            np.testing.assert_allclose(nominal_hist.axes[name].edges, edges)
        nominal = nominal_hist.values()
        # load_score removed one constant per eta using the rabbit nominal.
        # Re-center on the November object-study nominal, which fixes exactly
        # the direction in the published brute-force comparison.
        score -= np.average(score, axis=1, weights=nominal)[:, None]
        denom = np.sum(nominal * score**2)
        ref, yields = {}, {}
        for tag, hist, scale in (("brute", "res_brute", 1), ("brute10", "res_brute_lam10", 10),
                                 ("onnx", "res_onnx", 1), ("splines", "res_splines", 1)):
            delta = (output[hist].get().values() - nominal[:, :, None]) / scale
            ref[tag] = 100 * np.einsum("em,emk->k", score, delta) / denom
            yields[tag] = delta.sum(axis=(0, 1)) / nominal.sum()
    with np.load(archived) as published:
        for tag, projection in ref.items():
            np.testing.assert_allclose(projection, published["proj_" + tag], rtol=1e-8, atol=1e-10)
            np.testing.assert_allclose(yields[tag], published["yield_" + tag], rtol=1e-8, atol=1e-10)
    return score, ref, yields["onnx"], float(nominal.sum())


def extract_part(source, cache, onnx_path, score, spectra=None):
    import uproot

    keys = ["entry", "muon_index", "run", "lumi", "event", "gen_weight", "pt", "eta", "phi",
            "charge", "object_mask", "n_object_pt15", "closure_loose", "n_pixel_hits", "gen_pt"]
    with np.load(source) as f:
        d = {k: f[k] for k in keys}
        metadata = json.loads(str(f["metadata"]))
    with uproot.open(cache) as f:
        cm = json.loads(str(f["Meta"]))
        rows = f["MuonWeights"].arrays(library="np")
    with np.load(onnx_path) as f:
        om = json.loads(str(f["metadata"]))
        for k in ("entry", "muon_index"):
            np.testing.assert_array_equal(f[k], d[k], err_msg=f"ONNX key mismatch: {k}")
        if str(f["source_uuid"]) != metadata["source_uuid"]:
            raise ValueError("ONNX UUID mismatch")
        onnx = f["weights"]
    for m in (cm, om):
        for k in ("source_uuid", "source_entries", "entry_start", "entry_stop"):
            if metadata[k] != m[k]:
                raise ValueError(f"Invalid cache metadata {k}")
    if metadata["entry_start"] != 0 or metadata["entry_stop"] != metadata["source_entries"]:
        raise ValueError("Expected a complete input file")
    if cm["variation_scale"] != 1:
        raise ValueError("Expected unit variations")
    for k in ("entry", "muon_index", "run", "lumi", "event"):
        np.testing.assert_array_equal(rows[k], d[k], err_msg=f"Flow key mismatch: {k}")
    entry, idx = d["entry"], d["muon_index"]
    if np.any(entry[1:] < entry[:-1]) or np.any((entry[1:] == entry[:-1]) & (idx[1:] <= idx[:-1])):
        raise ValueError("Unordered or duplicated source muon keys")

    pairs = pair_indices(d)
    pt, eta, phi = (d[key][pairs].astype(float) for key in ("pt", "eta", "phi"))
    mass = dimuon_mass(pt, eta, phi)
    good = accepted(pt, mass)
    pairs, eta, mass = pairs[good], eta[good], mass[good]
    eta1, eta2 = eta.T
    ie = np.searchsorted(ETA, np.where(abs(eta1) > abs(eta2), eta1, eta2), side="right") - 1
    im = np.searchsorted(MASS, mass, side="right") - 1
    s = score[ie, im]
    signs = np.sign(d["gen_weight"]).astype(float)
    pair_sign = signs[pairs[:, 0]]
    np.testing.assert_array_equal(pair_sign, signs[pairs[:, 1]])
    if spectra is not None:
        nbins = (len(ETA)-1) * (len(MASS)-1)
        flat = ie * (len(MASS)-1) + im
        spectra["nominal"] = np.bincount(flat, weights=pair_sign, minlength=nbins)
        np.testing.assert_equal(spectra["nominal"].sum(), pair_sign.sum())
    loose = d["closure_loose"].astype(bool)
    _, starts, counts = np.unique(entry[loose], return_index=True, return_counts=True)
    loose[loose] = np.arange(counts.sum()) - np.repeat(starts, counts) < 2
    selections = {"all": np.ones(len(signs), bool), "loose": loose,
                  "no_pixel": d["n_pixel_hits"] == 0, "with_pixel": d["n_pixel_hits"] > 0,
                  "pt_above_100": d["gen_pt"] > 100}
    result = dict(source_uuid=metadata["source_uuid"], source_entries=metadata["source_entries"],
                  checkpoint_sha256=cm["checkpoint_sha256"], pairs=len(pairs),
                  signed_pairs=float(pair_sign.sum()), score2_sum=float(pair_sign @ s**2),
                  muons={k: int(v.sum()) for k, v in selections.items()},
                  signed_muons={k: float(signs[v].sum()) for k, v in selections.items()})
    for name, weights in (("flow", rows["weight"]), ("onnx", onnx)):
        if weights.shape != (len(signs), 72) or not np.all(np.isfinite(weights) & (weights > 0)):
            raise ValueError(f"Invalid weights for {name}")
        pair_delta = weights[pairs[:, 0]].astype(float) * weights[pairs[:, 1]] - 1
        if spectra is not None:
            spectra[name] = np.column_stack([
                np.bincount(flat, weights=pair_sign * row, minlength=nbins) for row in pair_delta.T])
            np.testing.assert_allclose(spectra[name].sum(axis=0), pair_sign @ pair_delta,
                                       rtol=1e-9, atol=1e-11)
        if "event_noise" not in result:
            result["event_noise"] = {}
        # These sums also give a single-file event-level error at fixed score.
        # The final method comparisons use paired resampling of complete files.
        numerator = 100 * (pair_sign * s) @ pair_delta
        event_if = (100 * s[:, None] * pair_delta -
                    s[:, None]**2 * numerator / result["score2_sum"]) * pair_sign[:, None]
        result["event_noise"][name] = (np.linalg.norm(event_if, axis=0) / result["score2_sum"]).tolist()
        delta = weights.astype(float) - 1
        result[name] = dict(mass_numerator=numerator.tolist(),
                            accepted_yield_delta=(pair_sign @ pair_delta).tolist(),
                            normalization={k: (signs[v] @ delta[v]).tolist() for k, v in selections.items()})
    return result


def ratio_samples(parts, numerator, denominator, draws):
    n = np.stack([numerator(p) for p in parts])
    d = np.array([denominator(p) for p in parts])
    value = n.sum(axis=0) / d.sum()
    if len(parts) < 2:
        return value, None, None
    jack = (n.sum(axis=0) - n) / (d.sum() - d)[:, None]
    boot = (draws @ n) / (draws @ d)[:, None]
    return value, jack, boot


def jack_se(replicas):
    return np.std(replicas, axis=0) * np.sqrt(len(replicas) - 1)


def metric_summary(value, jack, boot):
    out = {"value": float(value)}
    if jack is not None:
        out["file_jackknife_se"] = float(jack_se(jack))
        out["file_bootstrap_95"] = np.quantile(boot, [0.025, 0.975]).tolist()
    return out


def metric(samples, reference, group, kind):
    if samples is None:
        return None
    x, r = samples[..., group], reference[group]
    if kind == "rms":
        return np.sqrt(np.mean((x - r)**2, axis=-1))
    x = x - x.mean(axis=-1, keepdims=True)
    r = r - r.mean()
    return (x @ r) / np.sqrt((x**2).sum(axis=-1) * (r @ r))


def aggregate(parts, ref, yield_ref, nboot, seed):
    files = len(parts)
    draws = None if files < 2 else np.random.default_rng(seed).multinomial(
        files, np.full(files, 1 / files), size=nboot)
    mass = {m: ratio_samples(parts, lambda p: p[m]["mass_numerator"],
                             lambda p: p["score2_sum"], draws) for m in METHODS}
    normalization = {}
    for selection in parts[0]["muons"]:
        results = {}
        for m in METHODS:
            val, jack, _ = ratio_samples(parts, lambda p: p[m]["normalization"][selection],
                                         lambda p: p["signed_muons"][selection], draws)
            results[m] = {"per_mode": val.tolist(), "rms_c": float(np.sqrt(np.mean(val[:24]**2))),
                          "rms_all": float(np.sqrt(np.mean(val**2)))}
            if jack is not None:
                results[m]["per_mode_file_se"] = jack_se(jack).tolist()
        normalization[selection] = {"muons": sum(p["muons"][selection] for p in parts), **results}
    projections = {}
    for m, (val, jack, _) in mass.items():
        se = jack_se(jack) if jack is not None else np.array(parts[0]["event_noise"][m])
        projections[m] = {"per_mode_MeV": val.tolist(), "per_mode_se_MeV": se.tolist()}
    yields = {m: ratio_samples(parts, lambda p: p[m]["accepted_yield_delta"],
                               lambda p: p["signed_pairs"], draws) for m in METHODS}
    # The ONNX rate signature is sizeable in most c modes. It is a stronger
    # ordering/sign cross-check than tiny mass projections on a small sample.
    yield_check = {"november_onnx": yield_ref.tolist(), "groups": {}}
    for name, sl in GROUPS.items():
        current = yields["onnx"][0][sl]
        comparison = {kind: metric_summary(*[metric(v, yield_ref, sl, kind) for v in yields["onnx"]])
                      for kind in ("rms", "correlation")}
        comparison["same_sign"] = int(np.count_nonzero(current * yield_ref[sl] > 0))
        yield_check["groups"][name] = comparison
    comparisons = {}
    # Same-file flow/ONNX subtraction cancels shared MC fluctuations. This
    # separate diagnostic assumes that production ONNX has the same expectation
    # as in November. Keep the direct result available to test this assumption.
    transported = [
        None if x is None else ref["onnx"] + x - y for x, y in zip(mass["flow"], mass["onnx"])
    ]
    control = {"per_mode_MeV": transported[0].tolist(), "groups": {}}
    if transported[1] is not None:
        control["per_mode_file_se_MeV"] = jack_se(transported[1]).tolist()
    for name, r in ref.items():
        comparisons[name] = {}
        for label, sl in GROUPS.items():
            result = {}
            for kind in ("rms", "correlation"):
                metrics = {m: [metric(v, r, sl, kind) for v in mass[m]] for m in METHODS}
                for m in METHODS:
                    result.setdefault(m, {})[kind] = metric_summary(*metrics[m])
                diff = [None if x is None else x - y for x, y in zip(metrics["flow"], metrics["onnx"])]
                result["flow_minus_onnx_" + kind] = metric_summary(*diff)
                if name == "brute10":
                    anchored = [metric(v, r, sl, kind) for v in transported]
                    anchor_group = control["groups"].setdefault(label, {})
                    anchor_group[kind] = metric_summary(*anchored)
                    baseline = metric(ref["onnx"], r, sl, kind)
                    anchor_group["november_onnx_" + kind] = float(baseline)
                    anchor_group["change_from_november_onnx_" + kind] = metric_summary(
                        *[None if v is None else v - baseline for v in anchored]
                    )
            for m in METHODS:
                val = mass[m][0][sl]
                se = np.asarray(projections[m]["per_mode_se_MeV"])[sl]
                noise_squared = float(np.mean(se**2))
                result[m].update(
                    estimated_noise_mean_square_MeV2=noise_squared,
                    noise_subtracted_mean_square_difference_MeV2=float(np.mean((val - r[sl])**2) - noise_squared),
                    same_sign=int(np.count_nonzero(val * r[sl] > 0)),
                    modes=len(val), within_one_se=int(np.count_nonzero(abs(val - r[sl]) <= se)),
                    beyond_two_se=np.arange(72)[sl][abs(val - r[sl]) > 2 * se].tolist(),
                    opposite_sign_resolved_at_two_se=np.arange(72)[sl][
                        (val * r[sl] < 0) & (abs(val) > 2 * se)].tolist(),
                )
            comparisons[name][label] = result
    return dict(n_files=files, selected_pairs=sum(p["pairs"] for p in parts),
                signed_pairs=sum(p["signed_pairs"] for p in parts), normalization=normalization,
                paired_november_onnx_control=control,
                projections=projections, reference_projections={k: v.tolist() for k, v in ref.items()},
                comparison=comparisons,
                accepted_yield_relative={m: yields[m][0].tolist() for m in METHODS},
                onnx_yield_signature=yield_check,
                uncertainty="Delete-one-Nano-file jackknife and paired percentile file bootstrap "
                            "conditional on the fixed, overlapping November sample. Mode counts "
                            "are descriptive and unadjusted for multiple tests. Single-file per-mode "
                            "SE uses signed event-level Poisson influences.", bootstrap_seed=seed,
                bootstrap_draws=nboot if draws is not None else 0)


def process_completed(args, ext, score, ref, yield_ref, reference_count, version, previous):
    parts, used, missing = [], [], []
    for i in range(args.first, args.last + 1):
        inputs = list((args.study / "inputs").glob(f"NanoV9MCPostVFP_{i}_*.npz"))
        if len(inputs) > 1:
            raise ValueError(f"Ambiguous source file index {i}: {inputs}")
        if inputs:
            source = inputs[0]
            cache = ext / "cache" / (source.stem + ".root")
            if i == 4 and not cache.is_file():
                cache = args.study / "cache/z4.root"
            onnx = args.study / "onnx_validation.npz" if i == 4 else ext / "onnx" / source.name
        if not inputs or not cache.is_file() or not onnx.is_file():
            if args.available or args.follow:
                missing.append(i)
                continue
            raise FileNotFoundError(f"Missing source or completed weight cache for {i}")
        part_path = ext / "score_parts" / (source.stem + ".json")
        stamp = {"code_and_score": version, "inputs": [
            [str(x), x.stat().st_size, x.stat().st_mtime_ns] for x in (source, cache, onnx)]}
        part = json.loads(part_path.read_text()) if part_path.exists() else {}
        if part.get("provenance") != stamp:
            part = extract_part(source, cache, onnx, score)
            part["provenance"] = stamp
            write_json(part_path, part)
        parts.append(part)
        used.append(i)
    current = [p["provenance"] for p in parts]
    if args.follow and current == previous:
        return missing, current
    if not parts:
        raise ValueError("No complete files to analyze")
    if len({p["source_uuid"] for p in parts}) != len(parts) or len({p["checkpoint_sha256"] for p in parts}) != 1:
        raise ValueError("Duplicate source UUID or inconsistent model checkpoint")
    result = aggregate(parts, ref, yield_ref, args.bootstrap, 20261204)
    result.update(files=used, pending_files=missing, reference_nominal_yield=reference_count,
                  checkpoint_sha256=parts[0]["checkpoint_sha256"], reference_hist=str(args.histfile),
                  score_tensor=str(args.tensorfile), verified_archive=str(args.archive))
    write_json(args.output or ext / "score_aggregate.json", result)
    r = result["comparison"]["brute10"]["c"]
    print(json.dumps(dict(files=used, accepted_pairs=result["selected_pairs"], c_rms=r["flow_minus_onnx_rms"],
                          flow=r["flow"], onnx=r["onnx"], pending=missing), indent=2), flush=True)
    return missing, current


def main():
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--study", type=Path, required=True)
    p.add_argument("--first", type=int, default=4)
    p.add_argument("--last", type=int, default=35)
    p.add_argument("--available", action="store_true", help="aggregate files with complete input and both weight sets")
    p.add_argument("--follow", action="store_true", help="update results as files arrive and exit after all requested files")
    p.add_argument("--output", type=Path, help="default <study>/extended/score_aggregate.json")
    p.add_argument("--histfile", type=Path, default=NOV_HIST)
    p.add_argument("--tensorfile", type=Path, default=MASS_TENSOR)
    p.add_argument("--archive", type=Path, default=NOV_TABLE)
    p.add_argument("--bootstrap", type=int, default=2000)
    args = p.parse_args()
    if args.first < 4 or args.first > args.last or args.bootstrap < 2:
        p.error("Expected 4 <= first <= last and bootstrap >= 2")
    ext = args.study / "extended"
    score, ref, yield_ref, reference_count = november_reference(args.histfile, args.tensorfile, args.archive)
    version = hashlib.sha256(score.tobytes() + Path(__file__).read_bytes()
                             + Path(__file__).with_name("muon_flow_cache_closure.py").read_bytes()).hexdigest()
    previous = []
    while True:
        missing, previous = process_completed(args, ext, score, ref, yield_ref, reference_count, version, previous)
        if not args.follow or not missing:
            break
        time.sleep(30)


if __name__ == "__main__":
    main()
