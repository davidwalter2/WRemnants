"""Change only Z training statistics. The support bounds and 32 test files stay fixed.

run_z_training_size.sh creates and trains the larger model. Then run the cache
stage on disjoint file ranges. The original hybrid closure and mass scripts
accept the new output directory and read the same nominal, ONNX and object
controls from the original study.
"""
import argparse
from concurrent.futures import ThreadPoolExecutor
import hashlib
import json
from pathlib import Path

import numpy as np

from muon_flow_hybrid_resolution import make_cache, shard, support_mask
from muon_flow_hybrid_closure import part
from muon_flow_score_ensemble import GROUPS, MASS_TENSOR, NOV_HIST, NOV_TABLE, november_reference, write_json


def training_shards(pilot, followup):
    from muon_flow_cache import write_training_shard

    out = followup / "training"
    ids, counts = [], []
    for i in (1, 2, 3, *range(100, 113)):
        path = shard(pilot if i < 4 else out, i)
        with np.load(path) as d:
            meta = json.loads(str(d["metadata"]))
            ids.append(meta["source_uuid"])
            counts.append(dict(number=i, source_path=meta["source_path"], uuid=ids[-1],
                               events=meta["source_entries"], muons=len(d["pt"])))
            if i >= 100:
                write_training_shard(d, out / "train" / f"z{i}.arrow")
    testing = set()
    for i in range(4, 36):
        with np.load(shard(pilot, i)) as d:
            testing.add(str(d["source_uuid"]))
    if len(testing) != 32 or len(set(ids)) != 16 or testing.intersection(ids):
        raise ValueError("Overlapping or duplicate evaluation and training files")
    bounds = json.loads((followup / "tails/support.json").read_text())
    write_json(out / "support.json", bounds)
    write_json(out / "training_inputs.json", dict(training=counts, evaluation_uuids=sorted(testing),
               matched_muons=sum(x["muons"] for x in counts), events=sum(x["events"] for x in counts)))


def ratio_replicas(numerators, denominators):
    n = np.array(numerators)
    d = np.array(denominators)
    total = n.sum(axis=0)
    return np.vstack([total / d.sum(), (total - n) / (d.sum() - d)[:, None]])


def comparison(small, large):
    diff = large - small
    return dict(three=float(small[0]), sixteen=float(large[0]), change=float(diff[0]),
                paired_file_se=float(diff[1:].std() * np.sqrt(len(diff) - 2)))


def by_weight_sign(pilot, followup):
    """For the existing loose check, resolve possible signed/unsigned mismatch.

    The original trainer fits absolute generator weights. A sample with
    negative event weights can have a different signed residual even if its
    unsigned residual closes. Unsupported weights equal one for this count.
    """
    stats = {}
    for i in range(4, 36):
        source = shard(pilot, i)
        with np.load(source) as d:
            loose = d["closure_loose"].astype(bool)
            _, start, counts = np.unique(d["entry"][loose], return_index=True, return_counts=True)
            loose[loose] = np.arange(counts.sum()) - np.repeat(start, counts) < 2
            signs = np.sign(d["gen_weight"])
            uid = str(d["source_uuid"])
        for model, path in (("three", followup/"tails"), ("sixteen", followup/"training")):
            with np.load(path/"conditional_cache"/source.name) as f:
                np.testing.assert_equal(str(f["source_uuid"]), uid)
                rows, ratios = f["rows"], f["weight"].astype(float)
            delta = ratios - 1.
            for region, mask in (("all", np.ones_like(loose)), ("loose", loose)):
                estimates = stats.setdefault(region, {}).setdefault(model, {})
                for label, s in (("positive", 1), ("negative", -1)):
                    sel = mask & (signs == s)
                    estimates.setdefault(label, []).append((sel.sum(), delta[sel[rows]].sum(axis=0)))
    doc = {}
    for region, models in stats.items():
        doc[region] = {}
        for model, signs in models.items():
            pos, neg = [[r[1] for r in signs[s]] for s in ("positive", "negative")]
            p, n = [np.array([r[0] for r in signs[s]]) for s in ("positive", "negative")]
            positive, negative = ratio_replicas(pos, p), ratio_replicas(neg, n)
            unsigned = ratio_replicas(np.array(pos) + neg, p + n)
            signed = ratio_replicas(np.array(pos) - neg, p - n)
            def format_values(v):
                return {k: float(np.sqrt(np.mean(v[0, sl]**2))) for k, sl in GROUPS.items()}
            item = dict(positive=format_values(positive), negative=format_values(negative),
                        unsigned=format_values(unsigned), signed=format_values(signed),
                        n_positive=int(p.sum()), n_negative=int(n.sum()))
            item["signed_minus_unsigned_rms"] = {}
            for k, sl in GROUPS.items():
                delta = np.sqrt(np.mean(signed[:, sl]**2, axis=1)) - np.sqrt(np.mean(unsigned[:, sl]**2, axis=1))
                item["signed_minus_unsigned_rms"][k] = dict(
                    difference=float(delta[0]), paired_file_se=float(delta[1:].std() * np.sqrt(len(delta)-2)))
            doc[region][model] = item
    return doc


def heldout_density(pilot, followup):
    """Score both nominal unsmeared PDFs in physical coordinates on identical data."""
    import torch
    from muon_flow_cache import load_density, prepare_inputs

    locations = (pilot/"train/model/flow.pt", followup/"training/train/model/flow.pt")
    models = [load_density(p, "cuda") for p in locations]
    if models[0][1] != models[1][1]:
        raise ValueError("Model conditioning variables differ")
    names = models[0][1]
    bounds = json.loads((followup/"tails/support.json").read_text())["raw_bounds"]
    stats = {"gen_range": [], "qualified": []}
    for i in range(4, 36):
        with np.load(shard(pilot, i)) as f:
            d = {k: f[k] for k in ("eta", "phi", "charge", "raw_pt", "gen_eta", "gen_phi",
                                   "gen_pt", "gen_charge", "gen_weight", "muon_source")}
        d["pt"] = d["raw_pt"]
        q, _, angles, ctx = prepare_inputs(d, names)
        x = np.column_stack([q-1, angles])
        likelihoods = []
        for wrapper, _ in models:
            with torch.inference_mode():
                vals = []
                for offset in range(0, len(x), 8192):
                    sl = slice(offset, offset + 8192)
                    v = wrapper.log_density(torch.as_tensor(x[sl], device="cuda", dtype=torch.float64),
                                            torch.as_tensor(ctx[sl], device="cuda", dtype=torch.float64))
                    vals.append(v.cpu().numpy())
                likelihoods.append(np.concatenate(vals))
        a,b = likelihoods
        gen = (d["gen_pt"] > 2) & (d["gen_pt"] < 200) & (np.abs(d["gen_eta"]) < 2.5) & (d["gen_weight"] != 0)
        for key, mask in (("gen_range", gen), ("qualified", gen & support_mask(d, bounds))):
            if not np.isfinite(a[mask]).all() or not np.isfinite(b[mask]).all():
                raise ValueError("Nonfinite log density")
            stats[key].append((int(mask.sum()), -a[mask].sum(), -b[mask].sum(),
                               int((b[mask] > a[mask]).sum())))
    doc = {}
    for name, per_file in stats.items():
        count, old, new, improved = np.array(per_file).T
        a = ratio_replicas(old[:,None], count)[:,0]
        b = ratio_replicas(new[:,None], count)[:,0]
        doc[name] = dict(muons=int(count.sum()), NLL_nats_per_muon=comparison(a,b),
                         fraction_with_higher_new_density=float(improved.sum()/count.sum()))
    write_json(followup/"training/common_heldout_density.json", doc)


def compare(pilot, followup, include_weight_sign=True):
    small, large = followup / "tails", followup / "training"
    new_hash = hashlib.sha256((large / "train/model/flow.pt").read_bytes()).hexdigest()
    score, refs, _, _ = november_reference(NOV_HIST, MASS_TENSOR, NOV_TABLE)
    score = score.ravel()
    spectra = [[], []]
    leg_norms = [{}, {}]
    den_leg, den_shape, ids, onnx = {}, [], [], []
    for i in range(4, 36):
        name = f"file_{i:02d}.npz"
        source = shard(pilot, i)
        with np.load(large / "conditional_cache" / source.name) as f:
            np.testing.assert_equal(str(f["checkpoint_sha256"]), new_hash)
            uid = str(f["source_uuid"])
            ids.append(uid)
        with np.load(pilot / "extended/hybrid_fit/signed_spectra" / name) as f:
            np.testing.assert_equal(str(f["source_uuid"]), uid)
            nominal = f["nominal"]
            onnx.append(100 * score @ f["onnx"])
            den_shape.append(nominal @ score**2)
        for j, folder in enumerate((small, large)):
            with np.load(folder / "parts" / name) as f:
                np.testing.assert_equal(str(f["source_uuid"]), uid)
                np.testing.assert_array_equal(f["nominal"], nominal)
                spectra[j].append(100 * score @ f["hybrid"])
                for sel in ("loose", "qualified", "qualified_nohit", "qualified_high_pt"):
                    leg_norms[j].setdefault(sel, []).append(f["norm_" + sel])
                    if j == 0:
                        den_leg.setdefault(sel, []).append(float(f["den_" + sel]))
                    else:
                        np.testing.assert_equal(f["den_" + sel], den_leg[sel][-1])
    if len(set(ids)) != 32:
        raise ValueError("Repeated source UUID in validation")
    results = dict(validation_uuids=ids, checkpoint_sha256=new_hash, normalization={}, scores={})
    for sel, den in den_leg.items():
        x, y = [ratio_replicas(n[sel], den) for n in leg_norms]
        rms = lambda z: np.sqrt(np.mean(z**2, axis=1))
        results["normalization"][sel] = {k: comparison(rms(x[:, sl]), rms(y[:, sl])) for k, sl in GROUPS.items()}
        results["normalization"][sel]["per_mode_change"] = (y - x)[0].tolist()
        results["normalization"][sel]["per_mode_change_se"] = (np.std((y-x)[1:], axis=0) * np.sqrt(31)).tolist()
    x, y = [ratio_replicas(n, den_shape) for n in spectra]
    baseline = ratio_replicas(onnx, den_shape)
    for method, a, b in (("direct", x, y), ("anchored", x - baseline + refs["onnx"], y - baseline + refs["onnx"])):
        doc = {}
        for name, sl in GROUPS.items():
            def metrics(v, r):
                v = v[:, sl]
                centered = v - v.mean(axis=1, keepdims=True)
                ref = r - r.mean()
                corr = (centered @ ref) / (np.linalg.norm(centered, axis=1) * np.linalg.norm(ref))
                return np.sqrt(np.mean((v - r)**2, axis=1)), corr
            summary = {}
            for refkey, errkey, corrkey in (("brute10", "rms_to_brute10_MeV", "correlation"),
                                            ("brute", "rms_to_brute1_MeV", "correlation_to_brute1")):
                err3, corr3 = metrics(a, refs[refkey][sl])
                err16, corr16 = metrics(b, refs[refkey][sl])
                summary[errkey] = comparison(err3, err16)
                summary[corrkey] = comparison(corr3, corr16)
            doc[name] = summary
        doc["sixteen_per_mode_MeV"] = b[0].tolist()
        results["scores"][method] = doc
    write_json(large / "paired_core.json", results)
    if include_weight_sign:
        results["by_generator_weight_sign"] = by_weight_sign(pilot, followup)
        write_json(large / "paired_comparison.json", results)


def compare_fits(pilot, followup):
    original = json.loads((pilot / "extended/hybrid_fit/summary.json").read_text())["fits"]
    by_model = [json.loads((followup / folder / "mass_fit/summary.json").read_text())["fits"]
                for folder in ("tails", "training")]
    keys = ["corrected", *[f"corrected_drop{i}" for i in range(4)]]
    m3, m16 = [np.array([doc[k]["mass_MeV"] for k in keys]) for doc in by_model]
    base = original["baseline"]["mass_MeV"]
    result = dict(three_MeV=m3[0], sixteen_MeV=m16[0], november_onnx_MeV=base,
                  change_from_three_MeV=float(m16[0]-m3[0]),
                  change_from_three_file_jackknife_se_MeV=float(np.std((m16-m3)[1:])*np.sqrt(3)),
                  change_from_onnx_MeV=float(m16[0]-base),
                  change_from_onnx_file_jackknife_se_MeV=float(np.std(m16[1:])*np.sqrt(3)))
    write_json(followup / "training/paired_mass.json", result)


def main():
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("action", choices=("shards", "cache", "compare", "compare-fits", "density"))
    p.add_argument("--study", type=Path, required=True)
    p.add_argument("--first", type=int, default=4)
    p.add_argument("--last", type=int, default=35)
    p.add_argument("--stride", type=int, default=1)
    p.add_argument("--skip-weight-sign", action="store_true", help="report core comparisons from per-file spectra only")
    args = p.parse_args()
    pilot = args.study.parent / "261204_flowPilot"
    out = args.study / "training"
    if args.action == "shards":
        training_shards(pilot, args.study)
        return
    if args.action == "compare":
        compare(pilot, args.study, include_weight_sign=not args.skip_weight_sign)
        return
    if args.action == "compare-fits":
        compare_fits(pilot, args.study)
        return
    if args.action == "density":
        heldout_density(pilot, args.study)
        return
    bounds = json.loads((out / "support.json").read_text())["raw_bounds"]
    with ThreadPoolExecutor(max_workers=1) as cpu:
        future = None
        for i in range(args.first, args.last + 1, args.stride):
            make_cache(pilot, out, i, bounds, "cuda", checkpoint=out / "train/model/flow.pt")
            if future is not None:
                future.result()
            future = cpu.submit(part, pilot, out, i, bounds)
        if future is not None:
            future.result()


if __name__ == "__main__":
    main()
