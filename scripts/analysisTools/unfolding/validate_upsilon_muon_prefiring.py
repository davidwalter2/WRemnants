"""Compare the mW muon prefiring maps to the native NanoAOD v9 DY weights."""
import argparse
import hashlib
import json
from pathlib import Path

import numpy as np
import uproot

from scripts.histmakers.upsilon_dy import KEY, select_dy_candidates


def order(a):
    return np.lexsort(tuple(a[k] for k in ("recoMass", "recoPt", "event", "luminosityBlock", "run")))


def read_shards(paths):
    chunks, inputs = [], []
    selections = set()
    for path in paths:
        with uproot.open(path, handler=uproot.source.file.MemmapSource) as f:
            meta = json.loads(str(f["metadata"]))
            selections.add((meta.get("barrel_only_absy"), meta.get("require_high_purity", False)))
            inputs.extend(meta["files"])
            a = f["Events"].arrays([*KEY, "pt", "mass", "weight_uncorrected", "weight", "prefireNom"], library="np")
            a["recoPt"], a["recoMass"] = a.pop("pt"), a.pop("mass")
            a["inputRawWeight"] = a["weight_uncorrected"] / meta["pb_per_signed_event"]
            chunks.append(a)
    if len(set(inputs)) != len(inputs):
        raise ValueError("Overlapping DY input shards")
    if len(selections) != 1:
        raise ValueError("Inconsistent reco selections across input DY shards")
    return inputs, {k: np.concatenate([a[k] for a in chunks]) for k in chunks[0]}, selections.pop()


def calculate(sample, paths):
    import ROOT
    from wremnants.upsilon_prefiring import define_muon_map_weights

    inputs, compact, (barrel_only_absy, require_high_purity) = read_shards(paths)
    df = ROOT.RDataFrame("Events", inputs)
    nraw = df.Count()
    df = select_dy_candidates(df, barrel_only_absy, require_high_purity=require_high_purity)
    raw_expr = "std::copysign(1.,genWeight)"
    if sample == "dy10to50":
        raw_expr += " * MEParamWeightAltSet3.at(0)"
    df = (df.Define("inputRawWeight", raw_expr).Define("category", "cand.cat")
          .Define("recoY", "cand.y").Define("recoPt", "cand.pt").Define("recoMass", "cand.mass")
          .Define("nLoose", "int(Sum(Muon_looseId))")
          .Define("pairLooseCount", "int(Muon_looseId[cand.plus]) + int(Muon_looseId[cand.minus])"))
    columns = ["Muon_eta", "Muon_pt", "Muon_phi", "Muon_charge", "Muon_looseId"]
    pair = []
    for c, t in zip(columns, ("float", "float", "float", "int", "bool")):
        label = "pair" + c
        expr = f"ROOT::RVec<{t}>{{{c}[cand.plus], {c}[cand.minus]}}"
        if c == "Muon_looseId":
            expr = "ROOT::RVec<bool>{true,true}"  # ALCARECO has no loose ID.
        df = df.Define(label, expr)
        pair.append(label)
    df, names = define_muon_map_weights(df, columns, prefix="allMuon")
    df, pair_names = define_muon_map_weights(df, pair, prefix="pairMuon")
    if names != pair_names:
        raise ValueError("mW nuisance ordering differs for the pair and full muon collection")
    native = ["L1PreFiringWeight_Muon_" + s for s in ("Nom", "StatDn", "StatUp", "SystDn", "SystUp")]
    cols = [*KEY, "category", "recoY", "recoPt", "recoMass", "pairLooseCount", "nLoose", "inputRawWeight", "genWeight",
            *native, "L1PreFiringWeight_ECAL_Nom", "allMuonNom", "pairMuonNom", "allMuonWeights", "pairMuonWeights"]
    a = df.AsNumpy(cols)
    ia, ib = order(a), order(compact)
    for key in (*KEY, "recoPt", "recoMass"):
        np.testing.assert_array_equal(a[key][ia], compact[key][ib])
    np.testing.assert_allclose(a["inputRawWeight"][ia], compact["inputRawWeight"][ib], rtol=2e-15, atol=0)
    ecal = a["L1PreFiringWeight_ECAL_Nom"].astype(float)
    np.testing.assert_allclose(ecal[ia] * a[native[0]][ia], compact["prefireNom"][ib], rtol=1e-15, atol=0)
    corrected = np.empty_like(ecal)
    corrected[ia] = compact["weight"][ib]
    yield_weight = ecal * corrected

    # A coherent product across regions is for comparison to the one stored
    # StatUp/Dn direction only. The fit uses each mW map region independently.
    weights = {"native": np.column_stack([a[k] for k in native])}
    for label in ("pairMuon", "allMuon"):
        variations = np.stack(a[label + "Weights"])
        nom = a[label + "Nom"]
        if np.any(nom <= 0) or not np.isfinite(variations).all():
            raise ValueError("Invalid mapped probability on DY validation sample")
        expected_last = ["muonL1PrefireSystDown", "muonL1PrefireSystUp"]
        if list(names[-2:]) != expected_last:
            raise ValueError(f"Unexpected systematic order: {names[-2:]}")
        stat = variations[:, :-2].reshape(len(nom), -1, 2)
        coherent = nom[:, None] * np.prod(stat / nom[:, None, None], axis=1)
        weights[label] = np.column_stack([nom, coherent, variations[:, -2:]])
    ay = np.abs(a["recoY"])
    slices = [(a["category"] == 1) & (ay < .55),
              (a["category"] == 1) & (ay >= .55) & (ay < 1.25),
              (a["category"] == 2) & (ay >= 1.25) & (ay < 2.4)]
    masks = dict(fitted=np.logical_or.reduce(slices), barrel_low=slices[0], barrel_high=slices[1], forward=slices[2])
    two = masks["fitted"] & (a["nLoose"] == 2) & (a["pairLooseCount"] == 2)
    np.testing.assert_allclose(weights["pairMuon"][two], weights["allMuon"][two], atol=1e-13, rtol=1e-13)
    results = {}
    labels = ["Nom", "StatDown", "StatUp", "SystDown", "SystUp"]
    for group, take in masks.items():
        w, selected = yield_weight[take], {k: v[take] for k, v in weights.items()}
        means = {k: np.average(v, weights=w, axis=0) for k, v in selected.items()}
        results[group] = dict(
            candidates=int(take.sum()), extra_loose_muons=int(((a["nLoose"] > a["pairLooseCount"]) & take).sum()),
            candidate_fails_loose=int(((a["pairLooseCount"] < 2) & take).sum()),
            mean_survival={k: dict(zip(labels, v.tolist())) for k,v in means.items()},
            yield_change_relative_to_stored={k: float(v[0]/means["native"][0]-1) for k,v in means.items() if k != "native"},
            discrepancy={})
        for lhs, rhs in (("pairMuon", "native"), ("allMuon", "native"), ("pairMuon", "allMuon")):
            diff = selected[lhs][:, 0] - selected[rhs][:, 0]
            results[group]["discrepancy"][f"{lhs}_minus_{rhs}"] = dict(
                mean=float(diff.mean()), rms=float(np.sqrt(np.mean(diff**2))),
                p95_abs=float(np.quantile(abs(diff), .95)), maximum_abs=float(max(abs(diff))),
                events_over_one_percent=int(np.sum(abs(diff) > .01)))
    abs_gen = np.abs(a["genWeight"])
    return dict(shards=[str(p) for p in paths], input_files=len(inputs), generated_entries=int(nraw.GetValue()),
                compact_selected=len(ia), selected_gen_weight_abs_range=[float(abs_gen.min()), float(abs_gen.max())],
                selected_gen_negative=int(np.sum(a["genWeight"] < 0)), selected_gen_zero=int(np.sum(a["genWeight"] == 0)),
                sign_times_scale_matched_compact=True, mw_nuisance_endpoints=list(names),
                results=results)


def main():
    import ROOT
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("source", type=Path, help="Corrected DY compact skims with the stored v9 prefiring")
    parser.add_argument("output", type=Path)
    parser.add_argument("--shards-per-slice", type=int, default=4)
    parser.add_argument("--threads", type=int, default=2)
    args = parser.parse_args()
    ROOT.EnableImplicitMT(args.threads)
    payload = Path("wremnants-data/data/muonSF/L1MuonPrefiringParametriations_histograms.root")
    report = {"description": "2016postVFP mW map vs v9 stored muon survival on the selected DY dimuon pair or all loose muons",
              "mean_weight": "VP-corrected signed event weight including the high-pT scale where applicable, multiplied by nominal ECAL survival",
              "stat_comparison": "All map plateau errors moved coherently for comparison with each stored Stat endpoint; fit nuisances are independent by region",
              "map_sha256": hashlib.sha256(payload.read_bytes()).hexdigest(), "samples": {}}
    for sample in ("dy2to10", "dy10to50"):
        paths = sorted(args.source.glob(f"{sample}_*of*.root"))
        if not 0 < args.shards_per_slice <= len(paths):
            raise ValueError("Invalid number of shards")
        indices = np.linspace(0, len(paths), args.shards_per_slice, endpoint=False, dtype=int)
        report["samples"][sample] = calculate(sample, [paths[i] for i in indices])
        print(sample, report["samples"][sample]["results"]["fitted"], flush=True)
    args.output.parent.mkdir(parents=True, exist_ok=True)
    args.output.write_text(json.dumps(report, indent=2, allow_nan=False) + "\n")


if __name__ == "__main__":
    main()
