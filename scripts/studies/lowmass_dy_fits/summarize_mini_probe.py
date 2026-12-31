#!/usr/bin/env python3
"""Summarize targeted MiniAOD examples without making track-truth claims."""
import argparse
import json
import math
from pathlib import Path


def distance(a, b):
    dp = math.atan2(math.sin(a["phi"] - b["phi"]), math.cos(a["phi"] - b["phi"]))
    return math.hypot(a["eta"] - b["eta"], dp)


def relpt(a, b):
    return abs(a["pt"] / b["pt"] - 1) if b["pt"] > 0 else float("inf")


def compatible(candidate, gen):
    return candidate["charge"] == gen["charge"] and distance(candidate, gen) < .1 and relpt(candidate, gen) < .5


def same_stored_kinematics(a, b):
    # Nano mantissa reduction prevents exact floating-point equality.
    return a["charge"] == b["charge"] and distance(a, b) < .001 and relpt(a, b) < .001


def compact(candidate, gen):
    keep = {name: candidate[name] for name in ("index", "label", "pt", "eta", "phi", "charge", "pdgId",
            "hasTrackDetails", "trackHighPurity", "isGlobalMuon", "isTrackerMuon", "isStandAloneMuon",
            "isPFMuon", "isLooseMuon", "isMediumMuon", "tracks", "numberOfMatches", "numberOfMatchedStations",
            "nanoStorageIDs", "passesNanoStorageCut", "field_error") if name in candidate}
    keep.update(deltaR=distance(candidate, gen), relative_pt_difference=relpt(candidate, gen))
    return keep


def summarize(row):
    request = row["request"]
    result = {name: request[name] for name in ("run", "lumi", "event", "selection_labels", "diagnostics",
              "gen_muons", "nano_muons", "mini_url", "mini_manifest", "snapshot", "snapshot_entry")}
    result["status"] = row["status"]
    if row["status"] != "ok":
        result["error"] = row.get("error", "event not found")
        return result
    products = {product["label"]: product for product in row["products"]}
    result["product_status"] = {name: product["status"] for name, product in products.items()}
    if any(product["status"] != "ok" for product in products.values()):
        result["errors"] = row["products"]
        return result
    result["legs"] = {}
    candidate_sets = []
    selected_index = request["diagnostics"]["selectedIndex"]
    for gen_index, gen in enumerate(request["gen_muons"]):
        muons = products["slimmedMuons"]["matches_by_gen_muon"][gen_index]
        same_charge_muons = [m for m in muons if m["charge"] == gen["charge"]]
        compatible_muons = [m for m in muons if compatible(m, gen)]
        charged = [dict(c, label=name) for name in ("packedPFCandidates", "lostTracks")
                   for c in products[name]["matches_by_gen_muon"][gen_index]
                   if c["charge"] != 0 and c.get("hasTrackDetails")]
        charged.sort(key=lambda c: distance(c, gen))
        same_charge_tracks = [c for c in charged if c["charge"] == gen["charge"]]
        compatible_tracks = [c for c in charged if compatible(c, gen)]
        candidate_sets.append(compatible_tracks)
        mini_matches = []
        for muon in compatible_muons:
            item = compact(muon, gen)
            item["raw_nano_matches"] = [i for i, nano in enumerate(request["nano_muons"])
                                         if same_stored_kinematics(muon, nano)]
            item["matches_selected_nano_tag"] = selected_index in item["raw_nano_matches"]
            item["consistent_with_nano_storage_pruning"] = (
                not item["raw_nano_matches"] and muon.get("passesNanoStorageCut") is False)
            mini_matches.append(item)
        result["legs"][gen["role"]] = {
            "nearest_same_charge_minimuon": compact(same_charge_muons[0], gen) if same_charge_muons else None,
            "compatible_minimuons": mini_matches,
            "nearest_same_charge_candidate_with_track_details": compact(same_charge_tracks[0], gen) if same_charge_tracks else None,
            "compatible_charged_candidates_with_track_details": [compact(c, gen) for c in compatible_tracks],
            "compatible_raw_nano_indices": [i for i, nano in enumerate(request["nano_muons"]) if compatible(nano, gen)],
            "additional_compatible_raw_nano_indices": [i for i, nano in enumerate(request["nano_muons"])
                                                        if i != selected_index and compatible(nano, gen)],
        }
    all_muons = {muon["index"]: muon for cone in products["slimmedMuons"]["matches_by_gen_muon"] for muon in cone}
    result["muon_track_components"] = []
    result["cross_leg_track_component_candidates"] = []
    for index, muon in sorted(all_muons.items()):
        item = {"muon_index": index, "muon_pt": muon["pt"], "muon_charge": muon["charge"],
                "isGlobalMuon": muon["isGlobalMuon"], "isTrackerMuon": muon["isTrackerMuon"],
                "isStandAloneMuon": muon["isStandAloneMuon"], "tracks": {}}
        item["raw_nano_matches"] = [i for i, nano in enumerate(request["nano_muons"])
                                     if same_stored_kinematics(muon, nano)]
        item["matches_selected_nano_tag"] = selected_index in item["raw_nano_matches"]
        for name, track in muon.get("tracks", {}).items():
            item["tracks"][name] = dict(track)
            if track["status"] == "available":
                item["tracks"][name]["gen_comparisons"] = [
                    {"role": gen["role"], "deltaR": distance(track, gen),
                     "relative_pt_difference": relpt(track, gen),
                     "same_charge": track["charge"] == gen["charge"], "compatible": compatible(track, gen)}
                    for gen in request["gen_muons"]]
        associations = [(name, comparison["role"]) for name, track in item["tracks"].items()
                        for comparison in track.get("gen_comparisons", []) if comparison["compatible"]]
        pairs = [(left, right) for i, left in enumerate(associations) for right in associations[i+1:]
                 if left[0] != right[0] and left[1] != right[1]]
        if pairs:
            result["cross_leg_track_component_candidates"].append({"muon_index": index, "component_role_pairs": pairs,
                "interpretation": "Different track components of one stored muon are kinematically compatible with "
                                  "different generated legs. This supports possible muon-system cross-association; "
                                  "it does not establish shared-hit truth or tracker-track merging."})
        result["muon_track_components"].append(item)
    if request["diagnostics"].get("tagChargeFlip"):
        result["role_warning"] = ("Snapshot tag/partner labels follow the charge-blind raw Nano generator association; "
                                  "the selected corrected/inner-track leg may correspond to the other generated muon. "
                                  "Compare each component to both generator legs.")
    result["shared_cone_candidate_indices"] = {
        name: sorted(set(c["index"] for c in product["matches_by_gen_muon"][0]) &
                     set(c["index"] for c in product["matches_by_gen_muon"][1]))
        for name, product in products.items() if len(product["matches_by_gen_muon"]) == 2}
    result["distinct_compatible_charged_candidate_representations_for_both_legs"] = (
        len(candidate_sets) == 2 and any(
            (a["label"], a["index"]) != (b["label"], b["index"]) and not same_stored_kinematics(a, b)
            for a in candidate_sets[0] for b in candidate_sets[1]))
    # No sum of cone counts or packed/lost counts is used as a physical-track count.
    return result


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--candidates", type=Path, action="append", required=True)
    parser.add_argument("--output", type=Path, required=True)
    args = parser.parse_args()
    rows, source_results = [], []
    for path in args.candidates:
        manifest = json.loads(path.read_text())
        for group in manifest["groups"]:
            source_results.append(group["results"])
            report = json.loads(Path(group["results"]).read_text())
            if report.get("input_error"):
                raise RuntimeError(report["input_error"])
            assert len(report["events"]) == group["events"]
            rows.extend(summarize(row) for row in report["events"])
    output = {
        "scope": "Deliberately selected illustrative events; no efficiency or merging-rate estimate",
        "source_candidate_manifests": [str(p) for p in args.candidates], "source_results": source_results,
        "compatibility": "same charge, deltaR<0.1, relative pT difference<0.5; geometric compatibility is not a truth association",
        "raw_nano_identity_tolerance": "same charge, deltaR<0.001 and relative pT difference<0.001 (allows mantissa reduction)",
        "track_identity": "collection/index identifies a stored candidate; cone occurrences are never counted independently. "
                          "No embedded-track Ref ProductID/key identity is assumed. No sum across packed/lost collections "
                          "is interpreted as a physical-track count.",
        "limitations": ["MiniAOD also filters muons and tracks; an absent stored candidate does not prove a reconstruction failure.",
                        "hasTrackDetails means retained packed track information, not whether the particle ever had a track.",
                        "Inner/outer/global track status distinguishes null, unavailable, available and error.",
                        "Compatible charged candidates and separate inner-track parameter sets do not establish shared-hit truth or merging.",
                        "Muon best-p4 absence is not absence of inner/outer/global components; each component is compared to both generated legs.",
                        "A MiniMuon absent from raw Nano with a failing exact storage cut supports Nano pruning; absent genPartIdx alone does not."],
        "events": rows, "event_count": len(rows),
    }
    args.output.write_text(json.dumps(output, indent=2, allow_nan=False) + "\n")
    print(json.dumps({"events": len(rows), "output": str(args.output)}, indent=2))


if __name__ == "__main__":
    main()
