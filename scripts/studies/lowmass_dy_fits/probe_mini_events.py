#!/usr/bin/env python
"""Inspect specified MiniAOD events with CMSSW FWLite (Python 2.7 or 3).

Input JSON is a list, or {"events": [...]}, with entries of the form
{"run": 1, "lumi": 320251, "event": 123,
 "gen_muons": [{"pt": 4., "eta": 0.1, "phi": 0.2, "charge": -1}] }.

Only requested event IDs are read; FWLite's event index performs the lookup.
The radius selects nearby candidates without a charge, ID or momentum cut.
Missing products/fields remain explicit errors; they are never empty matches.
"""
from __future__ import print_function

import argparse
import datetime
import json
import math
import sys


def describe_track(track):
    if not track.isNonnull():
        return {"status": "absent"}
    if not track.isAvailable():
        return {"status": "unavailable"}
    try:
        hits = track.hitPattern()
        return {"status": "available", "pt": float(track.pt()), "eta": float(track.eta()),
                "phi": float(track.phi()), "charge": int(track.charge()),
                "numberOfValidHits": int(track.numberOfValidHits()),
                "numberOfValidPixelHits": int(hits.numberOfValidPixelHits()),
                "numberOfValidMuonHits": int(hits.numberOfValidMuonHits()),
                "trackerLayersWithMeasurement": int(hits.trackerLayersWithMeasurement()),
                "highPurity": bool(track.quality(track.qualityByName("highPurity")))}
    except Exception as error:
        return {"status": "error", "error": str(error)}


def dr2(candidate, gen):
    dphi = math.atan2(math.sin(float(candidate.phi()) - gen["phi"]),
                      math.cos(float(candidate.phi()) - gen["phi"]))
    return (float(candidate.eta()) - gen["eta"]) ** 2 + dphi ** 2


def describe(candidate, index, is_muon):
    row = {"index": index, "pt": float(candidate.pt()),
           "eta": float(candidate.eta()), "phi": float(candidate.phi()),
           "charge": int(candidate.charge()), "pdgId": int(candidate.pdgId())}
    try:
        if is_muon:
            track = candidate.innerTrack()
            row["hasTrackDetails"] = bool(track.isNonnull() and track.isAvailable())
            row["trackHighPurity"] = (bool(track.quality(track.qualityByName("highPurity")))
                                       if row["hasTrackDetails"] else None)
            row["trackDetailsDefinition"] = "available innerTrack"
            for name in ("isGlobalMuon", "isTrackerMuon", "isStandAloneMuon",
                         "isPFMuon", "isLooseMuon", "isMediumMuon"):
                row[name] = bool(getattr(candidate, name)())
            row["tracks"] = {name: describe_track(getattr(candidate, name)())
                             for name in ("innerTrack", "outerTrack", "globalTrack")}
            row["numberOfMatches"] = int(candidate.numberOfMatches())
            row["numberOfMatchedStations"] = int(candidate.numberOfMatchedStations())
            import ROOT
            row["nanoStorageIDs"] = {name: bool(candidate.passed(getattr(ROOT.reco.Muon, name)))
                                      for name in ("CutBasedIdLoose", "SoftCutBasedId", "SoftMvaId",
                                                   "CutBasedIdGlobalHighPt", "CutBasedIdTrkHighPt")}
            row["passesNanoStorageCut"] = (row["pt"] > 15 or
                                            (row["pt"] > 3 and any(row["nanoStorageIDs"].values())))
        else:
            row["hasTrackDetails"] = bool(candidate.hasTrackDetails())
            row["trackHighPurity"] = bool(candidate.trackHighPurity())
            row["trackDetailsDefinition"] = "PackedCandidate.hasTrackDetails"
    except Exception as error:
        row["field_error"] = str(error)
    return row


def product_summary(events, Handle, label, typename, gen_muons, radius):
    handle = Handle(typename)
    try:
        if not events.getByLabel(label, handle) or not handle.isValid():
            return {"status": "missing_product", "label": label, "type": typename}
        product = handle.product()
        matches = [[] for _ in gen_muons]
        for index, candidate in enumerate(product):
            distances = [dr2(candidate, gen) for gen in gen_muons]
            if not any(distance < radius ** 2 for distance in distances):
                continue
            row = describe(candidate, index, label == "slimmedMuons")
            for gen_index, distance in enumerate(distances):
                if distance < radius ** 2:
                    match = dict(row, deltaR=math.sqrt(distance))
                    matches[gen_index].append(match)
        for rows in matches:
            rows.sort(key=lambda row: row["deltaR"])
        return {"status": "ok", "label": label, "type": typename,
                "size": len(product), "matches_by_gen_muon": matches}
    except Exception as error:
        return {"status": "product_error", "label": label,
                "type": typename, "error": str(error)}


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--input", action="append", required=True,
                        help="Repeat for the few MiniAOD files containing requested IDs")
    parser.add_argument("--requests", help="JSON event IDs and generator directions")
    parser.add_argument("--output", required=True)
    parser.add_argument("--radius", type=float, default=0.2)
    parser.add_argument("--metadata-only", action="store_true")
    args = parser.parse_args()
    if not args.metadata_only and not args.requests:
        parser.error("--requests is required unless --metadata-only")
    if args.radius <= 0:
        parser.error("--radius must be positive")
    requests = []
    if args.requests:
        with open(args.requests) as source:
            requests = json.load(source)
        if isinstance(requests, dict):
            requests = requests["events"]
        for request in requests:
            for key in ("run", "lumi", "event"):
                request[key] = int(request[key])
            if not request.get("gen_muons"):
                parser.error("Each event must supply gen_muons")
            for gen in request["gen_muons"]:
                for key in ("eta", "phi"):
                    gen[key] = float(gen[key])
                    if math.isnan(gen[key]) or math.isinf(gen[key]):
                        parser.error("Generator directions must be finite")

    import ROOT
    ROOT.gROOT.SetBatch(True)
    from DataFormats.FWLite import Events, Handle

    report = {"input_files": args.input, "requests_file": args.requests,
              "utc": datetime.datetime.utcnow().isoformat() + "Z",
              "radius": args.radius, "lookup": "indexed run/lumi/event; no event loop",
              "metadata_only": args.metadata_only, "events": [],
              "interpretation": "No nearby stored candidate is not proof of no reco track: "
              "MiniAOD also applies storage selections. Geometric matches are candidates, "
              "not truth associations; a candidate may appear near both generator muons."}
    status = 0
    try:
        events = Events(args.input)
        report["file_entries"] = int(events.size())  # Initializes FWLite and its file index.
        report["first_file_products"] = [
            {"module": str(branch.moduleLabel()), "instance": str(branch.productInstanceName()),
             "process": str(branch.processName()), "class": str(branch.className())}
            for branch in events.object().getBranchDescriptions()
            if str(branch.moduleLabel()) in ("slimmedMuons", "packedPFCandidates", "lostTracks",
                                             "generalTracks", "prunedGenParticles")]
        for request in requests if not args.metadata_only else []:
            row = {"request": request}
            try:
                found = bool(events.object().to(request["run"], request["lumi"], request["event"]))
                if not found:
                    row["status"] = "event_not_found"
                    status = 2
                else:
                    aux = events.eventAuxiliary()
                    actual = {"run": int(aux.run()), "lumi": int(aux.luminosityBlock()),
                              "event": int(aux.event())}
                    row["actual_id"] = actual
                    row["source_file"] = str(events.object().getTFile().GetName())
                    if any(actual[key] != request[key] for key in actual):
                        raise RuntimeError("Indexed lookup returned a different event ID")
                    row["status"] = "ok"
                    row["products"] = [product_summary(events, Handle, label, typename,
                                                          request["gen_muons"], args.radius)
                                       for label, typename in (
                                           ("slimmedMuons", "std::vector<pat::Muon>"),
                                           ("packedPFCandidates", "std::vector<pat::PackedCandidate>"),
                                           ("lostTracks", "std::vector<pat::PackedCandidate>"))]
                    if any(product["status"] != "ok" for product in row["products"]):
                        status = 2
                    if any("field_error" in match
                           for product in row["products"]
                           for matches in product.get("matches_by_gen_muon", [])
                           for match in matches):
                        status = 2
            except Exception as error:
                row.update(status="event_error", error=str(error))
                status = 2
            report["events"].append(row)
    except Exception as error:
        report["input_error"] = str(error)
        status = 2
    with open(args.output, "w") as output:
        json.dump(report, output, indent=2, sort_keys=True, allow_nan=False)
        output.write("\n")
    print("Wrote", args.output, "status", status)
    return status


if __name__ == "__main__":
    sys.exit(main())
