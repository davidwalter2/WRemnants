#!/usr/bin/env python3
"""Select illustrative MiniAOD follow-ups from closed diagnostic ROOT snapshots.

Run in the WRemnants ROOT container on a compute host. These deliberately
selected examples cannot measure reconstruction efficiencies or merging rates.
"""
import argparse
from collections import defaultdict
import json
from pathlib import Path

import ROOT


def read_snapshot(path):
    columns = ["run", "luminosityBlock", "event"] + ["lmdy_" + name for name in (
        "directCategory", "cvhLeak", "failureMask", "pairDR", "region", "partnerGenIndex",
        "partnerPt", "partnerEta", "directCount", "partnerMatch")]
    arrays = ROOT.RDataFrame("Events", str(path)).AsNumpy(columns)
    rows = []
    for entry in range(len(arrays["event"])):
        rows.append({"run": int(arrays["run"][entry]), "lumi": int(arrays["luminosityBlock"][entry]),
                     "event": int(arrays["event"][entry]), "snapshot": str(path), "snapshot_entry": entry,
                     "diagnostics": {name.removeprefix("lmdy_"): arrays[name][entry].item()
                                     for name in columns if name.startswith("lmdy_")}})
    print(f"Read {len(rows)} scalar entries from {path}", flush=True)
    return rows


def hydrate_selected(rows):
    """Read vectors only for the selected event IDs, keeping the full scan small."""
    by_source = defaultdict(list)
    for row in rows:
        by_source[row["snapshot"]].append(row)
    for path, source_rows in by_source.items():
        hydrate_source(path, source_rows)


def hydrate_source(path, rows):
    source = ROOT.TFile.Open(str(path))
    if not source or source.IsZombie():
        raise RuntimeError(f"Cannot open {path}")
    tree = source.Get("Events")
    scalar_names = [b.GetName() for b in tree.GetListOfBranches()
                    if b.GetName().startswith("lmdy_")]
    muon_fields = [b.GetName() for b in tree.GetListOfBranches()
                   if b.GetName().startswith("Muon_")]
    for row in rows:
        entry = row["snapshot_entry"]
        if tree.GetEntry(entry) <= 0:
            raise RuntimeError(f"GetEntry failed at {path}:{entry}")
        assert (int(tree.run), int(tree.luminosityBlock), int(tree.event)) == (row["run"], row["lumi"], row["event"])
        row["nominal_weight"] = float(tree.nominal_weight)
        row["diagnostics"] = {name.removeprefix("lmdy_"): getattr(tree, name)
                              for name in scalar_names}
        row["nano_muons"] = [{name.removeprefix("Muon_"): getattr(tree, name)[index]
                               for name in muon_fields} for index in range(len(tree.Muon_pt))]
        row["gen_muons"] = []
        for role in ("tag", "partner"):
            index = int(row["diagnostics"][role + "GenIndex"])
            if index >= 0:
                pdgid = int(tree.GenPart_pdgId[index])
                row["gen_muons"].append({"role": role, "gen_index": index,
                    "pt": float(tree.GenPart_pt[index]), "eta": float(tree.GenPart_eta[index]),
                    "phi": float(tree.GenPart_phi[index]), "pdgId": pdgid,
                    "charge": -1 if pdgid > 0 else 1})
    source.Close()
    print(f"Hydrated {len(rows)} selected entries from {path}", flush=True)


def choose(rows, count, key, spread=False):
    ordered = sorted(rows, key=lambda row: (key(row), row["lumi"], row["event"]))
    if not ordered:
        return []
    if spread and len(ordered) > count and count > 1:
        return [ordered[round(i * (len(ordered) - 1) / (count - 1))] for i in range(count)]
    return ordered[:count]


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--pilot", type=Path, required=True)
    parser.add_argument("--detail", type=Path)
    parser.add_argument("--detail-only", action="store_true")
    parser.add_argument("--outdir", type=Path, required=True)
    parser.add_argument("--production", type=Path, default=Path(
        "/ceph/submit/data/user/d/david_w/MC_Production/261014_DYMM_M2to10_lps/results"))
    args = parser.parse_args()
    ROOT.gROOT.SetBatch(True)
    if args.detail_only and not args.detail:
        parser.error("--detail-only requires --detail")
    pilot = [] if args.detail_only else read_snapshot(args.pilot)
    detail = read_snapshot(args.detail) if args.detail else []
    selections, pools = {}, {}

    def add(label, rows, count, key, spread=False):
        pools[label] = len(rows)
        for row in choose(rows, count, key, spread):
            event_id = (row["run"], row["lumi"], row["event"])
            if event_id not in selections:
                selections[event_id] = dict(row, selection_labels=[])
            selections[event_id]["selection_labels"].append(label)

    diag = lambda r: r["diagnostics"]
    pairdr = lambda r: diag(r)["pairDR"]
    add("pilot_missing_partner_below3", [r for r in pilot if diag(r)["directCategory"] == 7], 3, pairdr, True)
    add("pilot_missing_partner_3to15", [r for r in pilot if diag(r)["directCategory"] == 8], 3, pairdr, True)
    add("pilot_stored_inacceptance_veto_fail", [r for r in pilot if diag(r)["directCategory"] == 4], 3,
        lambda r: (diag(r)["failureMask"], pairdr(r)), True)
    add("pilot_stored_outside_eta", [r for r in pilot if diag(r)["directCategory"] == 6], 2, pairdr, True)
    add("pilot_cvh_promotion", [r for r in pilot if diag(r)["cvhLeak"]], 1, pairdr)
    hard = [r for r in detail if diag(r)["partnerGenIndex"] >= 0 and diag(r)["partnerPt"] > 15
            and abs(diag(r)["partnerEta"]) < 2.4 and diag(r)["directCount"] == 0]
    add("detail_hard_missing_no_geo_SR_closest", [r for r in hard if diag(r)["region"] == 2
                                                   and diag(r)["partnerMatch"] == 0], 4, pairdr)
    add("detail_hard_missing_no_geo_allregions_closest", [r for r in hard if diag(r)["partnerMatch"] == 0], 4, pairdr)
    add("detail_hard_missing_with_geo_closest", [r for r in hard if diag(r)["partnerMatch"] != 0], 2, pairdr)
    add("detail_very_close_stored_control", [r for r in detail if 0 <= pairdr(r) < .05
                                                and diag(r)["directCount"] > 0], 2, pairdr)
    add("detail_hard_missing_no_geo_farthest", [r for r in hard if diag(r)["partnerMatch"] == 0], 1,
        lambda r: -pairdr(r))

    manifests = {}
    def mini_source(job):
        # A 100-job merged group can straddle a directory boundary.
        for bucket in (job // 1000, job // 1000 - 1):
            if bucket < 0:
                continue
            if bucket not in manifests:
                manifests[bucket] = [(p, json.loads(p.read_text())) for p in
                                     sorted((args.production / "mini_merged" / f"{bucket:04d}").glob("*.json"))]
            for path, manifest in manifests[bucket]:
                if job in {i["job"] for i in manifest["inputs"]}:
                    remote = manifest.get("uploaded", {}).get("t2")
                    if not remote:
                        raise RuntimeError(f"No uploaded MiniAOD for job {job}: {path}")
                    return str(path), "root://t2dsk0011.cmsaf.mit.edu/" + remote
        raise RuntimeError(f"No MiniAOD manifest for job {job}")

    args.outdir.mkdir(parents=True, exist_ok=True)
    hydrate_selected(selections.values())
    groups = defaultdict(list)
    for row in selections.values():
        row["production_job"] = row["lumi"] - 1
        row["mini_manifest"], row["mini_url"] = mini_source(row["production_job"])
        groups[row["mini_url"]].append(row)
    report = {"selection": "deterministic illustrative examples, not a representative efficiency sample",
              "pilot": str(args.pilot), "detail": str(args.detail) if args.detail else None,
              "pool_counts": pools, "events": list(selections.values()), "groups": []}
    for number, (url, rows) in enumerate(sorted(groups.items())):
        request_path = args.outdir / f"requests_{number:02d}.json"
        result_path = args.outdir / f"results_{number:02d}.json"
        request_path.write_text(json.dumps({"events": rows}, indent=2, allow_nan=False) + "\n")
        report["groups"].append({"url": url, "requests": str(request_path),
                                 "results": str(result_path), "events": len(rows)})
    (args.outdir / "candidates.json").write_text(json.dumps(report, indent=2, allow_nan=False) + "\n")
    print(json.dumps({"pool_counts": pools, "selected_events": len(selections), "mini_files": len(groups)}, indent=2))


if __name__ == "__main__":
    main()
