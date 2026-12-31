#!/usr/bin/env python3
"""Validate same-input WMass TnP RNTuple pilots. Requires numpy, awkward 2, uproot 5.6.9+.

python3 evaluate_tnp.py /path/to/pilots --csv costs.csv > checks.json

Expect <sample>/<cut>/probe.root and report.xml. Compare by (run, lumi, event),
since multithreaded CMSSW jobs need not write events in input order. "all" means
no Track pT restriction. Compressed Events bytes sum the physical page locators,
excluding checksums, header/footer, other tables, and projected aliases. This is
the same quantity as RNTupleInspector.GetCompressedSize(). File bytes include
all overhead and should not be extrapolated from a short run.
"""
import argparse
import csv
import json
import sys
import xml.etree.ElementTree as ET
from collections import Counter
from pathlib import Path

import awkward as ak
import numpy as np
import uproot

IDS = ("run", "luminosityBlock", "event")
IP = ("dxyPV", "dzPV", "dxyBS", "dzBS")
SA = ("StandAloneMuon", "StandAloneMuonUpdatedAtVtx", "MergedStandAloneMuon")
FIELDS = {
    "Track": ("extraIdx", "charge", "pt", "eta", "phi", "vx", "vy", "vz", *IP),
    "Muon": ("innerTrackExtraIdx", "standaloneExtraIdx", "charge", "pt", "eta", "phi",
             "looseId", "isGlobal", "isTracker", "highPurity", "standalonePt", "bestTrackType",
             "tunepRelPt", "tuneP_pterr", "dxy", "dz", "dxybs", *IP),
    SA[0]: ("pt", "eta", "extraIdx", *IP),
    SA[1]: ("pt", "eta", "extraIdx", *IP),
    SA[2]: ("pt", "eta", "extraIdx", "isUpdatedAtVtx", *IP),
}


def check(ok, msg):
    if not ok:
        raise ValueError(msg)


def payload(tree):
    groups = Counter()
    sizes = Counter()
    compression = set()
    fields = tree.field_records
    for cluster in tree.page_link_list:
        for col, loc in zip(tree.column_records, cluster):
            nbytes = sum(p.locator.num_bytes for p in loc.pages)
            if not nbytes:
                continue
            compression.add(loc.compression_settings)
            idx = col.field_id
            name = fields[idx].field_name
            while fields[idx].parent_field_id != idx:
                idx = fields[idx].parent_field_id
            group = fields[idx].field_name
            groups[group] += nbytes
            if group in ("Track", "Muon", *SA):
                sizes[group + "_" + ("offsets" if name == group else name)] += nbytes
    return dict(events_bytes=sum(groups.values()), track_bytes=groups["Track"],
                muon_bytes=groups["Muon"], ip_bytes=sum(sizes[k+"_"+v]
                for k in FIELDS for v in IP),
                compression=sorted(compression), column_bytes=dict(sizes))


def timing(path, n):
    doc = ET.parse(path)
    metrics = {m.get("Name"): m.get("Value") for m in doc.iter("Metric")}
    read = sum(int(x.text) for x in doc.iter("EventsRead"))
    out = sum(int(x.text) for x in doc.iter("TotalEvents"))
    check(read == n, f"FrameworkJobReport has {read} inputs for {n} output events")
    if list(doc.iter("TotalEvents")):
        check(out == n, f"FrameworkJobReport has {out} outputs, expected {n}")
    check(not list(doc.iter("FrameworkError")), "FrameworkJobReport has errors")
    result = {"events_read": read}
    for key in ("TotalJobCPU", "TotalLoopCPU", "TotalJobTime", "TotalLoopTime",
                "NumberOfThreads", "PeakValueRss", "PeakValueVsize"):
        if key in metrics:
            result[key] = float(metrics[key])
    for key in ("TotalJobCPU", "TotalLoopCPU"):
        if key in result:
            result[key + "_s_per_input"] = result[key] / read
    return result


def flat(x):
    return ak.to_numpy(ak.flatten(x))


def residual(x):
    a = np.abs(x)
    if not len(a):
        return {"n": 0}
    return dict(n=len(a), median_abs_cm=float(np.median(a)), p99_abs_cm=float(np.quantile(a, .99)),
                max_abs_cm=float(np.max(a)), nonzero=int(np.count_nonzero(a)))


def keys(count, idx):
    """Pack the row number and TrackExtra key into a per-event join key."""
    return (np.repeat(np.arange(len(count), dtype=np.int64), count) << 32) | (idx.astype(np.int64) & 0xffffffff)


def standalone_checks(a):
    """Compare merged rows to the selected AOD source, keyed by event and TrackExtra."""
    def collection(name):
        return {k[len(name)+1:]: flat(a[k]) for k in a if k.startswith(name + "_")}

    def index(name, data):
        return keys(ak.to_numpy(ak.num(a[name+"_pt"])), data["extraIdx"])

    merged = collection(SA[2])
    mk = index(SA[2], merged)
    info = {}
    for updated, name in enumerate(SA[:2]):
        src = collection(name)
        sk = index(name, src)
        selected = merged["isUpdatedAtVtx"] == updated
        matched = selected & np.isin(mk, sk)
        order = np.argsort(sk)
        si = order[np.searchsorted(sk[order], mk[matched])]
        info[name] = {
            "source": len(sk), "selected": int(selected.sum()), "matched": int(matched.sum()),
            "mismatch": {k: int(np.sum(merged[k][matched] != src[k][si]))
                         for k in ("pt", *IP) if k in merged and k in src},
        }
    return info


def ip_checks(a):
    """Test straight-line impact parameter formulas with rounded Nano coordinates.
    A second, independent check joins muons to general tracks by TrackExtra key.
    """
    tr = {k: flat(a["Track_" + k]) for k in FIELDS["Track"]}
    mu = {k: flat(a["Muon_" + k]) for k in FIELDS["Muon"]}
    nt = ak.to_numpy(ak.num(a["Track_pt"]))
    nm = ak.to_numpy(ak.num(a["Muon_pt"]))
    tk = keys(nt, tr["extraIdx"])
    mk = keys(nm, mu["innerTrackExtraIdx"])
    check(np.all(tr["extraIdx"] >= 0), "negative Track_extraIdx")
    check(len(np.unique(tk)) == len(tk), "repeated Track_extraIdx in an event")
    order = np.argsort(tk)
    has_inner = mu["innerTrackExtraIdx"] >= 0
    matched = has_inner & np.isin(mk, tk)
    use_inner = matched & (mu["bestTrackType"] == 1)
    ti = order[np.searchsorted(tk[order], mk[use_inner])]
    info = {"inner_muons": int(has_inner.sum()), "matched_muons": int(matched.sum()),
            "unmatched_3to8": int(np.sum(has_inner & ~matched & (mu["pt"] >= 3) & (mu["pt"] < 8))),
            "muon_no_inner": int((~has_inner).sum())}
    info["fail_loose"] = int(np.sum(~mu["looseId"].astype(bool)))
    info["below_3"] = int(np.sum(mu["pt"] < 3))
    info["best_track_missing"] = int(np.sum(mu["bestTrackType"] == 0))
    info["no_inner_below_3"] = int(np.sum((~has_inner) & (mu["pt"] < 3)))
    info["bs_cut_difference"] = int(np.sum((np.abs(mu["dxybs"]) < .05) != (np.abs(mu["dxyBS"]) < .05)))
    for lo, hi in ((3, 5), (3, 8)):
        probes = has_inner & mu["looseId"].astype(bool) & (mu["pt"] >= lo) & (mu["pt"] < hi)
        info[f"loose_{lo}to{hi}"] = {"muons": int(probes.sum()), "matched": int((matched & probes).sum())}
    low = matched & mu["looseId"].astype(bool) & (mu["pt"] >= 3) & (mu["pt"] < 8)
    rows = np.flatnonzero(low)
    tracks = order[np.searchsorted(tk[order], mk[low])]
    info["inner_below_2_for_loose_3to8"] = []
    low_track = tr["pt"][tracks] <= 2
    for i, j in zip(rows[low_track], tracks[low_track]):
        example = {"Muon_"+k:mu[k][i].item() for k in ("pt","eta","dxybs","dz","bestTrackType",
                                                     "highPurity","isGlobal","isTracker","standalonePt")}
        example.update({"Track_"+k:tr[k][j].item() for k in ("pt","eta","dxyBS","dzPV")})
        info["inner_below_2_for_loose_3to8"].append(example)
    for k in IP:
        delta = mu[k][use_inner] - tr[k][ti]
        info["matched_" + k] = residual(delta)
    for key, old in (("dxyPV", "dxy"), ("dzPV", "dz"), ("dxyBS", "dxybs")):
        info["vs_Muon_" + old] = residual(mu[key] - mu[old])
    info["standalone"] = standalone_checks(a)
    phi = tr["phi"].astype(float)
    for ref, prefix in (("PV", "PV_"), ("BS", "BeamSpot_")):
        dimensions = ("x", "y", "z")
        if not all(prefix + key in a for key in dimensions):
            info[ref + "_geometry"] = "reference coordinates unavailable"
            continue
        dx, dy, dz = (tr["v" + dim].astype(float) - np.repeat(ak.to_numpy(a[prefix + key]), nt)
                      for dim, key in zip("xyz", dimensions))
        pred = {"dz": dz - (dx * np.cos(phi) + dy * np.sin(phi)) * np.sinh(tr["eta"].astype(float))}
        if ref == "BS":
            if not all(prefix + key in a for key in ("dxdz", "dydz")):
                info["BS_dxy_geometry"] = "beam slopes unavailable"
            else:
                dx -= dz * np.repeat(ak.to_numpy(a[prefix + "dxdz"]), nt)
                dy -= dz * np.repeat(ak.to_numpy(a[prefix + "dydz"]), nt)
                pred["dxy"] = -dx * np.sin(phi) + dy * np.cos(phi)
        else:
            pred["dxy"] = -dx * np.sin(phi) + dy * np.cos(phi)
        for axis, expected in pred.items():
            central = (np.abs(tr["eta"]) < 2.4) & (tr["pt"] >= 3) & (np.hypot(dx, dy) < .15)
            info["geometry_" + axis + ref] = residual((tr[axis + ref] - expected)[central])
    return info


def previous_pilot(a, old_file):
    """Compare to the earlier 2 GeV TTree on exactly the same events."""
    fields = ["Muon_pt", "Muon_innerTrackExtraIdx", "Muon_standaloneExtraIdx", "Muon_looseId",
              "Track_extraIdx", "Track_pt", *(g+"_pt" for g in SA)]
    with uproot.open(old_file, handler=uproot.source.file.MemmapSource) as f:
        old = f["Events"].arrays([*IDS, *fields], how=dict)
    order = np.lexsort([ak.to_numpy(old[k]) for k in IDS[::-1]])
    old = {k:v[order] for k,v in old.items()}
    check(all(ak.all(a[k] == old[k]) for k in IDS), "IDs differ from the original test")
    for field in fields:
        if not field.startswith("Muon_"):
            check(ak.all(a[field] == old[field]), "TTree and RNTuple differ for " + field)
    def muon_keys(x):
        cols = [ak.to_list(x[k]) for k in fields if k.startswith("Muon_")]
        return [Counter(zip(*event)) for event in zip(*cols)]
    before, after = muon_keys(old), muon_keys(a)
    missing = sum(sum((l-r).values()) for l, r in zip(before, after))
    return {"previous_muons": int(ak.count(old["Muon_pt"])),
            "previous_muons_below_3": int(ak.sum(old["Muon_pt"] < 3)),
            "missing_original_muons": missing,
            "added_muons": int(ak.count(a["Muon_pt"])-ak.count(old["Muon_pt"])) + missing}


def read(path, expected):
    with uproot.open(path, handler=uproot.source.file.MemmapSource) as f:
        tree = f["Events"]
        check(tree.classname == "ROOT::RNTuple", "expected ROOT::RNTuple")
        check(tree.num_entries == expected, f"expected {expected} entries, got {tree.num_entries}")
        check("Runs" in f and "LuminosityBlocks" in f, "missing run or lumi table")
        schema = set(tree.keys())
        required = set(IDS) | {"PV_x", "PV_y", "PV_z"}
        required.update(group+"_"+k for group in FIELDS for k in FIELDS[group])
        required.update("BeamSpot_" + key for key in ("x", "y", "z", "dxdz", "dydz"))
        required.update("n" + name for name in FIELDS)
        check(required <= schema, f"missing branches {sorted(required - schema)}")
        a = tree.arrays(sorted(required), how=dict)
        info = payload(tree)
        info["trigger_checks"] = {}
        for path_name in ("HLT_Mu7p5_Track2_Upsilon", "HLT_IsoMu24", "HLT_IsoTkMu24"):
            if path_name in schema and "TrigObj_id" in schema:
                passed = tree[path_name].array()
                obj = tree["TrigObj_id"].array()[passed]
                info["trigger_checks"][path_name] = {
                    "passed":int(ak.sum(passed)),
                    "with_any_object":int(ak.sum(ak.num(obj)>0)),
                    "with_muon_object":int(ak.sum(ak.any(abs(obj)==13,axis=1))),
                }
        info["weight_fields"] = sorted(k for k in schema if k.startswith(("LHE", "PSWeight")) and "Weight" in k)
        info.update(events=expected, file_bytes=path.stat().st_size,
                    track_bytes_per_event=info["track_bytes"]/expected,
                    ip_bytes_per_event=info["ip_bytes"]/expected,
                    events_bytes_per_event=info["events_bytes"] / expected)
        info["track_description"] = tree["Track"].description
        info["counter_branches"] = ["n" + name for name in FIELDS if "n" + name in schema]
        info["muon_description"] = tree["Muon"].description
        info["ip_descriptions"] = {g+"_"+k: tree[g+"_"+k].description for g in FIELDS for k in IP if g+"_"+k in a}
    ids = np.stack([ak.to_numpy(a[k]).astype(np.uint64) for k in IDS], axis=1)
    check(len(np.unique(ids, axis=0)) == expected, "duplicate run/lumi/event")
    order = np.lexsort(ids.T[::-1])
    a = {name: arr[order] for name, arr in a.items()}
    for group in FIELDS:
        n = ak.num(a[group+"_pt"])
        if "n" + group in a:
            check(ak.all(n == a["n" + group]), f"projected count n{group} is inconsistent")
        for name in a:
            if not name.startswith(group+"_"):
                continue
            check(ak.all(ak.num(a[name]) == n), f"misaligned {name}")
            check(ak.all(np.isfinite(a[name])), f"nonfinite {name}")
        pts = flat(a[group+"_pt"])
        check(np.all(pts>0), f"zero or negative pT in {group}")
        info[group+"_n"] = len(pts)
        eta = np.abs(flat(a[group+"_eta"]))
        info[group+"_abs_eta_max"] = float(eta.max()) if len(eta) else None
        info[group+"_outside24"] = int(np.sum(eta > 2.4))
        info[group+"_outside25"] = int(np.sum(eta > 2.5))
        info[group+"_ip_invalid"] = {k:int(ak.sum(a[group+"_"+k] == -999)) for k in IP}
        info[group+"_per_event"] = len(pts)/expected
        info[group+"_pt_min"] = float(pts.min()) if len(pts) else None
        info[group+"_3to8"] = int(np.sum((pts>=3) & (pts<8)))
        info[group+"_pt_bins"] = dict(zip(("<1", "1-2", "2-3", "3-5", "5-8", ">=8"),
                                           np.histogram(pts, [-np.inf,1,2,3,5,8,np.inf])[0].tolist()))
    return a, info, schema


def evaluate(sample, args):
    result = {}
    baseline = None
    # Compare each sample against the lowest cut, covering all shared rows.
    for mode in sorted(args.modes, key=lambda m: 0 if m == "all" else float(m)):
        path = args.base/sample/mode
        a, info, schema = read(path / "probe.root", args.events)
        info.update(timing(path / "report.xml", args.events))
        info["ip_checks"] = ip_checks(a)
        if mode == "2" and args.previous:
            info["vs_ttree"] = previous_pilot(a, args.previous/sample/"2"/"probe.root")
        floor = 0 if mode == "all" else float(mode)
        if info["Track_n"]:
            check(info["Track_pt_min"] >= floor, f"Track_pt below cut in {path}")
        result[mode] = info
        if baseline is None:
            baseline, reference_schema, reference_floor = a, schema, floor
            continue
        check(schema == reference_schema, "branch sets differ across cuts")
        check(all(ak.all(a[k] == baseline[k]) for k in IDS), "event IDs differ across cuts")
        for group in FIELDS:
            # The production pT cut is applied before float storage. Compare
            # strictly above the common threshold to avoid round-off at the edge.
            cut = max(floor, reference_floor) if group == "Track" else -1.
            sel, ref_sel = a[group+"_pt"] > cut, baseline[group+"_pt"] > cut
            check(ak.all(ak.sum(sel, axis=1) == ak.sum(ref_sel, axis=1)),
                  f"{group} counts differ across modes above {cut} GeV")
            for name in a:
                if name.startswith(group+"_"):
                    check(ak.all(a[name][sel] == baseline[name][ref_sel]),
                          f"{name} differs across modes above {cut} GeV")
    return {mode: result[mode] for mode in args.modes}


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("base", type=Path)
    parser.add_argument("--samples", nargs="+", default=["SingleMuon", "MuOnia", "DY"])
    parser.add_argument("--modes", nargs="+", default=["2", "1", "all"])
    parser.add_argument("--events", type=int, default=1000)
    parser.add_argument("--previous", type=Path, help="previous audit's paired TTree directory")
    parser.add_argument("--csv", type=Path)
    args = parser.parse_args()
    results = {}
    for sample in args.samples:
        print("Reading", sample, file=sys.stderr)
        results[sample] = evaluate(sample, args)
    if args.csv:
        with args.csv.open("w", newline="") as out:
            rows = [dict(sample=s, mode=m, **{k:v for k,v in r.items()
                        if not isinstance(v, (dict, list, str))})
                    for s in results for m,r in results[s].items()]
            writer = csv.DictWriter(out, list(dict.fromkeys(k for row in rows for k in row)))
            writer.writeheader()
            writer.writerows(rows)
    print(json.dumps(results, indent=2, allow_nan=False))


if __name__ == "__main__":
    main()
