"""Verify full NanoAOD coverage and count selected candidates and truth assignments."""

import argparse
import csv
from collections import Counter
from concurrent.futures import ProcessPoolExecutor
import json
from pathlib import Path

import numpy as np
import uproot
from uproot.source.file import MemmapSource

from wremnants.upsilon_samples import DEFAULT_BASE, SAMPLES, discover


# Arne Reimers, nanov15_followup/tables/threshold_yields.json,
# unit_barrel and unit_high, first entry ("A: 8.0, all"), NanoV15 muon_eta.
REFERENCE_DATA = {"barrel": 4302165, "high": 552624}
CATEGORIES = ("unselected", "barrel", "high")
STATES = ("unassigned", "1S", "2S", "3S")


def data_luminosity(base):
    datadir = Path(__file__).resolve().parents[3] / "wremnants-data/data"
    cert = json.loads((datadir / "Cert_271036-284044_13TeV_Legacy2016_Collisions16_JSON.txt").read_text())
    certified = {(int(run), ls) for run, ranges in cert.items()
                 for lo, hi in ranges for ls in range(lo, hi+1)}
    present = set()
    for path in discover("data", base):
        with uproot.open(path, handler=MemmapSource) as source:
            blocks = source["LuminosityBlocks"].arrays(["run", "luminosityBlock"], library="np")
            present.update(zip(blocks["run"].tolist(), blocks["luminosityBlock"].tolist()))
    selected = present & certified
    recorded = {}
    with (datadir / "bylsoutput.csv").open() as source:
        next(source)
        for row in csv.DictReader(source):
            if row["#run:fill"].startswith("#"):
                continue
            key = (int(row["#run:fill"].split(":")[0]), int(row["ls"].split(":")[0]))
            if key in selected:
                recorded[key] = float(row["recorded(/fb)"])
    return dict(unique_lumisections=len(present), certified=len(selected),
                certified_without_bril_entry=len(selected-recorded.keys()), recorded_fb=sum(recorded.values()),
                source="WRemnants bylsoutput.csv, recorded(/fb), unique certified MuOnia run/LS")


def verify_shard(sample_path):
    sample, shard = sample_path
    seen = Counter()
    counts = np.zeros((3, 4, 3, 2), dtype=np.int64)
    count_decays = Counter()
    total_inputs = total_rows = 0
    with uproot.open(shard, handler=MemmapSource) as result:
        metadata = json.loads(str(result["metadata"]))
        tree = result["Events"]
        if metadata["rows"] != tree.num_entries:
            raise ValueError(f"Stored row count disagrees with ROOT in {shard}")
        # Read only the input TTree headers to check ninput before the skim.
        entries = 0
        for path in metadata["files"]:
            seen[path] += 1
            with uproot.open(path, handler=MemmapSource) as source:
                entries += source["Events"].num_entries
        if entries != metadata["input_entries"] or entries < tree.num_entries:
            raise ValueError(f"Input count mismatch for {shard}: {entries} in source, {metadata}")
        total_inputs += entries
        total_rows += tree.num_entries
        for a in tree.iterate(["cat", "state", "ndecays", "angleStatus", "matched"],
                              step_size=500000, library="np"):
            status = a["angleStatus"]
            if not np.all(np.isin(status, (0, 1, 746))):
                raise ValueError(f"Unknown pre-FSR angle status in {shard}")
            no_truth = a["ndecays"] != 1
            if np.any(no_truth & ((a["state"] != 0) | (status != 0) | a["matched"])):
                raise ValueError(f"Nonunique decay with a state, angle or match in {shard}")
            if np.any((a["cat"] == 0) & (a["matched"] | (a["ndecays"] == 0))):
                raise ValueError(f"Unselected row with a match or no decay in {shard}")
            if sample == "data" and np.any(a["ndecays"]):
                raise ValueError(f"Data row carries generator information in {shard}")
            unique, n = np.unique(a["ndecays"], return_counts=True)
            count_decays.update({int(k): int(v) for k, v in zip(unique, n)})
            indices = np.ravel_multi_index(
                (a["cat"], a["state"], np.searchsorted((0, 1, 746), status),
                 a["matched"].astype(np.int8)), counts.shape)
            counts += np.bincount(indices, minlength=counts.size).reshape(counts.shape)
    return seen, total_inputs, total_rows, counts, count_decays, metadata.get("muon_collection", "CVH")


def verify_sample(sample, output_dir, base, mapper=map):
    expected = discover(sample, base)
    seen = Counter()
    counts = np.zeros((3, 4, 3, 2), dtype=np.int64)
    count_decays = Counter()
    total_inputs = total_rows = 0
    shards = sorted(p for p in output_dir.glob(f"{sample}_*of*.root") if not p.name.endswith(".part.root"))
    collections = set()
    for inputs, ninput, rows, cell_counts, decays, collection in mapper(verify_shard, [(sample, path) for path in shards]):
        collections.add(collection)
        seen.update(inputs)
        counts += cell_counts
        total_inputs += ninput
        total_rows += rows
        count_decays.update(decays)
    if len(collections) != 1:
        raise ValueError(f"Missing or inconsistent muon collections in {sample}")
    if seen != Counter(expected):
        raise ValueError(f"Input inventory mismatch for {sample}: missing {list((Counter(expected)-seen).elements())}, "
                         f"extra {list((seen-Counter(expected)).elements())}")
    if total_rows != counts.sum():
        raise ValueError(f"Inconsistent counted rows in {sample}")
    return dict(muon_collection=collections.pop(), files=len(seen), shards=len(shards), input_events=total_inputs, output_rows=total_rows,
                ndecays_counts=dict(sorted(count_decays.items())),
                category_counts=dict(zip(CATEGORIES, counts.sum(axis=(1, 2, 3)).tolist())),
                category_state_angleStatus_matched_counts=counts.tolist())


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("shard_dir", type=Path)
    parser.add_argument("--base", default=DEFAULT_BASE, type=Path)
    parser.add_argument("--output", type=Path, required=True)
    parser.add_argument("--workers", type=int, default=1,
                        help="Number of independent shard readers (one per allocated CPU)")
    args = parser.parse_args()
    with ProcessPoolExecutor(max_workers=args.workers) as pool:
        results = {s: verify_sample(s, args.shard_dir, args.base, pool.map) for s in SAMPLES}
    data = results["data"]["category_counts"]
    report = dict(luminosity=data_luminosity(args.base),
        axes=dict(category=CATEGORIES, state=STATES, angleStatus=[0, 1, 746], matched=[False, True]),
        samples=results)
    if results["data"]["muon_collection"] == "CVH":
        report.update(reference_data=REFERENCE_DATA, data_minus_reference={k:data[k]-n for k,n in REFERENCE_DATA.items()})
    args.output.write_text(json.dumps(report, indent=2) + "\n")
    for s, r in results.items():
        print(s, r["files"], r["input_events"], r["category_counts"], flush=True)


if __name__ == "__main__":
    main()
