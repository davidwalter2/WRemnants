"""Freeze input file lists and disjoint shard manifests for the Z companion study."""
import argparse
import json
import math
import runpy
from collections import defaultdict
from pathlib import Path

import h5py
from wums import ioutils
catalog = Path(__file__).resolve().parents[3] / "wremnants/production/datasets/datasetDict_2016PostVFP.py"
dataDict_extended = runpy.run_path(str(catalog))["dataDict_extended"]


def split_group(name, path):
    if name in dataDict_extended:
        return name
    base = Path(path).relative_to("/scratch/submit/cms/wmass/NanoAOD").parts[0]
    matches = [sample for sample, spec in dataDict_extended.items() if spec["group"] == name
               and any(f"/{base}/" in directory for directory in spec["filepaths"])]
    if len(matches) != 1:
        raise ValueError(f"Ambiguous dataset for {path}: {matches}")
    return matches[0]


def main():
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("archive", type=Path)
    p.add_argument("directory", type=Path)
    args = p.parse_args()
    work = args.directory / "manifests"
    work.mkdir(parents=True, exist_ok=True)
    files = defaultdict(list)
    with h5py.File(args.archive) as src:
        for group in src:
            if group == "meta_info" or group == "Zmumu0p2to2_2016PostVFP":
                continue
            record = ioutils.pickle_load_h5py(src[group])
            for path in record["dataset"]["filepaths"]:
                files[split_group(group, path)].append(path)
            if group == "SingleMuon_2016PostVFP":
                lumi = float(record["lumi"])
    jobs = []
    stats = {}
    remainder = {}
    for name, all_paths in sorted(files.items()):
        paths = sorted(all_paths)
        if len(set(paths)) != len(paths):
            raise ValueError(f"Duplicate files within {name}")
        prefix = name.split("_")[0]
        group = dataDict_extended[name]["group"]
        cap = len(paths)
        if prefix.startswith("Wplus") or prefix.startswith("Wminus"):
            cap = min(128, len(paths))
        elif prefix.startswith(("Zmumu10to50", "Zmumu2to10", "Ztautau")):
            cap = min(256, len(paths))
        if cap != len(paths):
            paths = [paths[i * len(paths) // cap] for i in range(cap)]
        stats[name] = {"files": len(paths), "available": len(all_paths), "group": group}
        if name.startswith("SingleMuon"):
            size = 950
        else:
            size = 320
        if len(paths) <= 128:
            if sum(map(len, remainder.values())) > 230 or len(remainder) == 3:
                jobs.append(remainder)
                remainder = {}
            remainder[name] = paths
            continue
        n = math.ceil(len(paths)/size)
        jobs.extend({name: paths[i::n]} for i in range(n))
    if remainder:
        jobs.append(remainder)
    # Start a full-stat data and signal shard early, alongside representative backgrounds.
    def rank(job):
        name = next(iter(job))
        return ((0 if name.startswith("SingleMuon") else 1 if name.startswith("Zmumu_") else 2), name)
    order = sorted(jobs, key=rank)
    bins = [[],[],[]]
    for job in order:
        bins[rank(job)[0]].append(job)
    order = [bucket[i] for i in range(max(map(len,bins))) for bucket in bins if i < len(bucket)]
    for i, job in enumerate(order):
        (work / f"{i:03d}.json").write_text(json.dumps(job, indent=1)+"\n")
    (args.directory/"input_summary.json").write_text(json.dumps({
        "archive":str(args.archive), "luminosity_fb":lumi, "shards":len(order),
        "datasets":stats, "outputs":"*_shard_*.hdf5"}, indent=2)+"\n")
    print(lumi, len(order), {k:(v['files'],v['available']) for k,v in stats.items()},flush=True)


if __name__ == "__main__":
    main()
