"""Merge disjoint, unscaled dilepton shards for makeDataMCStackPlot.py."""
import argparse
from pathlib import Path

import h5py
from wums import ioutils


def merge(inputs, destination):
    combined = {}
    seen = {}
    with h5py.File(inputs[0]) as first:
        metadata = ioutils.pickle_load_h5py(first["meta_info"])
    for path in inputs:
        with h5py.File(path) as src:
            for name in src:
                if name == "meta_info":
                    continue
                r = ioutils.pickle_load_h5py(src[name])
                paths = r["dataset"]["filepaths"]
                prev = seen.setdefault(name, set())
                if prev.intersection(paths) or len(set(paths)) != len(paths):
                    raise ValueError(f"Overlapping inputs in {name}: {path}")
                prev.update(paths)
                hists = {k: h.get() for k,h in r["output"].items()
                         if k.startswith("zcomp_") and k.endswith(("_zmass","_pairmass"))}
                if name not in combined:
                    combined[name] = dict(r, output=hists)
                    continue
                total = combined[name]
                if total["dataset"]["xsec"] != r["dataset"]["xsec"] or total["output"].keys() != hists.keys():
                    raise ValueError(f"Incompatible shards for {name}")
                for k, h in hists.items():
                    total["output"][k] += h
                for k in ("lumi", "event_count", "weight_sum"):
                    if k in r:
                        total[k] += r[k]
                total["dataset"]["filepaths"].extend(paths)
    metadata["combined_shards"] = [str(p.resolve()) for p in inputs]
    with h5py.File(destination, "w") as out:
        for name, r in combined.items():
            r["output"] = {k:ioutils.H5PickleProxy(h) for k,h in r["output"].items()}
            ioutils.pickle_dump_h5py(name,r,out)
        ioutils.pickle_dump_h5py("meta_info",metadata,out)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("inputs",type=Path,nargs="+")
    parser.add_argument("-o","--output",type=Path,required=True)
    args=parser.parse_args()
    merge(args.inputs,args.output)
