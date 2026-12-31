"""Inventory prefiring branches in every Υ signal file and inspect each background production."""

import argparse
from collections import Counter
from concurrent.futures import ThreadPoolExecutor
import json
from pathlib import Path

import numpy as np
import uproot

from wremnants.upsilon_samples import SAMPLES, discover


def signature(path):
    with uproot.open(path, handler=uproot.source.file.MemmapSource) as src:
        # The serialized TTree header contains all of its branch names. Test for
        # absence there to avoid constructing thousands of trigger-branch objects.
        # No event baskets are accessed in this signal-file inventory.
        chunk, _ = src.key("Events").get_uncompressed_chunk_cursor()
        raw = chunk.raw_data.tobytes()
        if b"Muon_pt" not in raw or b"GenPart_pt" not in raw:
            raise ValueError(f"Unrecognized Υ signal tree header in {path}")
        if not any(k in raw for k in (b"L1PreFiringWeight_", b"Muon_looseId", b"Jet_pt", b"Photon_pt")):
            return (), (False, False, False)
        keys = src["Events"].keys()
        return tuple(sorted(k for k in keys if k.startswith("L1PreFiringWeight_"))), (
            "Muon_looseId" in keys, "Jet_pt" in keys, "Photon_pt" in keys
        )


def background_check(path, sample, entries):
    with uproot.open(path, handler=uproot.source.file.MemmapSource) as src:
        tree = src["Events"]
        names = [k for k in tree.keys() if k.startswith("L1PreFiringWeight_")]
        arr = tree.arrays(names, entry_stop=entries, library="np")
        info = {"file": path, "entries_checked": min(entries, tree.num_entries),
                "prefiring": {k: {"min": float(a.min()), "max": float(a.max()),
                                  "different_from_one": int((a != 1).sum())}
                              for k, a in arr.items()}}
        if sample in ("dy2to10", "dy10to50"):
            for k in ("LHEPdfWeight", "LHEScaleWeight", "LHEScaleWeightAltSet1", "MEParamWeightAltSet3"):
                if k in tree:
                    a = tree[k].array(entry_stop=entries)
                    info[k] = {"title": tree[k].title, "lengths": list(sorted(set(map(len, a))))}
            pdf = tree["LHEPdfWeight"].array(entry_stop=entries).to_numpy()
            scales = tree["LHEScaleWeight"].array(entry_stop=entries).to_numpy()
            info["zero_central_pdf"] = int(np.count_nonzero(pdf[:, 0] == 0))
            info["zero_central_scale"] = int(np.count_nonzero(scales[:, 4] == 0))
        return info


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("background_manifest", type=Path)
    parser.add_argument("output", type=Path)
    parser.add_argument("--workers", type=int, default=1)
    parser.add_argument("--entries", type=int, default=1024)
    args = parser.parse_args()
    report = {"signal": {}, "background_examples": {}}
    with ThreadPoolExecutor(max_workers=args.workers) as pool:
        for sample in SAMPLES:
            if sample == "data":
                continue
            files = discover(sample)
            counts = Counter(pool.map(signature, files))
            report["signal"][sample] = {
                "files_checked": len(files),
                "schemas": [
                    {"files": count, "native_prefiring": list(branches),
                     "Muon_looseId": ids[0], "Jet_pt": ids[1], "Photon_pt": ids[2]}
                    for (branches, ids), count in counts.items()
                ],
            }
            print(sample, report["signal"][sample], flush=True)
    for name, files in json.loads(args.background_manifest.read_text()).items():
        report["background_examples"][name] = background_check(files[0], name, args.entries)
    temp = args.output.with_suffix(".tmp")
    temp.write_text(json.dumps(report, indent=2, allow_nan=False) + "\n")
    temp.replace(args.output)


if __name__ == "__main__":
    main()
