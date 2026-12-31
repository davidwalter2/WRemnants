"""Verify the SCETLib reweighting against the fixed-coupling DY event skims."""
import argparse
import json
from pathlib import Path

import numpy as np
import uproot

from wremnants.vacuum_polarization import DEFAULT_TABLE, load_vacuum_polarization


def read_events(path, columns):
    with uproot.open(path, handler=uproot.source.file.MemmapSource) as root:
        events = root["Events"].arrays(columns, library="np")
        metadata = json.loads(str(root["metadata"]))
    # Implicit-MT snapshot row order can differ between the two scans.
    order = np.lexsort(tuple(events[k] for k in ("mass", "pt", "event", "luminosityBlock", "run")))
    return {k: v[order] for k, v in events.items()}, metadata


def verify_sample(before, after, sample, lookup):
    before_paths = sorted(before.glob(f"{sample}_*of*.root"))
    after_paths = sorted(after.glob(f"{sample}_*of*.root"))
    if not before_paths or [p.name for p in before_paths] != [p.name for p in after_paths]:
        raise ValueError(f"Incomplete or mismatched shard inventory for {sample}")
    reports = [json.loads((d / f"{sample}_normalization.json").read_text()) for d in (before, after)]
    for key in ("sign_sum", "input_entries", "input_files", "rows", "xsec_pb", "pb_per_signed_event"):
        np.testing.assert_equal(reports[0][key], reports[1][key], err_msg=key)
    compare = ["run", "luminosityBlock", "event", "pt", "mass", "cat", "y", "costheta", "phi",
               "prefireNom", "systWeights"]
    extra = ["weight_uncorrected", "vacuumPolarizationWeight", "massVlhe"]
    rows = 0
    nominal_pb = np.zeros(2)
    for old_path, new_path in zip(before_paths, after_paths):
        old, old_meta = read_events(old_path, [*compare, "weight"])
        new, new_meta = read_events(new_path, [*compare, "weight", *extra])
        if not old_meta["syst_weight_names"] or old_meta.get("vacuum_polarization"):
            raise ValueError(f"Expected fixed-coupling reference with systematics in {old_path}")
        for key in ("sample", "files", "rows", "input_entries", "sign_sum", "nominal_pdf",
                    "high_pt_ratio", "syst_weight_names", "pb_per_signed_event"):
            if old_meta[key] != new_meta[key]:
                raise ValueError(f"{key} differs in {new_path}")
        vp = new_meta["vacuum_polarization"]
        if vp["sha256"] != lookup.sha256 or vp["mass_column"] != "massVlhe":
            raise ValueError(f"Wrong correction metadata in {new_path}")
        for key in compare:
            np.testing.assert_array_equal(old[key], new[key], err_msg=f"{new_path}: {key}")
        np.testing.assert_array_equal(old["weight"], new["weight_uncorrected"])
        expected = lookup(new["massVlhe"])
        np.testing.assert_allclose(new["vacuumPolarizationWeight"], expected, rtol=1e-12, atol=0)
        np.testing.assert_allclose(new["weight"], old["weight"] * expected, rtol=1e-12, atol=0)
        rows += len(expected)
        nominal_pb += [a["weight"] @ a["prefireNom"] for a in (old, new)]
    np.testing.assert_equal(rows, reports[0]["rows"])
    return dict(shards=len(after_paths), selected_events=rows, input_files=reports[0]["input_files"],
                relative_systematic_weights=len(old_meta["syst_weight_names"]),
                signed_input_sum=reports[0]["sign_sum"], selected_pb_fixed=nominal_pb[0],
                selected_pb_corrected=nominal_pb[1], yield_ratio=nominal_pb[1] / nominal_pb[0])


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("before", type=Path)
    parser.add_argument("after", type=Path)
    parser.add_argument("--table", type=Path, default=DEFAULT_TABLE)
    parser.add_argument("--output", type=Path, required=True)
    args = parser.parse_args()
    table = load_vacuum_polarization(args.table)
    result = {s: verify_sample(args.before, args.after, s, table) for s in ("dy2to10", "dy10to50")}
    args.output.write_text(json.dumps(dict(table_sha256=table.sha256, samples=result), indent=2, allow_nan=False) + "\n")
