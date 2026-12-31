"""Audit the generator overlap and the selected photon complement in the combined Υ fit."""
import argparse
import json
from pathlib import Path

import numpy as np
import uproot

from wremnants.upsilon_dy_samples import PHOTON_PAIRS
from wremnants.upsilon_samples import LUMINOSITY_FB


def selected(directory, sample):
    """Signal-region yield after prefiring in the two barrel and one forward interval."""
    rows, total, variance = 0, 0., 0.
    for file in sorted(directory.glob(sample + "_*of*.root")):
        with uproot.open(file, handler=uproot.source.file.MemmapSource) as f:
            for data in f["Events"].iterate(["cat", "y", "weight", "prefireNom"], library="np"):
                y = np.abs(data["y"])
                mask = ((data["cat"] == 1) & (y < 1.25)) | ((data["cat"] == 2) & (y >= 1.25) & (y < 2.4))
                w = data["weight"][mask] * data["prefireNom"][mask] * (1000 * LUMINOSITY_FB)
                rows += len(w)
                total += w.sum()
                variance += w @ w
    return dict(rows=rows, expected=float(total), variance=float(variance))


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("original", type=Path, help="Nominal mW background skims")
    parser.add_argument("supplement", type=Path, help="Stitched photon skims")
    args = parser.parse_args()
    frozen = json.loads((args.supplement / "manifest.json").read_text())
    original_files = json.loads((args.original / "manifest.json").read_text())
    result = {}
    for inclusive, filtered in PHOTON_PAIRS.items():
        reports = [json.loads((args.supplement / f"{s}_normalization.json").read_text()) for s in (inclusive, filtered)]
        original = json.loads((args.original / f"{filtered}_normalization.json").read_text())
        if frozen[filtered] != original_files[filtered]:
            raise ValueError(f"{filtered} inventory changed")
        assert reports[1]["sign_sum"] == original["sign_sum"]
        assert reports[1]["input_entries"] == original["input_entries"]
        assert reports[0]["photon_partition"] == "inclusive_complement"
        assert reports[1]["photon_partition"] == "filtered_interior"
        assert reports[0]["photon_partition_version"] == reports[1]["photon_partition_version"]
        hi = [dict(xsec_pb=r["photon_interior_xsec_pb"], staterr_pb=r["photon_interior_staterr_pb"],
                   rows=r["photon_interior_count"], input_rows=r["input_entries"],
                   normalization_pb=r["xsec_pb"]) for r in reports]
        pull = (hi[0]["xsec_pb"] - hi[1]["xsec_pb"]) / np.hypot(hi[0]["staterr_pb"], hi[1]["staterr_pb"])
        result[inclusive] = dict(filtered_sample=filtered, inclusive_interior=hi[0], filtered_interior=hi[1],
                                 difference_over_stat=float(pull), original=selected(args.original, filtered),
                                 interior=selected(args.supplement, filtered), complement=selected(args.supplement, inclusive))
    path = args.supplement / "photon_stitch_validation.json"
    path.write_text(json.dumps(result, indent=2, allow_nan=False) + "\n")
    print(path)


if __name__ == "__main__":
    main()
