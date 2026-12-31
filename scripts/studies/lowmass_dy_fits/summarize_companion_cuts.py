"""Check the W veto scan and compute differences with paired MC errors."""
import csv
from pathlib import Path
import sys

import h5py
import numpy as np
from wums import ioutils

from run_companion_scan import REGIONS
from summarize_companion_dz import subset_fraction
from summarize_companion_scan import W


def read(path):
    samples = {}
    with h5py.File(path) as source:
        for name in W:
            result = ioutils.pickle_load_h5py(source[name + "_2016PostVFP"])
            output = result["output"]
            raw = output["companion_cuts_raw"].get().values()
            h = output["companion_cuts"].get()
            # Bin 16 records any disagreement with the production veto.
            np.testing.assert_array_equal(raw[:, 16], 0)
            np.testing.assert_array_equal(raw[:, [1,2,3,4,5,6,7,9,11,13]], 0)
            nominal = output["nominal"].get()
            projection = nominal.project("relIso", "mt")
            for observed, ref in [(h.values(), projection.values()),
                                  (h.variances(), projection.variances())]:
                np.testing.assert_allclose(observed.sum(axis=1), ref.flatten(),
                                           atol=1e-6, rtol=1e-6)
            scale = result["dataset"]["xsec"] * result.get("gen_filter_eff", 1.) / result["weight_sum"]
            samples[name] = np.stack([raw, h.values()*scale, h.variances()*scale**2])
            print(name, len(result["dataset"]["filepaths"]), result["event_count"], scale)
    samples["Wmunu"] = sum(samples[n] for n in W[:2])
    samples["W"] = sum(samples[n] for n in W)
    return samples


def summarize(samples):
    for proc, data in samples.items():
        regions = dict(zip(REGIONS, data.transpose(1, 0, 2)))
        regions["inclusive"] = data.sum(axis=1)
        for region, bins in regions.items():
            total = bins.sum(axis=1)
            masks = np.arange(bins.shape[-1])
            for bit, dropped in [(1, "none"), (2, "mass"), (4, "dR"), (8, "both")]:
                fail = (masks & bit) != 0
                rejected = bins[:, fail].sum(axis=1)
                extra = bins[:, fail & ((masks & 1) == 0)].sum(axis=1)
                f, err = subset_fraction(rejected, total)
                loss, loss_err = subset_fraction(extra, total)
                yield dict(process=proc, region=region, dropped=dropped,
                           raw_selected=int(total[0]), raw_rejected=int(rejected[0]),
                           raw_extra=int(extra[0]), efficiency_pct=100*(1-f),
                           efficiency_err_pp=100*err, loss_pp=100*loss,
                           loss_err_pp=100*loss_err)


if __name__ == "__main__":
    path = Path(sys.argv[1])
    rows = list(summarize(read(path)))
    with (path.parent / "efficiencies.csv").open("w", newline="") as output:
        writer = csv.DictWriter(output, fieldnames=rows[0])
        writer.writeheader()
        writer.writerows(rows)
    for row in rows:
        if row["region"] in ("D", "inclusive") and row["process"] in ("Wmunu", "W"):
            print(*row.values())
