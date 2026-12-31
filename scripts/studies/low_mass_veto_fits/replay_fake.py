"""Reproduce the SR low-mass DY variations through the real fake estimator.

Run from the pinned WRemnants checkout after source setup.sh in the v72
container. Only the study's checks/replay directory receives output.
"""
import argparse
import copy
import csv
import json
import re
import runpy
import sys
from pathlib import Path
from unittest.mock import patch

import h5py
import hdf5plugin  # noqa: F401
import numpy as np
from rabbit import io_tools
from wremnants.postprocessing.histselections import FakeSelector1DExtendedABCD

FIT = ("eta", "pt", "charge")
SIDE = FIT + ("relIso", "mt")
VAR = ("ptVgen", "vars")
PREFIX = "QCDscaleZmumuLowMass"
LEADING = ("27_40", "40_13000")


def values(h, axes, variance=False):
    """Return a view in a consistent order, excluding skipped flow bins."""
    a = h.variances() if variance else h.values()
    return np.transpose(a, [h.axes.name.index(k) for k in axes])


def cell(h, index):
    loc = "/".join(f"{name}={h.axes[name].bin(int(i))}" for name, i in zip(SIDE, index))
    return loc.replace("np.float64(", "").replace("), ", ", ").replace("))", ")")


def alternate(selector, original, h, mask):
    # Force zero regression weight in the SAME cells for nominal and variations.
    # transfer_variances uses the nominal variance in every variation.
    clone = copy.copy(selector)
    clone.spectrum_regressor = copy.copy(selector.spectrum_regressor)
    nominal = selector.h_nominal.copy()
    values(nominal, SIDE, True)[mask] = 0.0
    central = original(clone, nominal, is_nominal=True)
    shifted = original(clone, h)
    return values(central, FIT), values(shifted, FIT + VAR)


def log_responses(a, center, ipt, up, down, factor):
    # Rabbit uses log(k_up) and -log(k_down) with quadratic symmetrization.
    lu = np.log(a[..., ipt, up] / center)
    ld = np.log(a[..., ipt, down] / center)
    return factor * 0.5 * (lu - ld), factor * 0.5 * np.sqrt(3) * (lu + ld)


class Replay:
    def __init__(self):
        self.rows = []
        self.responses = {}
        self.summary = {}

    def record(self, selector, original, h, output):
        h0 = selector.h_nominal
        assert selector.smoothing_mode == "full"
        nominal = values(h0, SIDE)
        variance = values(h0, SIDE, True)
        err = np.sqrt(variance)
        shifted = selector.transfer_variances(h)
        varied = values(shifted, SIDE + VAR)
        varied_var = values(shifted, SIDE + VAR, True)
        pt = h.axes["ptVgen"]
        labels = list(h.axes["vars"])
        family = "fine" if pt.size > 1 else "inclusive"
        print("Replaying", family, h.axes.name, pt.edges, labels, flush=True)
        side = np.ones(nominal.shape, bool)
        side[..., 0, 2] = False  # high mT, isolated SR
        invalid = side & ((nominal <= 0) | (variance <= 0))
        changed = side[..., None, None] & ((varied <= 0) | (varied_var <= 0))
        hel = {}
        for idx, label in enumerate(labels):
            match = re.fullmatch(r"helicity_(-?\d+)_?(Down|Up)", label)
            if match:
                hel.setdefault(int(match[1]), {})[match[2]] = idx
        assert len(hel) == 9, labels
        chosen = [j for pair in hel.values() for j in pair.values()]
        union = invalid | changed[..., chosen].any(axis=(-2, -1))
        weak = union | (side & (nominal < err))
        fixed0, fixed = alternate(selector, original, h, union)
        weak0, robust = alternate(selector, original, h, weak)
        center = values(original(copy.copy(selector), h0, is_nominal=True), FIT)
        actual = values(output, FIT + VAR)
        assert np.all(np.isfinite(actual)) and np.all(actual > 0)
        assert np.all(np.isfinite(fixed)) and np.all(fixed > 0)
        assert np.all(np.isfinite(robust)) and np.all(robust > 0)
        info = {
            "nominal_bad_cells": int(invalid.sum()),
            "sideband_cells": int(side.sum()),
            "union_bad_cells": int(union.sum()),
            "union_and_below_one_sigma": int(weak.sum()),
            "mask_changes": int(np.count_nonzero(
                changed[..., chosen] != invalid[..., None, None]
            )),
            "fixed_max_nominal_fake_change": float(abs(fixed0 - center).max()),
            "bad_cells": [],
        }
        for index in np.argwhere(union):
            ix = tuple(index)
            point = varied[ix][:, chosen]
            info["bad_cells"].append(dict(
                index=index.tolist(), location=cell(h0, ix), nominal=float(nominal[ix]),
                error=float(err[ix]), residual_sigma=float(nominal[ix] / err[ix]),
                low=float(point.min()), high=float(point.max()),
            ))
        self.summary[family] = info
        for i in range(pt.size):
            limits = "_".join(str(int(x)) for x in pt.bin(i))
            for helicity, pair in hel.items():
                key = f"{PREFIX}{family}_PtV{limits}helicity_{helicity}_"
                args = (i, pair["Up"], pair["Down"], 1.0 if family == "fine" else np.sqrt(0.9))
                responses = np.stack([
                    log_responses(a, c, *args)
                    for a, c in [(actual, center), (fixed, fixed0), (robust, weak0)]
                ])
                for j, label in enumerate(["SymAvg", "SymDiff"]):
                    self.responses[key + label] = responses[:, j]
                for direction, k in pair.items():
                    y = varied[..., i, k]
                    bad = changed[..., i, k]
                    positive = side & ~bad
                    minimum = np.unravel_index(np.argmin(np.where(side, y, np.inf)), y.shape)
                    low = np.unravel_index(np.argmin(np.where(positive, y, np.inf)), y.shape)
                    delta = actual[..., i, k] - center
                    ctrl = fixed[..., i, k] - fixed0
                    shift = np.divide(y - nominal, err, out=np.zeros_like(y), where=err > 0)
                    row = dict(
                        nuisance=key + "SymAvg", direction=direction,
                        dropped=int(bad.sum()), entered=int((bad & ~invalid).sum()),
                        recovered=int((invalid & ~bad).sum()),
                        min_yield=float(y[minimum]), min_location=cell(h0, minimum),
                        min_in_nominal_errors=float(y[minimum] / err[minimum]),
                        min_positive=float(y[low]), min_positive_location=cell(h0, low),
                        min_positive_in_nominal_errors=float(y[low] / err[low]),
                        max_abs_shift_in_nominal_errors=float(np.abs(shift[side]).max()),
                        max_abs_fake_change=float(abs(delta).max()),
                        total_fake_change=float(delta.sum()),
                        fixed_total_fake_change=float(ctrl.sum()),
                        fixed_max_absolute_difference=float(abs(ctrl - delta).max()),
                        fixed_max_logk_difference=float(abs(responses[1] - responses[0]).max()),
                        one_sigma_max_logk_difference=float(abs(responses[2] - responses[0]).max()),
                    )
                    self.rows.append(row)
        print("Sideband check", family, info, flush=True)

    def run(self, base, out):
        original = FakeSelector1DExtendedABCD.get_hist

        def capture(selector, h, *args, **kwargs):
            result = original(selector, h, *args, **kwargs)
            if all(axis in h.axes.name for axis in VAR):
                self.record(selector, original, h, result)
            return result

        command = [
            "scripts/rabbit/setupRabbit.py", "-i", str(base / "hist/post.hdf5"),
            "-o", str(out), "--fitvar", "eta-pt-charge", "--realData",
            "--postfix", "replay", "--binByBinStatScaleForMW", "1.26",
            "--excludeProcGroups", "QCD", "--excludeNuisances", ".*",
            "--keepNuisances", "^(massWeightW|QCDscaleZmumuLowMass).*",
        ]
        with patch.object(FakeSelector1DExtendedABCD, "get_hist", capture), patch.object(sys, "argv", command):
            runpy.run_path(command[0], run_name="__main__")

    def save(self, base, out):
        assert len(self.rows) == 198 and len(self.responses) == 198
        names = sorted(self.responses)
        response = np.stack([self.responses[k] for k in names], axis=-1)
        raw, fixed, robust = response.reshape(3, -1, len(names))
        self.summary["max_abs_logk_change_common_mask"] = float(abs(raw - fixed).max())
        self.summary["max_abs_logk_change_below_one_sigma"] = float(abs(raw - robust).max())
        np.savez_compressed(out / "fake_logk.npz", names=names, raw=raw, fixed=fixed, one_sigma=robust)
        with (out / "variations.csv").open("w", newline="") as fp:
            writer = csv.DictWriter(fp, fieldnames=self.rows[0])
            writer.writeheader()
            writer.writerows(self.rows)
        self.summary["leading"] = [
            row for row in self.rows if any(
                f"fine_PtV{interval}helicity_-1_SymAvg" in row["nuisance"] for interval in LEADING
            )
        ]
        for key, path in [
            ("replay", out / "WMass_eta_pt_charge_replay/WMass.hdf5"),
            ("production", base / "inputs/WMass_eta_pt_charge_post_sr_inflated/WMass.hdf5"),
        ]:
            with h5py.File(path) as f:
                systs = f["hsysts"].asstr()[...].tolist()
                fake = f["hprocs"].asstr()[...].tolist().index("Fake")
                data = f["hlogk"]
                rendered = data[...].reshape(data.attrs["original_shape"])[:, fake, :]
                expected = rendered[:, [systs.index(n) for n in names]]
                self.summary[f"max_abs_logk_difference_{key}"] = float(np.max(np.abs(raw - expected)))
        for mode in ["inflated", "debiased"]:
            path = base / "fits" / f"post_sr_{mode}" / "fitresults.hdf5"
            with h5py.File(path) as f:
                result = io_tools.get_fitresult(f)
                pars, values_fit, errors = io_tools.get_pulls_and_constraints(result)
                _, values_pre, _ = io_tools.get_pulls_and_constraints(result, prefit=True)
                impacts, labels = io_tools.read_impacts_poi(
                    result, "massShiftW100MeV", grouped=False, impact_type="global", add_total=False
                )
                info = {}
                for name in sorted({r["nuisance"] for r in self.summary["leading"]}):
                    j = list(pars).index(name)
                    info[name] = {
                        "pull": float(values_fit[j] - values_pre[j]),
                        "constraint": float(errors[j]),
                        "impact_MeV": float(100 * abs(impacts[list(labels).index(name)])),
                    }
                self.summary[mode] = info
        text = json.dumps(self.summary, indent=2, allow_nan=False)
        (out / "summary.json").write_text(text + "\n")
        print(text, flush=True)
        for key in ["replay", "production"]:
            assert self.summary[f"max_abs_logk_difference_{key}"] < 1e-8


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("base", type=Path)
    base = parser.parse_args().base.resolve()
    out = base / "checks/replay"
    out.mkdir(parents=True, exist_ok=True)
    replay = Replay()
    replay.run(base, out)
    replay.save(base, out)


if __name__ == "__main__":
    main()
