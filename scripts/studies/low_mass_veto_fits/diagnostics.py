"""Evaluate completed safeguards and template tests without publishing mass values."""
import argparse
import csv
import json
from pathlib import Path

import h5py
import numpy as np
from rabbit import io_tools
from report import POI, covariance_status, write_csv

DY = "QCDscaleZmumuLowMassMiNNLO"


def measure(path, validate=True):
    with h5py.File(path) as f:
        r, meta = io_tools.get_fitresult(f, meta=True)
        args = meta["meta_info"]["args"]
        params = r["parms"].get()
        poi = params[{"parms": POI}]
        names, p, err = io_tools.get_pulls_and_constraints(r)
        _, p0, err0 = io_tools.get_pulls_and_constraints(r, prefit=True)
        pull = np.where(err0 > 0, p - p0, 0.0)
        i = np.argmax(np.abs(pull))
        impacts, groups = io_tools.read_impacts_poi(
            r, POI, impact_type="global", grouped=True, add_total=False
        )
        impact = dict(zip(groups, impacts)).get(DY)
        status = r["minimizer_status"]
        return 100 * poi.value, dict(
            sigma_MeV=100 * np.sqrt(poi.variance),
            DY_MeV=None if impact is None else 100 * abs(impact),
            max_pull_name=str(names[i]), max_signed_pull=float(pull[i]),
            EDM=float(r["edmval"]), optimizer_status=int(status["status"]),
            iterations=int(status["nit"]),
            covariance=covariance_status(r) if validate else "validated previously",
            min_kstat=args["mcStatFoldMinKstat"],
            fold_bound=args["mcStatFoldBound"],
            max_deviation=args["mcStatFoldMaxDeviation"],
            input_file=args["filename"],
        )


def compare(base, out):
    # Reuse the original fits' covariance audits, repeat for every new fit.
    verified = {}
    with (base / "plots/fits.csv").open() as stream:
        for row in csv.DictReader(stream):
            tag = "_".join(row[k] for k in ("selection", "region", "treatment"))
            verified[tag] = row["covariance"]
    rows = []
    for path in sorted((base / "checks/fits").glob("*/*/fitresults.hdf5")):
        tag, variant = path.parent.name, path.parents[1].name
        if path.stat().st_size < 100_000_000:
            # Rabbit creates a small, empty results file before minimizing.
            print("No completed output", tag, variant, flush=True)
            continue
        print("Checking", tag, variant, flush=True)
        v0, ref = measure(base / "fits" / tag / path.name, validate=False)
        assert verified[tag] == "valid"
        v, info = measure(path)
        if variant in ("off", "min30"):
            assert ref["input_file"] == info["input_file"]
        else:
            test_input = base / "checks/inputs" / variant / tag / "WMass.hdf5"
            assert test_input.samefile(info["input_file"])
            for key in ("min_kstat", "fold_bound", "max_deviation"):
                assert info[key] == ref[key]
        if variant == "off":
            assert info["min_kstat"] == info["fold_bound"] == info["max_deviation"] == 0
        if variant == "min30":
            assert info["min_kstat"] == 30 and info["fold_bound"] == info["max_deviation"] == 0
        if (info["EDM"] >= 1e-5 or info["EDM"] < -1e-7 or info["covariance"] != "valid"
                or info["optimizer_status"] == 1 or not np.isfinite(info["EDM"])):
            raise ValueError(f"Invalid minimum for {tag} {variant}: {info}")
        info.pop("input_file")
        with h5py.File(base / "fits" / tag / path.name) as f:
            original = io_tools.get_fitresult(f)
            names, values, _ = io_tools.get_pulls_and_constraints(original)
            _, initial, _ = io_tools.get_pulls_and_constraints(original, prefit=True)
            j = list(names).index(info["max_pull_name"])
            same_parameter = float(values[j] - initial[j])
        rows.append(dict(
            fit=tag, test=variant, delta_mW_MeV=float(v-v0),
            reference_sigma_MeV=ref["sigma_MeV"], reference_DY_MeV=ref["DY_MeV"],
            reference_max_signed_pull=ref["max_signed_pull"],
            reference_pull_same_nuisance=same_parameter,
            **info,
        ))
    write_csv(out / "refits.csv", rows)
    (out / "refits.json").write_text(json.dumps(rows, indent=2, allow_nan=False) + "\n")


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("base", type=Path)
    args = parser.parse_args()
    compare(args.base, args.base / "checks")
