"""Compare two dense W-mass tensors from run.sh and print a JSON audit.

Read only the nominal arrays, MC-stat folds, names and metadata. The large
systematic templates are checked for presence without loading their contents.
"""

import argparse
import json
from pathlib import Path

import h5py
import hdf5plugin  # noqa: F401
import numpy as np
from wums import ioutils


AXES = {"sr": "eta_pt_charge", "abcd": "eta_pt_charge_relIso_mt"}
INFLATION = 1.26


def require(valid, message):
    if not valid:
        raise ValueError(message)


def array(file, key):
    data = file[key]
    require(data.size <= 2_000_000, f"Unexpectedly large {key} in {file.filename}")
    values = data[...].reshape(data.attrs.get("original_shape", data.shape))
    require(np.isfinite(values).all(), f"Nonfinite {key} in {file.filename}")
    return values


def counts(procs, values):
    return dict(zip(procs, values.sum(axis=0).tolist()))


def check_folds(file, procs, norm, var):
    nf = array(file, "hnorm_folds")
    vf = array(file, "hsumw2_folds")
    require(nf.shape == vf.shape == (2, *norm.shape), "Expected two MC-stat folds")
    require((vf >= 0).all(), "Negative fold variance")
    require("hlogk_folds" in file, "Missing folded systematic templates")
    delta = nf.sum(axis=0) - norm
    require(np.allclose(delta, 0, atol=1e-9), "Fold yields do not sum to nominal")

    # Rabbit replaces a negative fold pair by equal shares of the clipped
    # total and sets both split variances to zero. Fake is always shared.
    flat = (nf == norm[None, ...] / 2).all(axis=0) & (vf == 0).all(axis=0)
    require(flat[:, procs.index("Fake")].all(), "Fake must be shared across folds")
    for i, proc in enumerate(procs):
        if proc != "Fake":
            require(np.any(vf[:, :, i] > 0), f"Missing MC-stat split for {proc}")
    residual = vf.sum(axis=0) - var
    mismatch = np.abs(residual) > 1e-9
    require(not (mismatch & ~flat).any(), "Unexpected split variance mismatch")
    return {
        "count": len(nf),
        "yield_sum_max_abs_difference": float(np.abs(delta).max()),
        "variance_sum_max_abs_difference": float(np.abs(residual).max()),
        "variance_mismatch_bins_with_equal_shares_and_no_split_variance": counts(
            procs, mismatch
        ),
        "fake_shared": True,
    }


def check_nuisances(names, post):
    require("massShiftW100MeV" in names, "Missing W mass parameter")
    families = {
        "low_mass_dy_fine": "QCDscaleZmumuLowMassfine_",
        "low_mass_dy_inclusive": "QCDscaleZmumuLowMassinclusive_",
        "upsilon_normalizations": "CMS_Upsilon",
        "upsilon_isolation": "upsilonIsoSF_",
        "upsilon_helicity": "upsilonUnfolded_",
    }
    sizes = {k: sum(n.startswith(prefix) for n in names) for k, prefix in families.items()}
    if post:
        require(all(sizes.values()), f"Missing post-veto nuisance family in {sizes}")
        for i in range(1, 4):
            require(f"CMS_Upsilon{i}S" in names, f"Missing Upsilon({i}S) normalization")
        require(sizes["upsilon_isolation"] == 30, "Expected 30 isolation eigenvectors")
    else:
        require(not any(sizes.values()), f"Unexpected reference uncertainties in {sizes}")
    return sizes


def inspect(path, post, region, debiased):
    with h5py.File(path, "r") as f:
        require("hlogk" in f, f"Missing systematic templates in {path}")
        procs = f["hprocs"].asstr()[...].tolist()
        systs = f["hsysts"].asstr()[...].tolist()
        meta = ioutils.pickle_load_h5py(f["meta"])
        args = meta["meta_info"]["args"]
        channel = meta["channel_info"]["ch0"]
        axes = channel["axes"]
        expected = {"Fake", "PhotonInduced", "TopVV", "W", "Z"}
        if post:
            expected.add("Quarkonia")
        require(sorted(procs) == sorted(expected), f"Unexpected processes in {path}: {procs}")
        # ZmumuLowMass is a component of Z and has no separate hnorm column.
        excluded = {"QCD"} if post else {"QCD", "ZmumuLowMass", "Quarkonia"}
        require(set(args["excludeProcGroups"]) == excluded, "Wrong process exclusions")
        require(args["realData"], "Expected observed data")
        require(args["mcStatFolds"] == (2 if debiased else 0), "Wrong fold setting")
        scale = 1.0 if debiased else INFLATION
        require(args["binByBinStatScaleForMW"] == scale, "Wrong MC-stat scale")
        require("_".join(a.name for a in axes) == AXES[region], "Wrong fit axes")
        data, norm, var = (array(f, k) for k in ("hdata_obs", "hnorm", "hsumw2"))
        require(data.shape == (np.prod([a.size for a in axes]),), "Wrong data size")
        require(norm.shape == var.shape == (data.size, len(procs)), "Wrong tensor size")
        require((var >= 0).all(), "Negative MC variance")
        require((data >= 0).all() and data.sum() > 0, "Invalid observed counts")
        require((norm.sum(axis=0) > 0).all(), "Empty process")
        result = {
            "path": str(path),
            "input": args["inputFile"],
            "excluded_groups": sorted(excluded),
            "lumi_fb": float(channel["lumi"]),
            "bins": data.size,
            "observed": float(data.sum()),
            "process_yields": counts(procs, norm),
            "process_variances": counts(procs, var),
            "nuisances": len(systs),
            "nuisance_counts": check_nuisances(systs, post),
        }
        if debiased:
            result["folds"] = check_folds(f, procs, norm, var)
        else:
            require(
                not {"hnorm_folds", "hsumw2_folds", "hlogk_folds"}.intersection(f),
                "Unexpected folds in inflated tensor",
            )
        return result, procs, systs, data, norm, var


def compare(inputs, sample, region):
    report = {"sample": sample, "region": region}
    if region == "abcd":
        report["fake_note"] = "Fake is the input template for the simultaneous model."
    tensors = []
    for treatment in ("inflated", "debiased"):
        name = f"WMass_{AXES[region]}_{sample}_{region}_{treatment}"
        result, *arrays = inspect(
            inputs / name / "WMass.hdf5", sample == "post", region, treatment == "debiased"
        )
        report[treatment] = result
        tensors.append(arrays)

    (pi, si, di, ni, vi), (pd, sd, dd, nd, vd) = tensors
    for key in ("input", "lumi_fb"):
        require(report["inflated"][key] == report["debiased"][key], f"Different {key}")
    require(pi == pd, "Process order differs")
    require(sorted(si) == sorted(sd), "Nuisance names differ")
    require(np.array_equal(di, dd), "Observed data differ")
    require(np.allclose(ni, nd, rtol=1e-11, atol=1e-9), "Nominal yields differ")
    require(np.array_equal(vi > 0, vd > 0), "Variance support differs")
    ratio = vi[vd > 0] / vd[vd > 0]
    require(np.allclose(ratio, INFLATION**2, rtol=1e-11, atol=1e-12), "Wrong variance ratio")
    report["comparison"] = {
        "identical_observations": True,
        "identical_nuisance_order": si == sd,
        "nominal_max_abs_difference": float(np.abs(ni - nd).max()),
        "variance_ratio_min": float(ratio.min()),
        "variance_ratio_max": float(ratio.max()),
        "expected_variance_ratio": INFLATION**2,
    }
    return report


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("inputs", type=Path)
    parser.add_argument("sample", choices=["pre", "post"])
    parser.add_argument("region", choices=AXES)
    params = parser.parse_args()
    results = compare(params.inputs, params.sample, params.region)
    print(json.dumps(results, indent=2, allow_nan=False))
