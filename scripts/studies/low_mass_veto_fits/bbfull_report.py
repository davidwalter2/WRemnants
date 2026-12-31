"""Validate the extended ABCD comparisons. Store only mass differences in summaries."""
import argparse
import hashlib
import json
import math
from pathlib import Path

import h5py
import numpy as np
from rabbit import io_tools
from wums import output_tools

from report import MEV, POI, read_fit, write_csv


TYPES = {"bblite": "gamma", "bbfull": "normal-multiplicative", "bbgamma": "gamma"}
TERMS = ["binByBinStat", "mcStatDebias", "mcStat", "Fake", "QCDscaleZmumuLowMassMiNNLO",
         "CMS_Quarkonia", "upsilon_iso_sf", "upsilon_unfolded"]
KINDS = ("inflated", "debiased")


def check_profile(study, variant, tag, *, excursion=False):
    folder = study / "diagnostics"
    if variant != "bbfull":
        folder /= variant
    if excursion:
        path = min(folder.glob(f"{tag}_snapshot_[0-9]*.json"),
                   key=lambda p: int(p.stem.rsplit("_", 1)[1]))
    else:
        path = folder / f"{tag}.json"
    replay = json.loads(path.read_text())
    assert replay["variant"] == variant and replay["tag"] == tag
    assert replay["bb_type"] == TYPES.get(variant, "normal-multiplicative")
    assert replay["n_active"] > 0 and replay["n_nonfinite"] == 0
    assert replay["nonpositive_bins"] == replay["nonfinite_bins"] == 0
    assert abs(replay["replay_minus_reference"]) < 1e-5
    assert replay["max_abs_profile_score"] < 1e-6
    if not excursion or variant == "bbgamma":
        assert replay["n_nonpositive"] == 0
    if excursion:
        assert Path(replay["fit"]).is_file()
        assert len(replay["upsilon_pulls"]) == 3 and min(replay["upsilon_pulls"].values()) > 10
    return replay


def inspect(base, study, variant, sample, treatment, diagnostic=False):
    tag = f"{sample}_abcd_{treatment}"
    lite = variant == "bblite"
    debiased = treatment == "debiased"
    original = base / "fits" / tag / "fitresults.hdf5"
    path = original if lite and not debiased else study / variant / tag / original.name
    covariance_pass = variant == "bbgamma" and (path.parent / "postfit" / path.name).is_file()
    if covariance_pass:
        path = path.parent / "postfit" / path.name
    with h5py.File(path) as f:
        result, meta = io_tools.get_fitresult(f, meta=True)
        opts = meta["meta_info"]["args"]
        source = base / "inputs" / f"WMass_eta_pt_charge_relIso_mt_{tag}" / "WMass.hdf5"
        assert source.samefile(opts["filename"])
        assert opts["paramModel"] == [["SmoothExtendedABCDIsoMT", "Fake", "ch0"]]
        assert opts["covMode"] == "observed"
        assert opts["binByBinStatMode"] == ("lite" if lite else "full")
        assert opts["binByBinStatType"] in (("automatic", "gamma") if lite else (TYPES[variant],))
        assert not any(opts[k] for k in ("noBinByBinStat", "binByBinStatDynamic", "minBBKstat"))
        assert opts["mcStatDebias"] == ("kfold" if debiased else "none")
        if debiased:
            assert opts["mcStatDebiasCov"] == "sandwich"
            assert opts["mcStatFoldMinKstat"] == 30 and opts["mcStatFoldBound"] == 0.5
            assert opts["mcStatFoldMaxDeviation"] == 0.1
        assert opts["noFit"] == ((lite and debiased) or covariance_pass)
        if covariance_pass:
            assert debiased
            snapshot = path.parents[1] / "fitresults_snapshot.hdf5"
            assert snapshot.samefile(opts["externalPostfit"])
            with h5py.File(snapshot) as saved:
                assert saved.attrs["reason"] == "converged"
                params = result["parms"].get()
                np.testing.assert_array_equal(list(params.axes["parms"]), saved["parms"].asstr()[:])
                np.testing.assert_allclose(params.values(), saved["x"][:], atol=1e-9, rtol=0)
        with h5py.File(original) as old:
            prior = io_tools.get_fitresult(old)
            ref = prior["parms"].get()
            reference = ref[{"parms": POI}]
            if lite:
                np.testing.assert_allclose(result["parms"].get().values(), ref.values(), rtol=0, atol=1e-9)
                np.testing.assert_array_equal(result["parms"].get().axes["parms"], ref.axes["parms"])
        names, post, _ = io_tools.get_pulls_and_constraints(result)
        _, pre, err = io_tools.get_pulls_and_constraints(result, prefit=True)
        pulls = np.divide(post-pre, err, out=np.zeros_like(post), where=err > 0)
        assert np.isfinite(pulls).all()
        i = np.abs(pulls).argmax()
        assert names[i] != POI
        upsilon = {str(name): float(pull) for name, pull in zip(names, pulls)
                   if str(name).startswith("CMS_Upsilon")}
        print("Checking", variant, tag, flush=True)
    mass, info, impacts = read_fit(path)
    assert info["binByBinStatScaleForMW"] == (1.0 if debiased else 1.26)
    assert not info["muonResponseFolded"]
    assert info["covariance"] == "valid", (tag, variant, info["covariance"])
    assert info["sigma_MeV"] and -1e-7 < info["edm"] < 1e-5, (tag, variant, info["edm"])
    assert info["optimizer_code"] in ({None} if opts["noFit"] else {0, 2})
    if diagnostic:
        assert tag == "post_abcd_inflated" and variant == "bbgamma"
        assert names[i] == "CMS_Upsilon1S" and pulls[i] > 10
    else:
        assert abs(pulls[i]) < 5, (variant, tag, names[i], pulls[i])
    if not lite:
        assert path.samefile(check_profile(study, variant, tag)["fit"])
    assert all(math.isfinite(v) for v in impacts.values())
    if debiased:
        np.testing.assert_allclose(impacts["mcStat"]**2,
                                   impacts["binByBinStat"]**2 + impacts["mcStatDebias"]**2, atol=1e-7)
        if lite:
            np.testing.assert_allclose(info["sigma_MeV"]**2 - MEV**2*reference.variance,
                                       impacts["mcStatDebias"]**2, atol=1e-7)
    else:
        impacts["mcStat"] = impacts["binByBinStat"]
    record = dict(variant=variant, sample=sample, treatment=treatment, constraint=TYPES[variant],
                  delta_from_lite_MeV=MEV*(mass-reference.value), sigma_MeV=info["sigma_MeV"],
                  edm=info["edm"], covariance=info["covariance"], status=info["optimizer_code"],
                  covariance_pass=opts["noFit"],
                  pull_name=str(names[i]), largest_pull=float(pulls[i]),
                  **{f"pull_{j}S": upsilon.get(f"CMS_Upsilon{j}S") for j in (1, 2, 3)},
                  **{name: impacts.get(name) for name in TERMS})
    return MEV * mass, record


def compare(base, study, variants, unstable):
    fits, comparisons = [], []
    for method in KINDS:
        for variant in variants:
            m0, pre = inspect(base, study, variant, "pre", method)
            fits.append(pre)
            if method == "inflated" and variant in unstable:
                for model in ([variant, "bbwarm"] if variant == "bbfull" else [variant]):
                    check_profile(study, model, "post_abcd_inflated", excursion=True)
                comparisons.append(dict(variant=variant, treatment=method,
                                        delta_mW_MeV=None, pre_sigma_MeV=pre["sigma_MeV"],
                                        post_sigma_MeV=None, delta_vs_lite_MeV=None,
                                        post_DY_MeV=None, post_status="extreme upsilon pulls"))
                continue
            m1, post = inspect(base, study, variant, "post", method)
            fits.append(post)
            comparisons.append(dict(variant=variant, treatment=method,
                                    delta_mW_MeV=m1-m0, pre_sigma_MeV=pre["sigma_MeV"],
                                    post_sigma_MeV=post["sigma_MeV"],
                                    delta_vs_lite_MeV=post["delta_from_lite_MeV"]-pre["delta_from_lite_MeV"],
                                    post_DY_MeV=post["QCDscaleZmumuLowMassMiNNLO"],
                                    post_status="checked"))
    return fits, comparisons


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("base")
    parser.add_argument("study")
    parser.add_argument("--variants", choices=list(TYPES), nargs="+", default=list(TYPES))
    parser.add_argument("--unstable-inflated", nargs="+", choices=["bbgamma", "bbfull"], default=[],
                        help="Exclude the post-veto result only after checking its saved excursion.")
    parser.add_argument("--diagnostic-gamma", action="store_true",
                        help="Check and save the extreme gamma result separately from the comparison.")
    args = parser.parse_args()
    work = Path(args.study)
    if args.diagnostic_gamma:
        _, record = inspect(Path(args.base), work, "bbgamma", "post", "inflated", diagnostic=True)
        write_csv(work / "diagnostics" / "diagnostic_gamma.csv", [record])
        print(json.dumps(record, indent=2, allow_nan=False, default=float))
        raise SystemExit
    fits, comparisons = compare(Path(args.base), work, args.variants, args.unstable_inflated)
    output = work / "diagnostics"
    output.mkdir(exist_ok=True)
    warm = output / "snapshots/bbgamma/post_unit_ordinary.hdf5"
    if "bbgamma" in args.variants and warm.exists():
        with h5py.File(warm) as snap:
            assert snap.attrs["reason"] == "converged"
            parameters = dict(zip(snap["parms"].asstr()[:], snap["x"][:]))
            rates = {f"pull_{j}S": float(parameters[f"CMS_Upsilon{j}S"]) for j in (1, 2, 3)}
        write_csv(output / "gamma_unit_start.csv", [rates])
    suffix = "" if args.variants == list(TYPES) else "_" + "_".join(args.variants)
    write_csv(output / f"fits{suffix}.csv", fits)
    write_csv(output / f"comparison{suffix}.csv", comparisons)
    scripts = {s.name: hashlib.sha256(s.read_bytes()).hexdigest()
               for s in Path(__file__).parent.glob("*") if s.suffix in (".sh", ".py")}
    output_tools.write_logfile(output, "validation" + suffix, args=args, wd=Path.cwd(),
                               meta_info={"sha256": scripts})
    print(json.dumps(comparisons, indent=2, allow_nan=False))
