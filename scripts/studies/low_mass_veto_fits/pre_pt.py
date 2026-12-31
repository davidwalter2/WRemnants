"""Attach the five no-veto samples to the reference and check the SR comparison."""

import argparse
import json
from pathlib import Path

import h5py
import hdf5plugin  # noqa: F401
import numpy as np
from wums import ioutils

from audit import array
from overlay import SAMPLES, read


def prepare(study, out):
    audit = json.loads((study / "hist/post.json").read_text())
    source = audit["sources"]
    refresh = out / "hist" / Path(source["refresh"]["path"]).name
    dest = out / "hist/pre.hdf5"
    with (h5py.File(source["pre"]["path"]) as base,
          h5py.File(source["refresh"]["path"]) as veto,
          h5py.File(refresh) as new):
        meta = read(base, "meta_info")
        update = read(new, "meta_info")
        args = update["args"]
        assert "noLowMassDimuonVeto" not in meta["args"]
        assert args["noLowMassDimuonVeto"] and not args["invertLowMassDimuonVeto"]
        assert update["git_hash"] == source["refresh"]["git_hash"]
        assert set(new) == set(SAMPLES) | {"meta_info"}
        assert not any(k.startswith(("JPsi", "Psi2S")) for k in base)
        for k in ("pt", "mcStatFolds", "muonScaleVariation", "pixelMultiplicityWeights"):
            assert args[k] == meta["args"][k]
        assert args["upsilonCorr"] == "upsilonUnfoldedHelicity"
        assert args["upsilonIsoSF"] == "default"
        lumi = read(base, "SingleMuon_2016PostVFP")["lumi"]
        ref = read(base, "Zmumu2to10_2016PostVFP")["output"]["nominal"].get()
        assert np.allclose(ref.axes["mt"].edges, [0, 20, 40, np.inf])
        assert np.allclose(ref.axes["relIso"].edges, [0, 0.15, np.inf])
        assert np.array_equal(ref.axes["pt"].edges, np.arange(26, 59))
        yields = {}
        for name in SAMPLES:
            result, prev = read(new, name), read(veto, name)
            assert set(result["dataset"]["filepaths"]) == set(prev["dataset"]["filepaths"])
            assert result["event_count"] == prev["event_count"]
            scale = (1000 * lumi * result["dataset"]["xsec"]
                     * result.get("gen_filter_eff", 1) / result["weight_sum"])
            assert np.isclose(scale, lumi)
            h = result["output"]["nominal"].get()
            assert h.axes == ref.axes
            sr = h[{"mt": 2, "relIso": 0}].project("pt").values() * scale
            assert np.isfinite(sr).all() and sr.sum() > audit["samples"][name]["sr"]
            yields[name] = sr.tolist()
            print(name, "SR", sr.sum())
        meta["pre_veto_refresh"] = dict(path=str(refresh), command=update["command"],
                                        git_hash=update["git_hash"], sr_pt=yields,
                                        reference=base.filename)
        with h5py.File(dest.with_suffix(".partial"), "w") as f:
            ioutils.pickle_dump_h5py("meta_info", meta, f)
            for name in sorted((set(base) | set(new)) - {"meta_info"}):
                src = new if name in SAMPLES else base
                f[name] = h5py.ExternalLink(src.filename, "/" + name)
        dest.with_suffix(".partial").replace(dest)


def bin_yields(path):
    block = path.read_text().split("Overlay bin yields before display scaling")[-1]
    return json.JSONDecoder().raw_decode(block)[0]


def check_low_mass(study, out, sample):
    """Compare each displayed bin to the original plot minus the hidden prompt yields."""
    infile = out / "hist/pre.hdf5" if sample == "pre" else study / "hist/post.hdf5"
    with h5py.File(infile) as f:
        lumi = read(f, "SingleMuon_2016PostVFP")["lumi"]

        def sr_pt(name):
            proc = read(f, f"{name}_2016PostVFP")
            scale = (1000 * lumi * proc["dataset"]["xsec"]
                     * proc.get("gen_filter_eff", 1) / proc["weight_sum"])
            h = proc["output"]["nominal"].get()
            return h[{"mt": 2, "relIso": 0}].project("pt").values() * scale

        high = sr_pt("Zmumu") + sr_pt("Ztautau")
        low = sum(sr_pt(name) for name in ("Zmumu0p2to2", "Zmumu2to10", "Zmumu10to50", "Ztautau10to50"))
    stem = f"pt_{sample}VetoSR_predictions"
    before = bin_yields(out / "plots" / f"{stem}.log")
    after = bin_yields(out / "plots" / f"{stem}_lowMass.log")
    assert set(after) == {"Fake", "Z", "Quarkonia", "ExcludedPrediction"}
    for key in ("Fake", "Quarkonia"):
        np.testing.assert_allclose(after[key], before[key], rtol=1e-9)
    np.testing.assert_allclose(before["Z"], high + low, rtol=1e-9)
    np.testing.assert_allclose(after["Z"], low, rtol=1e-9)
    hidden = high + before["W"] + before["Rare"]
    alt = np.array(after["ExcludedPrediction"])
    np.testing.assert_allclose(alt, before["ExcludedPrediction"] - hidden, rtol=1e-9)
    stack = low + after["Fake"] + after["Quarkonia"]
    ratio = alt / stack
    assert len(ratio) == 32 and np.isfinite(ratio).all()
    print(sample, "All bins agree. Ratio range", ratio.min(), ratio.max())


def check_post(study, out):
    with h5py.File(study / "hist/post.hdf5") as f:
        meta = read(f, "meta_info")
        assert not meta["args"]["noLowMassDimuonVeto"]
        assert not meta["args"]["invertLowMassDimuonVeto"]
        audit = meta["sample_refresh"]["samples"]
        direct = sum(audit[k]["sr"] for k in SAMPLES)
    with h5py.File(study / "inputs/WMass_eta_pt_charge_post_sr_inflated/WMass.hdf5") as f:
        observed = array(f, "hdata_obs").reshape(48, 32, 2).sum(axis=(0, 2))
        procs = f["hprocs"].asstr()[...].tolist()
        nominal = array(f, "hnorm").reshape(48, 32, 2, len(procs)).sum(axis=(0, 2))
        reference = dict(zip(procs, nominal.T))
        reference["Rare"] = reference.pop("PhotonInduced") + reference.pop("TopVV")
        full = nominal.sum(axis=1)
    for suffix in ("", "_predictions"):
        tag = f"postVetoSR{suffix}.log"
        values = bin_yields(out / "plots" / f"pt_{tag}")
        varied = bin_yields(out / "plots" / f"pt_massShiftW10MeVUp_{tag}")
        up, down = [np.array(varied.pop("massWeightWmassShiftW10MeV" + sign)) / full - 1
                    for sign in ("Up", "Down")]
        assert np.isfinite([up, down]).all()
        assert up[16] > 0 > down[16] and up[5] < 0 < down[5]
        assert values.keys() == varied.keys()
        for name in values:
            np.testing.assert_allclose(values[name], varied[name], rtol=1e-10)
        if not suffix:
            np.testing.assert_array_equal(values.pop("Data"), observed)
        alt = np.asarray(values.pop("ExcludedPrediction"))
        assert values.keys() == reference.keys()
        for name in reference:
            np.testing.assert_allclose(values[name], reference[name], rtol=1e-9)
        fake = reference["Fake"].sum()
        print(tag, "observed", observed.sum(), "full", full.sum(), "excluded", alt.sum(),
              "direct", direct, "nonprompt full", fake,
              "nonprompt excluded", fake + direct + alt.sum() - full.sum())
        print("Excluded/full", (alt/full).min(), (alt/full).max(),
              "Data/full", (observed/full).min(), (observed/full).max(),
              "10 MeV changes at 42–43 GeV", up[16], down[16])


def check(study, out, mass=False):
    with h5py.File(out / "hist/pre.hdf5") as f:
        sr = read(f, "meta_info")["pre_veto_refresh"]["sr_pt"]
    with h5py.File(study / "inputs/WMass_eta_pt_charge_pre_sr_inflated/WMass.hdf5") as f:
        def project(x):
            return x.reshape(48, 32, 2).sum(axis=(0, 2))
        reference = project(array(f, "hnorm").sum(axis=1))
        observed = project(array(f, "hdata_obs"))
        fake = project(array(f, "hnorm")[:, f["hprocs"].asstr()[...].tolist().index("Fake")])
    for tag in ("preVetoSR", "preVetoSR_predictions"):
        path = out / "plots" / f"pt_{tag}.log"
        values = bin_yields(path)
        if mass:
            varied = bin_yields(out / "plots" / f"pt_massShiftW10MeVUp_{tag}.log")
            shifts = [np.array(varied.pop("massWeightWmassShiftW10MeV" + sign))
                      for sign in ("Up", "Down")]
            assert varied.keys() == values.keys()
            for proc in values:
                np.testing.assert_allclose(varied[proc], values[proc], rtol=1e-10)
        alt = np.array(values.pop("ExcludedPrediction"))
        if tag == "preVetoSR":
            np.testing.assert_array_equal(values.pop("Data"), observed)
        np.testing.assert_allclose(alt, reference, rtol=1e-9)
        full = np.sum(list(values.values()), axis=0)
        if mass:
            up, down = [x / full - 1 for x in shifts]
            assert np.isfinite([up, down]).all()
            assert up[16] > 0 > down[16] and up[5] < 0 < down[5]
            print("10 MeV relative changes at 42–43 GeV", up[16], down[16])
        direct = np.sum(list(sr.values()), axis=0)
        np.testing.assert_allclose(values["Quarkonia"], np.sum([sr[k] for k in sr if k.startswith("Upsilon")], axis=0))
        np.testing.assert_allclose(full, reference + direct + values["Fake"] - fake, rtol=1e-9)
        print(path.name, "observed", observed.sum(), "full", full.sum(), "excluded", alt.sum(),
              "direct", direct.sum(), "nonprompt change", np.sum(values["Fake"]) - fake.sum())
        print("Excluded/full", (alt/full).min(), (alt/full).max(),
              "Data/full", (observed/full).min(), (observed/full).max())


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("stage", choices=["prepare", "check", "mass", "post", "pre-low", "post-low"])
    p.add_argument("study", type=Path)
    p.add_argument("out", type=Path)
    a = p.parse_args()
    if a.stage.endswith("-low"):
        check_low_mass(a.study, a.out, a.stage.split("-")[0])
    elif a.stage == "prepare":
        prepare(a.study, a.out)
    elif a.stage == "post":
        check_post(a.study, a.out)
    else:
        check(a.study, a.out, mass=a.stage == "mass")
