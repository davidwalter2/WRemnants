"""Replace five named MC samples without copying or modifying the production files.

Datagroups.processScaleFactor uses each member's xsec/weight_sum and the observed
luminosity. The MC-only histmaker normalizes both yields and weight_sum to 1/fb.
"""
import argparse
import json
from pathlib import Path

import h5py
import numpy as np
from wums import ioutils

DY = ["Zmumu0p2to2", "Zmumu2to10"]
Y = [f"Upsilon{i}SToMuMu" for i in range(1, 4)]
SAMPLES = [s + "_2016PostVFP" for s in DY + Y]
NFILES = dict(zip(SAMPLES, [157, 2494, 22, 11, 8]))


def read(file, key):
    return ioutils.pickle_load_h5py(file[key])


def build(pre, veto, refresh, output, smoke):
    old = read(veto, "meta_info")
    new = read(refresh, "meta_info")
    ref = read(pre, "meta_info")
    assert "noLowMassDimuonVeto" not in ref["args"]
    assert set(pre).difference(SAMPLES) == set(veto).difference(SAMPLES)
    assert set(refresh) == set(SAMPLES) | {"meta_info"}
    assert set(SAMPLES).issubset(veto)
    for meta in (old, new):
        assert not meta["args"]["noLowMassDimuonVeto"]
        assert not meta["args"]["invertLowMassDimuonVeto"]
    keys = ["pt", "mcStatFolds", "mcStatFoldSeed", "muonScaleVariation",
            "muonResponseSplines", "pixelMultiplicityWeights", "recoilUnc",
            "unfolding", "poiAsNoi", "noMtGenCut", "unfoldingBins"]
    for key in keys:
        assert ref["args"][key] == old["args"][key] == new["args"][key], key
    assert new["args"]["upsilonCorr"] == "upsilonUnfoldedHelicity"
    assert new["args"]["upsilonIsoSF"] == "default"
    assert new["args"]["maxFiles"] == (1 if smoke else -1)
    data = "SingleMuon_2016PostVFP"
    lumi = read(veto, data)["lumi"]
    assert np.isclose(lumi, read(pre, data)["lumi"])
    audit = {"lumi_fb": lumi, "samples": {}}
    for key in SAMPLES:
        result = read(refresh, key)
        oldres = read(veto, key)
        scale = 1000 * lumi * result["dataset"]["xsec"] * result.get("gen_filter_eff", 1) / result["weight_sum"]
        assert np.isclose(scale, lumi)
        h = result["output"]["nominal"].get()
        oldh = oldres["output"]["nominal"].get()
        assert h.axes == oldh.axes and h.axes["mcStatFold"].size == 2
        assert np.allclose(h.axes["mt"].edges, [0, 20, 40, np.inf])
        assert np.allclose(h.axes["relIso"].edges, [0, 0.15, np.inf])
        assert np.isfinite(h.values(flow=True)).all() and h.values().sum() > 0
        if key.startswith("Upsilon"):
            iso = result["output"]["nominal_upsilonIsoSF"].get()
            hel = result["output"]["nominal_upsilonUnfoldedHelicity_Corr"].get()
            assert iso.axes["upsilonIsoEigen"].size == 30 and hel.axes["vars"].size > 1
        files = result["dataset"]["filepaths"]
        if not smoke:
            assert len(files) == len(set(files)) == NFILES[key], key
            # The 2–10 GeV production gained 46 files since December 13.
            assert result["event_count"] >= oldres["event_count"], key
            assert set(files).issuperset(oldres["dataset"]["filepaths"]), key
        audit["samples"][key] = dict(
            events=int(result["event_count"]), files=len(files), scale=scale,
            previous_events=int(oldres["event_count"]),
            sr=float(h[{"mt": 2, "relIso": 0}].values().sum() * scale),
            abcd=float(h.values().sum() * scale),
        )
    audit["sources"] = {k: {"path": file.filename, "command": m["command"],
                            "git_hash": m["git_hash"]}
                        for k, file, m in [("pre",pre,ref),("veto",veto,old),("refresh",refresh,new)]}
    print(json.dumps(audit, indent=2))
    old["sample_refresh"] = audit
    for k in ("upsilonCorr", "upsilonIsoSF"):
        old["args"][k] = new["args"][k]
    # Only point-weight response templates are used across both productions.
    old["args"]["muonResponseFolded"] = False
    tmp = output.with_suffix(".partial")
    with h5py.File(tmp, "w") as dest:
        ioutils.pickle_dump_h5py("meta_info", old, dest)
        for key in set(veto) - {"meta_info"}:
            source = refresh if key in SAMPLES else veto
            dest[key] = h5py.ExternalLink(source.filename, "/" + key)
    with h5py.File(tmp, "r") as check:
        assert set(check) == set(veto)
        for key in SAMPLES:
            assert read(check, key)["event_count"] == audit["samples"][key]["events"]
    tmp.replace(output)
    output.with_suffix(".json").write_text(json.dumps(audit, indent=2)+"\n")


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    for name in ("pre", "veto", "refresh", "output"):
        p.add_argument(name, type=Path)
    p.add_argument("--smoke", action="store_true")
    a = p.parse_args()
    with h5py.File(a.pre) as f0, h5py.File(a.veto) as f1, h5py.File(a.refresh) as f2:
        build(f0, f1, f2, a.output, a.smoke)
