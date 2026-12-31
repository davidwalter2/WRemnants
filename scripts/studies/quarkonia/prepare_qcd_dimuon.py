"""Make an mll-only stack input with QCD free of generator dimuon overlaps.

Use the original all-process plotting file and the --qcdDimuonSources
histmaker output. Select category zero before combining MC processes.
"""

import argparse
import json
import shlex
import sys
from pathlib import Path

import h5py
import hist
import numpy as np
from wums import ioutils

from wremnants.utilities.io_tools.base_io import load_results_h5py

QCD = "QCDmuEnrichPt15_2016PostVFP"
MASS = "lowMassDimuonMll"
REGION = {"mt": 2, "relIso": 0}


def prepare(original, refresh, output):
    baseline = load_results_h5py(original)
    rerun = load_results_h5py(refresh)
    old, new = baseline[QCD], rerun[QCD]
    assert old["event_count"] == new["event_count"]
    assert sorted(old["dataset"]["filepaths"]) == sorted(new["dataset"]["filepaths"])
    assert old["dataset"]["xsec"] == new["dataset"]["xsec"]
    lumi = baseline["SingleMuon_2016PostVFP"]["lumi"]
    norm = 1000 * lumi * new["dataset"]["xsec"]
    scale = norm / new["weight_sum"]
    ref = old["output"][MASS].get() * (norm / old["weight_sum"])
    inclusive = new["output"][MASS].get() * scale
    split = new["output"][MASS + "BySource"].get() * scale
    rebuilt = split[{"dimuonParent": sum}]
    assert ref.axes == inclusive.axes == rebuilt.axes
    np.testing.assert_allclose(ref.axes["relIso"].edges, [0, 0.15, np.inf])
    np.testing.assert_allclose(ref.axes["mt"].edges, [0, 20, 40, np.inf])
    for field in ("values", "variances"):
        np.testing.assert_allclose(getattr(inclusive, field)(), getattr(rebuilt, field)())
        np.testing.assert_allclose(
            getattr(inclusive[REGION], field)(), getattr(ref[REGION], field)()
        )
    keep = split[{"dimuonParent": hist.loc(0)}]
    yields = {
        str(p): float(split[{**REGION, "dimuonParent": hist.loc(p)}].sum().value)
        for p in split.axes["dimuonParent"]
    }
    audit = {
        "prepare": shlex.join(sys.argv),
        "original": original.filename,
        "source_file": refresh.filename,
        "production": rerun["meta_info"]["command"],
        "git_hash": rerun["meta_info"]["git_hash"],
        "selection": (
            "Keep 0 only. Reject events with a common listed GenPart parent "
            "of mu+ and mu-, including nonprompt decays."
        ),
        "source_code": Path(__file__).with_name("qcd_dimuon.py").read_text(),
        "lumi_fb": lumi,
        "processed_events": int(new["event_count"]),
        "before_original": ref[REGION].sum().value,
        "before_rerun": inclusive[REGION].sum().value,
        "max_bin_diff": float(
            np.max(np.abs(ref[REGION].values() - inclusive[REGION].values()))
        ),
        "mt_ge40_iso_lt015_by_pdgid": yields,
        "kept_stat": float(np.sqrt(keep[REGION].sum().variance)),
    }
    print(json.dumps(audit, indent=2))
    baseline["meta_info"]["qcd_dimuon"] = audit
    # The input already contains MC scaled to the recorded luminosity. Use
    # its weight_sum so that the plotter retains exactly the same convention.
    old["output"][MASS] = ioutils.H5PickleProxy(keep * (old["weight_sum"] / norm))
    with h5py.File(output, "w") as dest:
        for key, result in baseline.items():
            if key != "meta_info":
                outputs = result["output"]
                result["output"] = {MASS: outputs[MASS]}
                uncorr = MASS + "_upsilonUncorr"
                if uncorr in outputs:
                    result["output"][uncorr] = outputs[uncorr]
                # The HDF5 writer serializes proxy.obj, so resolve lazy reads.
                for proxy in result["output"].values():
                    mass = proxy.get()
                    assert mass.axes == ref.axes
            ioutils.pickle_dump_h5py(key, result, dest)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    for name in ("original", "refresh", "output"):
        parser.add_argument(name, type=Path)
    args = parser.parse_args()
    if args.output.resolve() in {args.original.resolve(), args.refresh.resolve()}:
        parser.error("Choose a separate output path")
    with h5py.File(args.original) as original, h5py.File(args.refresh) as refresh:
        prepare(original, refresh, args.output)
