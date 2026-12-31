"""Reduce the histmaker outputs of book_histograms.py to one array per category and process.

Axes: eta, pt, recoUT_quantile, charge (length 1 where the category has no such axis), tagIso(5), mll(7), sameSign(2).
Stored per process: values, variances and the values per MC-stat fold (last axis).
"""

import argparse

import h5py
import numpy as np

from wums import ioutils

BASE = "/ceph/submit/data/user/d/david_w/WMassAnalysis/histmaker_results/261230_insitu_abcd"
CATS = ("failIso", "failHLT", "failID")
SAMPLES = ("data", "z", "w", "top", "ewk", "otherdy", "qcd")
AXES = ("eta", "pt", "recoUT_quantile", "charge", "tagIso", "mll", "sameSign", "nNonprompt", "mcStatFold")


def group(name):
    for start, g in (("Zmumu_", "Z"), ("Wplus", "W"), ("Wminus", "W"), ("QCD", "QCD"), ("TT", "Top"), ("Single", "Top")):
        if name.startswith(start):
            return g
    return "EW"  # other DY, Z->tautau, diboson, photon-induced


def ordered(h, fold_name, data):
    names = [fold_name if n == "mcStatFold" else n for n in AXES[: 7 if data else 9]]
    have = list(h.axes.name)
    out = []
    for x in (h.values(),) if data else (h.values(), h.variances()):
        x = np.transpose(x, [have.index(n) for n in names if n in have])
        for i, n in enumerate(names):
            if n not in have:
                x = np.expand_dims(x, i)
        out.append(x)
    return out


def main():
    p = argparse.ArgumentParser()
    p.add_argument("--base", default=BASE)
    args = p.parse_args()
    from wremnants.utilities import common

    fold = common.mc_stat_fold_axis_name
    raw, lumi, edges = [], None, {}
    for s in SAMPLES:
        with h5py.File(f"{args.base}/hist/mz_dilepton_{s}.hdf5") as f:
            for k in f:
                if k.startswith("meta"):
                    continue
                r = ioutils.pickle_load_h5py(f[k])
                data = r["dataset"]["is_data"]
                lumi = r["lumi"] if data else lumi
                raw.append((k, data, None if data else r["dataset"]["xsec"] * r.get("gen_filter_eff", 1) / r["weight_sum"], {c: r["output"][c].get() for c in CATS}))
    for c in CATS:
        out = {}
        for k, data, norm, hs in raw:
            h = hs[c]
            if data:
                out["data"] = ordered(h, fold, True)[0]
                for a in h.axes:
                    if a.name in ("eta", "pt", "recoUT_quantile", "charge", "mll"):
                        edges[a.name] = a.edges
                        out["edges_" + a.name] = a.edges
                continue
            sc = lumi * 1000 * norm
            v, w = ordered(h, fold, False)
            for n in range(3):
                # the 2-nonprompt part of every process is what the ABCD predicts
                key = f"{group(k)}{n}"
                for tag, x in (("val", v[..., n, :].sum(-1) * sc), ("var", w[..., n, :].sum(-1) * sc**2), ("fold", v[..., n, :] * sc)):
                    out[f"{tag}_{key}"] = out.get(f"{tag}_{key}", 0) + x.astype(np.float32 if tag == "fold" else np.float64)
        np.savez_compressed(f"{args.base}/{c}.npz", **out)
        print(c, out["data"].shape, {k[4:]: round(float(v.sum()), 1) for k, v in out.items() if k.startswith("val_")}, "data", out["data"].sum())


if __name__ == "__main__":
    main()
