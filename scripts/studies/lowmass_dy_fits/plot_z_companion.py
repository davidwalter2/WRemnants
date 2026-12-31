#!/usr/bin/env python3
"""Plot the Z dimuon companion veto and measure its data/MC survival ratio by charge."""
import argparse
import csv
import json
import math
from pathlib import Path

import h5py
import hist
import numpy as np
from wums import ioutils


CHARGES = ("plus", "minus")
CATEGORIES = ("pass", "fail")
MASS_OBSERVABLES = ("zmass", "pairmass")
OBSERVABLES = (*MASS_OBSERVABLES, "tagpt")
DATA = "SingleMuon_2016PostVFP"
Z = "Zmumu_2016PostVFP"
def read_hists(paths, lumi, manifest_dir=None, max_dz=None):
    # Multiple jobs per process can have different numbers of generated events.
    # Combine the unscaled histograms and generator weight sums over distinct files.
    samples, inventory = {}, {}
    for path in paths:
        with h5py.File(path, "r") as f:
            if max_dz is not None:
                args = ioutils.pickle_load_h5py(f["meta_info"])["args"]
                if args.get("zCompanionMaxDz") != max_dz:
                    raise ValueError(f"Companion dz threshold mismatch in {path}")
            for name in (n for n in f if n.endswith("_2016PostVFP")):
                r = ioutils.pickle_load_h5py(f[name])
                ds = r["dataset"]
                inputs = ds["filepaths"]
                xsec = None if ds["is_data"] else ds["xsec"] * r.get("gen_filter_eff", 1.)
                meta = inventory.setdefault(name, {"files":set(), "weight_sum":0., "xsec":xsec})
                if name != ds["name"] or xsec != meta["xsec"]:
                    raise ValueError(f"Incompatible shards for {name} in {path}")
                if meta["files"].intersection(inputs) or len(inputs) != len(set(inputs)):
                    raise ValueError(f"Duplicate input file for {name} in {path}")
                meta["files"].update(inputs)
                meta["weight_sum"] += r["weight_sum"]
                if ds["is_data"]:
                    meta["lumi_fb"] = meta.get("lumi_fb",0.) + r["lumi"]
                merged = samples.setdefault(name, {})
                for sign in CHARGES:
                    for obs in OBSERVABLES:
                        for raw in (False, True):
                            key = (sign, obs, raw)
                            hname = f"zcomp_{sign}_{obs}" + ("_raw" if raw else "")
                            h = r["output"][hname].get()
                            if obs == "zmass" and f"zcomp_{sign}_joint" in r["output"]:
                                joint = r["output"][f"zcomp_{sign}_joint" + ("_raw" if raw else "")].get()
                                ref = joint[{"passIso":1, "mt":sum, "failSS":sum}]
                                np.testing.assert_allclose(h.values(flow=True), ref.values(flow=True),
                                                           atol=1.e-6, rtol=1.e-8)
                                np.testing.assert_allclose(h.variances(flow=True), ref.variances(flow=True),
                                                           atol=1.e-6, rtol=1.e-8)
                            if key in merged:
                                merged[key] += h
                            else:
                                merged[key] = h
    if manifest_dir is not None:
        expected = {}
        for mpath in sorted(manifest_dir.glob("*.json")):
            for name, items in json.loads(mpath.read_text()).items():
                expected.setdefault(name,set()).update(items)
        if {n:m["files"] for n,m in inventory.items()} != expected:
            raise ValueError("Actual input files differ from requested shard manifests")
        np.testing.assert_allclose(inventory[DATA]["lumi_fb"],lumi,rtol=1e-6)
    if not {Z, DATA} <= samples.keys():
        raise ValueError("Both inclusive DY and SingleMuon are required")
    for name, s in samples.items():
        m = inventory[name]
        m["files"] = len(m["files"])
        m["scale"] = 1. if name == DATA else 1000 * lumi * m["xsec"] / m["weight_sum"]
        for sign in CHARGES:
            for raw in (False, True):
                total = s[sign, "zmass", raw]
                companion = s[sign, "pairmass", raw]
                for i in (0, 1):
                    for getter in ("values","variances"):
                        z = getattr(total[i,:], getter)(flow=True)
                        c = getattr(companion[i,:], getter)(flow=True)
                        pt = getattr(s[sign,"tagpt",raw][i,:], getter)(flow=True)
                        np.testing.assert_allclose(c.sum(),z.sum(),rtol=1e-8,atol=1e-6)
                        np.testing.assert_allclose(pt.sum(),z.sum(),rtol=1e-8,atol=1e-6)
                    counts = companion[i,:].values(flow=True)
                    axis = companion.axes[1]
                    end_low = int(axis.traits.underflow) + axis.index(12.)
                    if i == 1 and (counts[0] or np.any(counts[end_low:])):
                        raise ValueError(f"{name} has fail-veto mass outside [0,12)")
                    if i == 0 and np.any(counts[1:end_low]):
                        raise ValueError(f"{name} has pass-veto mass below 12")
            for obs in OBSERVABLES:
                if name == DATA:
                    np.testing.assert_array_equal(s[sign,obs,False].values(flow=True),
                                                  s[sign,obs,True].values(flow=True))
                s[sign,obs,False] *= m["scale"]
    return samples, inventory


def write_bins(samples, outdir):
    with (outdir/"zcomp_bins.csv").open("w",newline="") as f:
        writer = csv.writer(f)
        writer.writerow(("charge","observable","category","low","high","process","yield","variance","raw"))
        for name, s in samples.items():
            for sign in CHARGES:
                for obs in OBSERVABLES:
                    for i, cat in enumerate(CATEGORIES):
                        h = s[sign,obs,False][i,:]
                        edges = h.axes[0].edges
                        if h.axes[0].traits.underflow:
                            edges = np.r_[-np.inf, edges]
                        if h.axes[0].traits.overflow:
                            edges = np.r_[edges, np.inf]
                        values, variances = h.values(flow=True), h.variances(flow=True)
                        counts = s[sign,obs,True][i,:].values(flow=True)
                        assert len(edges) == len(values) + 1 == len(variances) + 1 == len(counts) + 1
                        for lo,hi,v,v2,n in zip(edges[:-1],edges[1:],values,variances,counts):
                            writer.writerow((sign,obs,cat,lo,hi,name,v,v2,int(n)))


def efficiency(a):
    p, f = a[:,0]
    ep2, ef2 = a[:,1]
    total = f + p
    eff = f / total
    error = math.sqrt(eff**2 * ep2 + (1.-eff)**2 * ef2)/total
    return {"pass":p, "fail":f, "pass_stat":math.sqrt(ep2), "fail_stat":math.sqrt(ef2),
            "fail_fraction":eff, "fail_fraction_stat":error}


def ratios(data, mc):
    fd, fm = data["fail_fraction"], mc["fail_fraction"]
    ed, em = data["fail_fraction_stat"], mc["fail_fraction_stat"]
    def ratio(a,b):
        return {"value":a/b,"stat":math.hypot(ed/b,a*em/b**2)}
    return {"failure_ratio":ratio(fd,fm), "survival_sf":ratio(1.-fd,1.-fm),
            "failure_difference":{"value":fd-fm,"stat":math.hypot(ed,em)}}


def make_summary(samples):
    summary = {}
    for obs,low,high,label in (("zmass",60,120,"60_120"),("zmass",80,100,"80_100"),
                               ("tagpt",26,56,"tagpt_26_56")):
        window = summary[label] = {}
        for sign in CHARGES:
            yields = {}
            for name, s in samples.items():
                h = s[sign,obs,False]
                win = h[:,hist.loc(low):hist.loc(high)]
                yields[name] = np.stack([win.values().sum(axis=1), win.variances().sum(axis=1)],axis=1)
            data, zmumu = yields[DATA], yields[Z]
            bkg = sum((v for k,v in yields.items() if k not in (DATA,Z)),start=np.zeros_like(data))
            sub = data.copy()
            sub[:,0] -= bkg[:,0]
            sub[:,1] += bkg[:,1]
            row = window[sign] = {k:efficiency(v) for k,v in
                                   (("data",data),("all_mc",zmumu+bkg),("dy",zmumu),("subtracted_data",sub))}
            row["background"] = {state:{"yield":v[0],"stat":math.sqrt(v[1])}
                                 for state,v in zip(CATEGORIES,bkg)}
            row["dy_purity"] = dict(zip(CATEGORIES, zmumu[:,0]/(zmumu+bkg)[:,0]))
            row["inclusive"] = ratios(row["data"],row["all_mc"])
            row["dy_measurement"] = ratios(row["subtracted_data"],row["dy"])
    return summary


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("inputs",nargs="+",help="Completed, unscaled narf HDF5 shard outputs")
    parser.add_argument("--lumi",required=True,type=float,help="Recorded integrated luminosity in fb^-1")
    parser.add_argument("--outdir",required=True)
    parser.add_argument("--manifests",help="Directory of dataset/file manifests for the complete run")
    parser.add_argument("--stack-input", help="Reuse an already merged framework input for the mass stacks")
    parser.add_argument("--tables-only", action="store_true", help="Write numerical yield and efficiency checks only")
    parser.add_argument("--max-dz", type=float, help="Check this track-dz threshold in all input shards (cm)")
    args = parser.parse_args()
    samples,inventory = read_hists(args.inputs,args.lumi,Path(args.manifests) if args.manifests else None,
                                   max_dz=args.max_dz)
    outdir = Path(args.outdir)
    outdir.mkdir(parents=True,exist_ok=True)
    write_bins(samples,outdir)
    summary = make_summary(samples)
    with (outdir/"zcomp_summary.json").open("w") as out:
        json.dump({"lumi_fb":args.lumi,"datasets":inventory,"windows_GeV":summary},out,indent=2,allow_nan=False)
    if args.tables_only:
        return

    from merge_z_companion_stacks import merge
    from z_companion_mass_stacks import plot_stacks

    merged = Path(args.stack_input) if args.stack_input else outdir / "z_companion_stacks.hdf5"
    if not args.stack_input:
        merge([Path(f) for f in args.inputs],merged)
    plot_stacks(merged,outdir)


if __name__=="__main__":
    main()
