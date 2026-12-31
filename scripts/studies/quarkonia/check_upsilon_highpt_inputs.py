"""Validate the exclusive barrel/high-pT source inventories and their nominal yields."""

import argparse
import csv
import json
from pathlib import Path

import numpy as np
import uproot

from build_upsilon_quantiles import BR_MUMU, MC, chunks, inputs
from wremnants.upsilon_dy_samples import discover as discover_dy
from wremnants.upsilon_samples import LUMINOSITY_FB, PB_PER_GEN_WEIGHT


PT = np.array([13,20,21,22,23,24,25,26,27,28,30,32,35,38,42,48,np.inf])
REGIONS = ("barrel_inner", "barrel_outer", "highpt_below_1p25", "highpt_fiducial")
PROCESSES = ("Y1S","Y2S","Y3S","dy2to10","dy10to50")


def verify_sources(paths, sample, directory):
    origins = []
    expected_sign = 0
    dy = sample not in PB_PER_GEN_WEIGHT
    for path in paths:
        with uproot.open(path, handler=uproot.source.file.MemmapSource) as src:
            m = json.loads(str(src["metadata"]))
            if m.get("barrel_only_absy") is not None or m["rows"] != src["Events"].num_entries:
                raise ValueError(f"Partial high-pT selection or incomplete compact tree in {path}")
            if dy:
                if (m["weight_unit"],m["nominal_pdf"],m["high_pt_ratio"]) != ("pb","generator",sample=="dy10to50"):
                    raise ValueError(f"Unexpected DY weighting in {path}")
                expected_sign += m["sign_sum"]
            elif m.get("muon_collection") != "Muon_pt/eta/phi/charge":
                raise ValueError(f"Unexpected muon branches in {path}")
            origins.extend(m["files"])
    if dy:
        ref = json.loads((directory/f"{sample}_normalization.json").read_text())
        if sorted(origins) != discover_dy(sample) or expected_sign != ref["sign_sum"]:
            raise ValueError(f"Inconsistent production normalization for {sample}")
    return len(origins)


def main():
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("inputs",type=Path)
    p.add_argument("output",type=Path)
    args = p.parse_args()
    shape = (len(REGIONS),len(PT)-1,len(PROCESSES))
    total, variance = np.zeros(shape), np.zeros(shape)
    lumi = 1000*LUMINOSITY_FB
    for sample in MC:
        paths = inputs(args.inputs,sample)
        nfiles = verify_sources(paths,sample,args.inputs)
        is_signal = sample in PB_PER_GEN_WEIGHT
        columns = ["cat","pt","mass","y","weight"]
        if is_signal:
            columns += ["matched","state"]
        for a in chunks(paths,columns):
            keep = (a["cat"]==1)|(a["cat"]==2)
            if is_signal:
                keep &= a["matched"] & (a["state"]>=1) & (a["state"]<=3)
            cat, pt, y, mass, weights = (a[c][keep] for c in ("cat","pt","y","mass","weight"))
            y = np.abs(y)
            if np.any((pt<13)|(mass<=8.8)|(mass>=10.8)|(y>=2.4)|((cat==1)&(y>=1.25))):
                raise ValueError(f"Unexpected reco acceptance in {sample}")
            if is_signal:
                states = a["state"][keep]
                proc = states-1
                weights = weights*PB_PER_GEN_WEIGHT[sample]*BR_MUMU[states]
            else:
                proc = np.full(len(cat),PROCESSES.index(sample))
            region = np.where(cat==1,(y>=.55).astype(int),2+(y>=1.25).astype(int))
            ip = np.searchsorted(PT,pt,side="right")-1
            index = np.ravel_multi_index((region,ip,proc),shape)
            weight = weights*lumi
            total.flat[:] += np.bincount(index,weights=weight,minlength=total.size)
            variance.flat[:] += np.bincount(index,weights=weight**2,minlength=total.size)
        print(f"{sample}: validated {len(paths)} compact shards covering {nfiles} original files",flush=True)
    args.output.parent.mkdir(parents=True,exist_ok=True)
    with args.output.open("w",newline="") as stream:
        writer = csv.writer(stream)
        writer.writerow(["region","pt_low","pt_high","process","expected_yield","mc_variance"])
        for r,ip,j in np.ndindex(shape):
            writer.writerow([REGIONS[r],PT[ip],PT[ip+1],PROCESSES[j],total[r,ip,j],variance[r,ip,j]])
    print("Expected events per region, in process order", PROCESSES,flush=True)
    for name, rows in zip(REGIONS,total):
        print(name, rows.sum(axis=0), rows.sum(),flush=True)


if __name__ == "__main__":
    main()
