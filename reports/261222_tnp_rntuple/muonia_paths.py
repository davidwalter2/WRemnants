#!/usr/bin/env python3
"""Count event-level trigger overlaps and rough candidate yields in early v1.6 F data."""
import argparse
import json
from pathlib import Path

import awkward as ak
import numpy as np
import uproot

TAG = "NanoV15DataLowPtTagAndProbePostVFP_RNTuple_"
L2 = "HLT_Mu7p5_L2Mu2_Upsilon"
TRK = [f"HLT_Mu7p5_Track{t}_Upsilon" for t in ("2", "3p5", "7")]
MU = ["HLT_Dimuon0_Upsilon_Muon", "HLT_Dimuon13_Upsilon", "HLT_Dimuon8_Upsilon_Barrel",
      "HLT_QuadMuon0_Dimuon0_Upsilon", "HLT_Dimuon0_Phi_Barrel", "HLT_Mu25_TkMu0_dEta18_Onia",
      "HLT_Mu16_TkMu0_dEta18_Onia", "HLT_Mu16_TkMu0_dEta18_Phi"]
ISO = ["HLT_IsoMu24", "HLT_IsoTkMu24"]
FIELDS = ["run", "event", "luminosityBlock", L2, *TRK, *MU, *ISO, "Muon_looseId", "Muon_mediumId",
          "TrigObj_id", "TrigObj_filterBits", "TrigObj_eta", "TrigObj_phi"]
for collection in ("Muon", "MergedStandAloneMuon"):
    FIELDS.extend(f"{collection}_{k}" for k in ("pt", "eta", "phi", "charge"))


def pair_flags(a):
    # A scale check only. No tag L3 or probe L2 filter matching is available for this path.
    def vectors(prefix):
        return ak.zip({k:a[prefix+"_"+k] for k in ("pt","eta","phi","charge")})
    tag, probe = vectors("Muon"), vectors("MergedStandAloneMuon")
    tag = tag[a["Muon_mediumId"] & (tag.pt > 8) & (abs(tag.eta)<2.4)]
    probe = probe[(probe.pt>3) & (abs(probe.eta)<2.4)]
    p = ak.cartesian({"t":tag, "s":probe}, axis=1)
    t, s = p.t, p.s
    dp = np.arctan2(np.sin(t.phi-s.phi),np.cos(t.phi-s.phi))
    dr2 = (t.eta-s.eta)**2 + dp**2
    m = 0.105658
    energy = lambda x: np.sqrt(m*m + (x.pt*np.cosh(x.eta))**2)
    m2 = 2*m*m+2*(energy(t)*energy(s)-t.pt*s.pt*(np.cos(dp)+np.sinh(t.eta)*np.sinh(s.eta)))
    window = (t.charge*s.charge<0) & (m2>8**2) & (m2<12**2)
    close = window & (t.pt>26) & (t.pt<56) & (dr2<1)
    return {label:int(ak.sum(ak.any(mask, axis=1))) for label,mask in (
        ("tag_sa", window), ("tag_sa_3to5",window & (s.pt<5)),
        ("w_like_kinematics",close),("w_like_kinematics_3to5",close & (s.pt<5)))}


def count(folder, ids):
    rows, sizes = [], {}
    for idx in ids:
        path = folder / f"{TAG}{idx}.root"
        with uproot.open(path,handler=uproot.source.file.MemmapSource) as f:
            t = f["Events"]
            assert t.classname == "ROOT::RNTuple" and "HLT_IsoMu25" not in t.keys()
            assert "Runs" in f and "LuminosityBlocks" in f
            rows.append(t.arrays(FIELDS))
            sizes[idx] = t.num_entries
    a = ak.concatenate(rows,axis=0)
    keys = np.rec.fromarrays([ak.to_numpy(a[k]) for k in ("run","luminosityBlock","event")],names="r,l,e")
    assert len(np.unique(keys)) == len(a) == sum(sizes.values())
    def either(names):
        return np.logical_or.reduce([ak.to_numpy(a[k]) for k in names])
    def n(mask):
        return int(ak.sum(mask))
    iso = either(ISO)
    others = either(MU)
    track = either(TRK)
    l2 = ak.to_numpy(a[L2])
    union = track | others | l2
    trigs = {k:ak.to_numpy(a[k]) for k in [*MU,L2,*TRK,*ISO]}
    trigs.update({"track_OR":track, "iso_OR":iso, "MuOnia_OR":union,
                  "L2_without_other_MuOnia":l2 & ~(track|others),
                  "track_without_other_MuOnia":track & ~(l2|others)})
    high = ak.any(a["Muon_mediumId"] & (a["Muon_pt"]>26) & (a["Muon_pt"]<56)
                  & (abs(a["Muon_eta"])<2.4), axis=1)
    result = dict(files=sizes,events=len(a),runs=np.unique(ak.to_numpy(a["run"])).tolist(),
                  paths={k:dict(events=n(v),iso_OR=n(v & iso),high_pt_medium=n(v & high))
                         for k,v in trigs.items()})
    result["tag_sa_L2"] = pair_flags(a[l2])
    result["tag_sa_track_OR"] = pair_flags(a[track])
    result["tag_sa_all"] = pair_flags(a)
    return result


if __name__ == "__main__":
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("folder",type=Path)
    ap.add_argument("--jobs",nargs="+",type=int,default=[1,3,4,6,7])
    args = ap.parse_args()
    print(json.dumps(count(args.folder, args.jobs),indent=2))
