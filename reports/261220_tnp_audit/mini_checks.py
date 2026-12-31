#!/usr/bin/env python3
"""Inspect representative MiniAOD trees and check 2016 MuOnia HLT path presence.

Requires uproot and access to SubMIT /ceph. The AlCaReco sample is already
preselected, so its bit counts do not estimate efficiencies or unskimmed yields.
"""
import json
from pathlib import Path

import uproot

BASE = Path("/ceph/submit/data/group/cms/store")
FILES = [
    BASE / "mc/RunIISummer20UL16MiniAODv2/DYJetsToMuMu_H2ErratumFix_TuneCP5_13TeV-powhegMiNNLO-pythia8-photos/MINIAODSIM/106X_mcRun2_asymptotic_v17-v2/2820000/0067A0A5-CF98-3247-9226-ABF3053D7052.root",
    BASE / "data/Run2016H/SingleMuon/MINIAOD/21Feb2020_UL2016_WMass_MiniAODv2-v4/2830000/124BE6A3-0D82-AB4A-B14B-AEC5EF57D283.root",
]
FIELDS = ["Muons", "packedPF", "lostTracks", "generalTracks", "standAlone", "TrackExtra"]


def check():
    records = {}
    for path in FILES:
        with uproot.open(path) as f:
            t = f["Events"]
            records[str(path)] = {
                "events": t.num_entries,
                "products_matching_fields": [
                    k for k in t.keys(recursive=False) if any(q in k for q in FIELDS)
                ],
            }
    for era in "FGH":
        folder = BASE / f"group/zmass/NanoAOD/MuOnia/NanoV15TkAlUpsilonMuMuRun2016{era}DataPostVFP_v1p2"
        path = sorted(folder.glob("*/*/*.root"))[0]
        with uproot.open(path) as f:
            t = f["Events"]
            n = min(t.num_entries, 50000)
            records[str(path)] = {
                "events": t.num_entries,
                "alcareco_tested_first_events": n,
                "trigger_true": {
                    k: int(t[k].array(entry_stop=n, library="np").sum())
                    for k in t.keys() if k.startswith("HLT_") and "Upsilon" in k
                },
            }
    return records


if __name__ == "__main__":
    print(json.dumps(check(), indent=2))
