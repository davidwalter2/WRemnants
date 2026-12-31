#!/usr/bin/env python3
"""Inspect one file per variant. Check a small slice of stored central MC truth."""
from collections import Counter
from pathlib import Path
import json
import uproot

base = Path("/ceph/submit/data/group/cms/store")
nano = base / "group/zmass/NanoAOD"
samples = {
    "v1p2-data": nano / "Charmonium/NanoV15TkAlJpsiMuMuRun2016GDataPostVFP_v1p2",
    "v1p2-calib": nano / "Charmonium/NanoV15TkAlJpsiMuMuCalibRun2016GDataPostVFP_v1p2",
    "v1p2-mc": nano / "JPsiToMuMu_Pt8toInf-pythia8/NanoV15TkAlJpsiMuMuMCPostVFP_v1p2",
    "r3-calib": nano / "Charmonium/NanoV15JpsiAlcaReviewR3CalibDataPostVFP_v1p4",
    "r3-mc": nano / "JPsiToMuMu_Pt8_Pythia8_UL2016Review/NanoV15JpsiAlcaReviewR3MCPostVFP_v1p3",
    "v3-b": base / "mc/inclusive_btojpsix_2016postvfp_v3_NanoAOD_v2",
}


def trace_example(events):
    labels = ["GenPart_" + k for k in ("pdgId", "genPartIdxMother", "status")]
    columns = events.arrays(labels, library="np", entry_stop=2000)
    parents, daughters = Counter(), Counter()
    for ids, mother, status in zip(*(columns[label] for label in labels)):
        for idx, pdg in enumerate(ids):
            m = int(mother[idx])
            if pdg == 443:
                parents[int(ids[m]) if 0 <= m < len(ids) else None] += 1
            if abs(pdg) == 13 and 0 <= m < len(ids) and ids[m] == 443:
                daughters[int(status[idx])] += 1
    print("Stored immediate parents of J/psi", parents)
    print("Stored muon daughter status codes", daughters)


for key, sample in samples.items():
    path = (sample / "261023_111252/0000/NanoV15TkAlJpsiMuMuMCPostVFP_53.root"
            if key == "v1p2-mc" else next(sample.rglob("*.root")))
    print(key, path, flush=True)
    with uproot.open(path) as source:
        events = source["Events"]
        branches = events.keys()
        print("tables", *sorted({b.split("_")[0] for b in branches if "_" in b}))
        prefixes = ("Dimuon_", "PV_", "Muon_dxy", "Muon_dz", "Muon_soft", "Muon_loose",
                    "Muon_is", "GenPart_", "TrigObj_")
        vertex = ("lxy", "ctau", "decaylength", "vtx", "sv_", "pseudoproper")
        print("observables", *[b for b in branches if b.startswith(prefixes) or
              (not b.startswith(("HLT", "L1")) and any(t in b.lower() for t in vertex))])
        print("triggers", *[b for b in branches if b.startswith("HLT") and "Jpsi" in b])
        if key == "v1p2-mc":
            trace_example(events)

# Compare parent and downstream counts on a few files. A Nano job summary is
# not a source for the total number of parent ALCARECO events.

for index in (0, 729, 2519):
    stem = f"mc_inclusive_btojpsix_v3_merged_{index:05d}"
    parent = base / "mc/inclusive_btojpsix_2016postvfp_v3_merged" / (stem + ".root")
    child = samples["v3-b"] / ("nano_" + stem + ".root")
    summary = json.loads(child.with_suffix(".json").read_text())
    with uproot.open(parent) as p, uproot.open(child) as c:
        print("v3", index, "ALCARECO", p["Events"].num_entries,
              "Nano", c["Events"].num_entries, "job summary", summary["n_events"])
