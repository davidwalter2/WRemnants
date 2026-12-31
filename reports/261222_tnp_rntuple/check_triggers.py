"""Count Upsilon final-filter objects in the diagnostic and compare legacy bits."""
import json
import sys
from pathlib import Path

import awkward as ak
import numpy as np
import uproot

base = Path(sys.argv[1]) / "MuOnia"
ids = ["run", "luminosityBlock", "event"]
bits = {f"HLT_Mu7p5_Track{x}_Upsilon": n for n,x in enumerate(("2","3p5","7"),11)}
fields = [*ids, "TrigObj_id", "TrigObj_filterBits", "TrigObj_pt", "TrigObj_eta", "TrigObj_phi",
          "HLT_IsoMu24","HLT_IsoTkMu24", *bits]
def read(name):
    with uproot.open(base/name/"probe.root", handler=uproot.source.file.MemmapSource) as f:
        t = f["Events"]
        assert t.num_entries == 1000 and t.classname == "ROOT::RNTuple"
        a = t.arrays(fields, how=dict)
    order = np.lexsort([ak.to_numpy(a[k]) for k in ids[::-1]])
    return {k:v[order] for k,v in a.items()}

def select(a, kind, bit):
    return (abs(a["TrigObj_id"])==kind) & ((a["TrigObj_filterBits"] & (1<<bit))!=0)

def counts(a, name, bit):
    mu = ak.any(select(a, 13, bit), axis=1)
    tr = ak.any(select(a, 91, bit), axis=1)
    p = a[name]
    return {"path": int(ak.sum(p)), "muon": int(ak.sum(p & mu)), "track": int(ak.sum(p & tr)),
            "both": int(ak.sum(p & mu & tr)), "any_object": int(ak.sum(p & (ak.num(a["TrigObj_id"])>0)))}

a, b = read("1"), read("trigger_test")
for k in fields:
    if k.startswith("TrigObj"):
        continue
    assert ak.all(a[k]==b[k]), k
result = {k:counts(b,k,v) for k,v in bits.items()}
for k,bit in bits.items():
    result[k]["baseline_any"] = counts(a,k,bit)["any_object"]
for k,bit in (("HLT_IsoMu24",4), ("HLT_IsoTkMu24",5)):
    ia, ib = select(a,13,bit), select(b,13,bit)
    for f in ("TrigObj_pt","TrigObj_eta","TrigObj_phi"):
        assert ak.all(a[f][ia]==b[f][ib]), f
    result[k] = {"path": int(ak.sum(a[k])), "identical_objects": int(ak.sum(ia))}
print(json.dumps(result, indent=2))
