"""Validate the tagged MuOnia production config on the original 1,000-event input.

Run in a Slurm job with the analysis Python, giving the release pilot directory
and the previous pilot directory, in that order. No job submission is performed.
"""
import json
import sys
from pathlib import Path
import awkward as ak
import numpy as np
import uproot
from evaluate_tnp import read, timing, ip_checks, check, IDS

new, ref = (Path(p) for p in sys.argv[1:])
pilot = new/"MuOnia"/"1"
original = ref/"MuOnia"/"trigger_test"
data, summary, schema = read(pilot/"probe.root", 1000)
previous, _, reference_schema = read(original/"probe.root", 1000)
check(schema == reference_schema, f"Unexpected schema changes: {schema ^ reference_schema}")
for name in data:
    check(ak.all(data[name] == previous[name]), "changed field " + name)
summary.update(timing(pilot/"report.xml",1000))
ip = ip_checks(data)
check(all(ip["matched_"+key]["nonzero"]==0 for key in ("dxyPV","dzPV","dxyBS","dzBS")), "IP mismatch")
check(all(item["selected"]==item["matched"] and not sum(item["mismatch"].values())
          for item in ip["standalone"].values()),"standalone mismatch")
check(not any(sum(v.values()) for k,v in summary.items() if k.endswith('_ip_invalid')), "IP sentinel encountered")
check(ip["loose_3to5"] == {"muons":523, "matched":523}, "loose track matching changed")

def unpack(p):
    with uproot.open(p/"probe.root",handler=uproot.source.file.MemmapSource) as f:
        keys = [k for k in schema if k.startswith(("TrigObj_", "HLT_Mu7p5_Track","HLT_IsoMu24","HLT_IsoTkMu24"))]
        a = f["Events"].arrays(list(IDS)+keys,how=dict)
    order=np.lexsort([ak.to_numpy(a[k]) for k in IDS[::-1]])
    return {k:v[order] for k,v in a.items()}

a, b = unpack(pilot), unpack(original)
for field in a:
    check(ak.all(a[field]==b[field]), "Trigger regression " + field)
counts={}
for bit, (cut,n) in enumerate((("2",8),("3p5",5),("7",1)),11):
    name=f"HLT_Mu7p5_Track{cut}_Upsilon"
    hlt=a[name]
    mask=(a["TrigObj_filterBits"] & (1<<bit)) != 0
    both=hlt
    for obj in (13,91):
        both=both & ak.any(mask & (abs(a["TrigObj_id"])==obj),axis=1)
    counts[name]=int(ak.sum(both))
    check(counts[name]==int(ak.sum(hlt))==n, name)
print(json.dumps(dict(events=summary["events"], fields=len(data), trigger_fields=len(a)-3,
                      triggers=counts, loose_muons=ip["loose_3to5"], matched_inner=ip["matched_dxyPV"]["n"],
                      output_bytes=summary["file_bytes"],status="PASS"),indent=2))
