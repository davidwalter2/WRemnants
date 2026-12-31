import sys

import h5py

from wums import ioutils

with h5py.File(sys.argv[1], "r") as f:
    keys = [k for k in f.keys() if k != "meta_info"]
    print("datasets:", len(keys), keys[:6], "...")
    for ds in ["Zmumu_2016PostVFP", "SingleMuon_2016PostVFP", "TTSemileptonic_2016PostVFP"]:
        if ds not in f:
            print(ds, "missing")
            continue
        out = ioutils.pickle_load_h5py(f[ds])["output"]
        names = sorted(out.keys())
        print(f"== {ds}: {len(names)} hists")
        for pfx in ["nominal", "failIso", "failHLT", "failID", "ss_failIso", "ss_failHLT", "ss_failID"]:
            sel = [n for n in names if n == pfx or n.startswith(pfx + "_")]
            print(f"   {pfx}: {len(sel)} hists; psWeightUnnorm left: {[n for n in sel if 'psWeightUnnorm' in n]}; ps: {[n for n in sel if 'psWeight' in n][:3]}")
        mv = [n for n in names if "massVolume" in n]
        print("   massVolume:", mv)
        if f"nominal" in out:
            h = out["nominal"].get()
            print("   nominal axes:", [a.name for a in h.axes])
        if "ss_failIso" in out:
            h = out["ss_failIso"].get()
            print("   ss_failIso axes:", [a.name for a in h.axes], "sum", float(h.sum().value) if hasattr(h.sum(), "value") else float(h.sum()))
