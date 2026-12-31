import sys

import h5py

from wums import ioutils

for path in sys.argv[1:]:
    print("=====", path)
    with h5py.File(path, "r") as f:
        keys = list(f.keys())
        print("datasets:", len(keys))
        for ds in ["Wplusmunu_2016PostVFP", "Upsilon1SToMuMu_2016PostVFP", "Zmumu2to10_2016PostVFP", "SingleMuon_2016PostVFP"]:
            if ds not in f:
                print(f"  {ds}: missing")
                continue
            r = ioutils.pickle_load_h5py(f[ds])
            out = r["output"]
            names = sorted(out.keys())
            sel = [n for n in names if "lowMassDimuon" in n or "upsilonIso" in n or n.startswith("nominal_upsilon")]
            nom = out["nominal"].get() if "nominal" in out else None
            nsum = float(nom.sum().value) if nom is not None and hasattr(nom.sum(), "value") else (float(nom.sum()) if nom is not None else None)
            print(f"  {ds}: {len(names)} hists, weight_sum={r.get('weight_sum')}, nominal sum={nsum}")
            for n in sel[:8]:
                h = out[n].get()
                s = h.sum()
                s = getattr(s, "value", s)
                print(f"     {n}: axes={[a.name for a in h.axes]} sum={float(s) if not hasattr(s, 'shape') else s.shape}")
