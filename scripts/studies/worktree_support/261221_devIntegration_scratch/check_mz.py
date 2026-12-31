import sys

import h5py

from wums import ioutils

with h5py.File(sys.argv[1], "r") as f:
    print("datasets:", len(f.keys()))
    for ds in ["Zmumu_2016PostVFP", "Zmumu2to10_2016PostVFP", "Zmumu10to50_2016PostVFP", "SingleMuon_2016PostVFP"]:
        if ds not in f:
            print(f"  {ds}: missing")
            continue
        out = ioutils.pickle_load_h5py(f[ds])["output"]
        for n in ["nominal", "nominal_mllWide", "nominal_mllWide_noVP", "nominal_mll"]:
            if n not in out:
                print(f"  {ds} {n}: missing")
                continue
            h = out[n].get()
            s = h.sum(flow=True)
            s = float(getattr(s, "value", s))
            extra = ""
            if n.startswith("nominal_mllWide"):
                ax = h.axes["mll"]
                v = h.values()
                inwin = v[(ax.centers >= 60) & (ax.centers < 120)].sum()
                extra = f" in[60,120)={inwin:.4g} below60={v[ax.centers < 60].sum():.4g} above120={v[ax.centers >= 120].sum():.4g}"
            print(f"  {ds} {n}: sum={s:.6g}{extra}")
