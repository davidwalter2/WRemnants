import h5py, numpy as np, sys
from wums import ioutils
f=h5py.File(sys.argv[1]); out=ioutils.pickle_load_h5py(f["Zmumu_2016PostVFP"])["output"]
get=lambda n: sum(out[f"{n}_mu{i}"].get().values() for i in range(2))
cnt=get("count"); edges=out["count_mu0"].get().axes["genPt"].edges
ms=[k[5:-4] for k in out.keys() if k.startswith("sumw_") and k.endswith("_mu0")]
for lab,sel in (("genPt<55",edges[1:]<=55),("genPt 55-80",(edges[:-1]>=55)&(edges[1:]<=80)),("genPt>80",edges[:-1]>=80)):
    n=cnt[sel].sum()
    print(lab, f"{n:.3g} muons")
    for m in ms:
        s=get(f"sumw_{m}")[sel].sum(axis=(0,1,2))/n-1
        print(f"   {m:16s} " + " ".join(f"{np.sqrt(np.mean(s[a:b]**2))*1e4:.3f}/{np.mean(s[a:b])*1e4:+.3f}" for a,b in ((0,24),(24,48),(48,72))))
