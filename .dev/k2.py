import h5py, sys
from wums import ioutils
f=h5py.File(sys.argv[1])
print(list(f.keys()))
for p in f.keys():
    if p=="meta_info": continue
    o=ioutils.pickle_load_h5py(f[p])["output"]
    ks=[k for k in o.keys() if "Resolution" in k]
    print(p, ks)
    for k in ks:
        h=o[k].get(); print("  ",k,h.axes.name,h.shape)
