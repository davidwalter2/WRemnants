import h5py, sys
from wums import ioutils
f=h5py.File(sys.argv[1])
print(list(f.keys()))
r=ioutils.pickle_load_h5py(f["Wplusmunu_2016PostVFP"])
print({k:(v if k!="output" else list(v.keys())) for k,v in r.items() if k!="dataset"})
h=r["output"]["res_folded"].get(); print(h.axes.name, h.shape)
print(r["output"]["count_recoPt"].get().values())
