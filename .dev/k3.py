import h5py, sys
from wums import ioutils
f=h5py.File(sys.argv[1])
h=ioutils.pickle_load_h5py(f["Wplusmunu_2016PostVFP"])["output"]["nominal"].get()
for a in h.axes: print(a)
