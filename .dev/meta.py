import h5py, sys
from wums import ioutils
f=h5py.File(sys.argv[1])
m=ioutils.pickle_load_h5py(f['meta_info'])
print(list(m.keys())); print(m.get('command')); print(m.get('git_hash'), m.get('git_diff','')[:3000] if isinstance(m.get('git_diff'),str) else '')
print(list(f.keys()))
