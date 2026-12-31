import h5py, sys
from wums import ioutils
f=h5py.File(sys.argv[1])
m=ioutils.pickle_load_h5py(f['meta_info'])
open(sys.argv[2],'w').write(m['git_diff'])
