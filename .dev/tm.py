import sys
from rabbit import io_tools
import h5py
from wums import ioutils
f=h5py.File(sys.argv[1])
m=ioutils.pickle_load_h5py(f["meta"])
print(m["meta_info"]["command"])
