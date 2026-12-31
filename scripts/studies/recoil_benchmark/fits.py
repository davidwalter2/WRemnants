"""Compare the two independently optimized Z recoil fits."""
import pickle
import sys
import numpy as np
import tensorflow as tf

for component in ('perp','para'):
    for stage in ('prefit','postfit'):
        def read(directory):
            with open(f'{directory}/z_{component}_{stage}.pkl','rb') as fd:
                return pickle.load(fd)
        a,b = read('tf'),read(sys.argv[1])
        print(component,stage)
        for key in ['x','quant_cdfvals','bins_qt','bins_recoil','loss_val','hess','cov']:
            if key in a:
                x,y = map(np.asarray,(a[key],b[key]))
                print(key, x.shape,y.shape, 'max abs',np.max(abs(x-y)), 'relative norm',np.linalg.norm(x-y)/np.linalg.norm(x))
        if stage=='postfit':
            for fit in (a,b):
                print([float(fit[k]) for k in ('status','covstatus','edmval','loss_val')])
