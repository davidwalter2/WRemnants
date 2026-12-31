"""Independently reproduce the W/Z two-fold masks from the HDF5 arrays on a CPU."""
import hashlib
import json
from pathlib import Path

import h5py
import hdf5plugin  # register the filters used by the writer
import numpy as np

base = Path('/ceph/submit/data/user/d/david_w/WMassAnalysis/261221_rabbitVerusJax/wz8')
card = base/'cards/Combination_ZMassDileptonWMass/Combination.hdf5'


def tensor(f, key):
    return f[key][:].reshape(f[key].attrs['original_shape'])


def masks(f):
    norm = tensor(f, 'hnorm')
    folds = tensor(f, 'hnorm_folds')
    sumw = tensor(f, 'hsumw')
    sumw2 = tensor(f, 'hsumw2')
    sw2f = tensor(f, 'hsumw2_folds')
    nbin, nproc, nsyst = tuple(f['hlogk'].attrs['original_shape'])
    assert tuple(f['hlogk_folds'].attrs['original_shape']) == (2,nbin,nproc,nsyst)
    kstat = np.divide(sumw**2, sumw2, out=np.full_like(sumw,np.inf), where=sumw2>0)
    low = (kstat<30) & (sw2f>0).any(axis=0)
    dev = np.zeros_like(norm)
    stride = int(nproc*nsyst)
    for b in range(0,nbin,512):
        end = min(b+512,nbin)
        nominal = f['hlogk'][b*stride:end*stride]
        for i in (0,1):
            offset = int(i*nbin)
            delta = f['hlogk_folds'][(offset+b)*stride:(offset+end)*stride]
            delta -= nominal
            delta = delta.reshape(-1,nsyst)
            length = np.sqrt(np.einsum('ij,ij->i',delta,delta)).reshape(-1,nproc)
            length[folds[i,b:end]==0] = 0
            dev[b:end] = np.maximum(dev[b:end],length)
    assert np.isfinite(dev).all()
    dev[low] = 0
    noisy = dev>0.1
    info = dict(max_deviation=float(dev.max()))
    for tag,mask in [('low_kstat',low),('share_logk',noisy)]:
        info[tag] = dict(count=int(mask.sum()),fraction=float(norm[mask].sum()/norm.sum()),
                         by_process=dict(zip(f['hprocs'].asstr()[:],mask.sum(axis=0).tolist())),
                         sha256=hashlib.sha256(mask.tobytes()).hexdigest())
    return info


if __name__ == '__main__':
    with h5py.File(card) as f:
        result = json.dumps(masks(f),indent=2)
    print(result)
    (base/'masks.json').write_text(result+'\n')
