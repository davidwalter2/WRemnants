"""Check the physics channels and split MC templates. Copy an ordinary control card."""
import json
from pathlib import Path

import h5py
import numpy as np
from wums import ioutils

base = Path('/ceph/submit/data/user/d/david_w/WMassAnalysis/261221_rabbitVerusJax/wz8')
original = Path('/ceph/submit/data/user/d/david_w/WMassAnalysis/rabbit_results/261214_inSitu_topTheorySysts_WZ/Combination_ZMassDileptonWMass')/'Combination.hdf5'
folded = base/'cards/Combination_ZMassDileptonWMass/Combination.hdf5'
ordinary = base/'cards/ordinary.hdf5'


def tensor(f, name):
    return f[name][:].reshape(f[name].attrs['original_shape'])


def axes(f):
    channels = ioutils.pickle_load_h5py(f['meta'])['channel_info']
    return {name: [(a.name, a.size) for a in d['axes']] for name,d in channels.items()}


def check():
    with h5py.File(folded) as f, h5py.File(original) as old:
        channels = axes(f)
        assert channels == axes(old) and list(channels) == list(axes(old))
        assert np.array_equal(f['hprocs'][:], old['hprocs'][:])
        assert int(f.attrs['mcstat_fold_k']) == 2
        log_shape = tuple(f['hlogk'].attrs['original_shape'])
        assert tuple(f['hlogk_folds'].attrs['original_shape']) == (2,*log_shape)
        norm = tensor(f, 'hnorm')
        splits = tensor(f, 'hnorm_folds')
        np.testing.assert_allclose(splits.sum(axis=0),norm,rtol=1.e-8,atol=1.e-8)
        assert np.isfinite(splits).all()
        data, ref = f['hdata_obs'][:], old['hdata_obs'][:]
        assert data.size == ref.size == 97784
        stats = dict(bins=data.size, systs=len(f['hsysts']), channels={},
                     systs_added=sorted(set(f['hsysts'].asstr()[:])-set(old['hsysts'].asstr()[:])),
                     systs_removed=sorted(set(old['hsysts'].asstr()[:])-set(f['hsysts'].asstr()[:])))
        start = 0
        for name, dims in channels.items():
            size = int(np.prod([n for _,n in dims]))
            sl = slice(start,start+size)
            count = int(np.count_nonzero(np.abs(splits[0,sl]-splits[1,sl])>1.e-9))
            assert count, name
            stats['channels'][name] = dict(bins=size,different_bin_process_pairs=count,
                changed_data_bins_vs_original=int(np.count_nonzero(data[sl]!=ref[sl])))
            start += size
        assert start == data.size
        print(json.dumps(stats,indent=2))
        (base/'card_checks.json').write_text(json.dumps(stats,indent=2)+'\n')
        # Copy the original HDF5 objects verbatim except for fold-only datasets.
        # Both fitters load these arrays when present, even with debiasing off.
        excluded = {'hnorm_folds', 'hsumw2_folds', 'hlogk_folds'}
        partial = ordinary.with_suffix('.partial')
        with h5py.File(partial, 'w') as out:
            for k in f.attrs:
                if k != 'mcstat_fold_k':
                    out.attrs[k] = f.attrs[k]
            for k in f:
                if k not in excluded:
                    f.copy(k, out)
        with h5py.File(partial) as control:
            assert axes(control) == channels
            assert set(control.keys()) == set(f.keys()) - excluded
            assert np.array_equal(tensor(control, 'hnorm'),norm)
            np.testing.assert_array_equal(control['hdata_obs'][:],data)
            assert control['hlogk'].shape == f['hlogk'].shape
        partial.replace(ordinary)


if __name__ == '__main__':
    check()
