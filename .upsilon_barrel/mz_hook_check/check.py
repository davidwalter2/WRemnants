import json
import sys
from pathlib import Path
import numpy as np
import h5py
from wums import boostHistHelpers as hh, ioutils
from wremnants.upsilon_reweighting import load_upsilon_payload, STATES
base = Path('.upsilon_barrel/mz_hook_check')
_, _, _, target = load_upsilon_payload(sys.argv[1])
with h5py.File(sys.argv[2], 'r') as f:
    print('datasets', list(f.keys()))
    for proc in f:
        if proc == 'meta_info': continue
        record = ioutils.pickle_load_h5py(f[proc])
        get = lambda key: record['output'][key].get()
        full = get('nominal_mllRegions')
        orig = get('nominal_mllRegions_original')
        print(proc, 'events', record['event_count'], 'sum sign genweight', record['weight_sum'], 'before', orig.sum(flow=True).value, 'after', full.sum(flow=True).value)
        if proc not in STATES: continue
        for obs in ('ptll', 'yll', 'cosThetaStarll'):
            nominal = hh.projectNoFlow(full, ['mll',obs], ['ptll']).values(flow=True)
            d = get(f'nominal_mllRegions_dH_{obs}')
            support = get(f'nominal_mllRegions_support_{obs}').values(flow=True)
            deriv = np.einsum('...pyh,pyh->...',d.values(flow=True),target[STATES.index(proc)]) + support[...,0,:].sum(axis=-1)
            maxerr = np.max(np.abs(deriv - nominal))
            print(obs, 'shape', deriv.shape, 'max derivative closure', maxerr, 'support categories', support.sum(axis=(0,1,3)).tolist())
            np.testing.assert_allclose(deriv, nominal, atol=1e-9,rtol=2e-8)
            np.testing.assert_allclose(support.sum(axis=(-1,-2)),nominal,atol=1e-9)
