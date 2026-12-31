"""Check event membership and all response integrals against the existing four-bin fit."""
import hashlib
import json
from pathlib import Path
import sys

import h5py
import numpy as np
from wremnants.upsilon_quantiles import AngularMap

n = int(sys.argv[1])
ref = Path('.upsilon_barrel/phi_folded')
out = Path(f'.upsilon_barrel/phi_folded_c{n}')
oldmap = AngularMap.load(ref/'angular_map.hdf5')
newmap = AngularMap.load(out/'angular_map.hdf5')
assert (newmap.n_costheta_bins, newmap.n_phi_bins) == (n,4)
assert (oldmap.nquantiles, oldmap.n_costheta_bins, oldmap.n_phi_bins) == (4,4,4)
np.testing.assert_array_equal(oldmap.costheta_cdf, newmap.costheta_cdf)
assert newmap.phi_origin == oldmap.phi_origin == 0.
with h5py.File(ref/'barrel_response.hdf5') as a,h5py.File(out/'barrel_response.hdf5') as b:
    for k in ('detector_cells','gen_pt_edges','reference_ul_pb','reference_ul_cov_pb2','gen_moment_estimates_pb','selected_strip_pb','reference_strip_pb','abs_phi_edges_over_pi'):
        np.testing.assert_array_equal(a[k][:], b[k][:])
    assert b.attrs['map_sha256'] == hashlib.sha256((out/'angular_map.hdf5').read_bytes()).hexdigest()
    assert b.attrs['phi_binning'] == 'fixed_abs_phi_over_pi' and b.attrs['phi_origin_rad']==0
    count = len(a['detector_cells'])
    ncommon = np.gcd(4,n)
    def blocks(x, nc):
        return x.reshape(*x.shape[:-1],count,ncommon,nc//ncommon,4).sum(axis=-2)
    for k in ('data','response_per_pb','nominal_pb','sumw2_pb2'):
        old, new = blocks(a[k][:],4), blocks(b[k][:],n)
        if k=='data':
            np.testing.assert_array_equal(old,new)
        else:
            np.testing.assert_allclose(old,new,rtol=5e-11,atol=5e-13)
        print('shared polar and fixed phi bin differences',k, np.max(np.abs(old-new)))
    data=b['data'][:]
    mu=b['nominal_pb'][:].sum(axis=0)
    variance=b['sumw2_pb2'][:].sum(axis=0)
    effective=mu**2/variance
    assert data.sum()==2297120 and data.reshape(count,-1).sum(axis=1).min()==501
    assert np.all(mu>0) and np.all(variance >0)
    print('data empty/min/fewer than 10',np.sum(data==0),data.min(),np.sum(data<10),
          'MC effective min / fewer than 10',effective.min(),np.sum(effective<10))
r=json.loads((out/'barrel_response.json').read_text())
print('map',r['n_detector_bins'],r['n_costheta_bins'],r['n_phi_bins'])
trial=r['generator_grid_trials'][0]
print('response rank / condition / split',trial['rank'],trial['condition'],trial['split_fraction'])
assert trial['rank']==48
print('held-out RMS median/worst',r['median_worst_holdout_cell_rms'])
