from pathlib import Path
import json
from hashlib import sha256
import h5py
import numpy as np

fold = Path('.upsilon_barrel/phi_folded')
previous = Path('.upsilon_barrel/phi_shift')
with h5py.File(fold/'barrel_response.hdf5') as new, h5py.File(previous/'barrel_response.hdf5') as old:
    assert new.attrs['map_sha256'] == sha256((fold/'angular_map.hdf5').read_bytes()).hexdigest()
    assert new.attrs['phi_binning']=='fixed_abs_phi_over_pi' and new.attrs['phi_origin_rad']==0
    np.testing.assert_equal(new['abs_phi_edges_over_pi'][:], np.arange(5)/4)
    for key in ('gen_pt_edges','reference_ul_pb','detector_cells','gen_moment_estimates_pb','reference_ul_cov_pb2','reference_strip_pb','selected_strip_pb'):
        np.testing.assert_array_equal(new[key][:],old[key][:])
    for key in ('response_per_pb', 'nominal_pb', 'data', 'sumw2_pb2'):
        def sum_angles(f):
            x = f[key][:]
            return x.reshape(*x.shape[:-1],190,16).sum(axis=-1)
        a,b=sum_angles(new),sum_angles(old)
        np.testing.assert_allclose(a,b,rtol=5e-11,atol=5e-13)
        print(key, np.max(abs(a-b)))
    data=new['data'][:].reshape(190,4,4)
    assert data.sum()==2297120 and data.sum(axis=(1,2)).min()==501
    mc=new['nominal_pb'][:].sum(axis=0).reshape(190,4,4)
    hi=new['detector_cells'][:,3]>=20
    for name,x in [('MC',mc),('data',data)]:
        ntot = x[hi].sum(axis=(0,1))
        print(name, 'folded frac reco pT>=20', ntot/ntot.sum(), 'minimum angular cell',x.min())
r=json.loads((fold/'barrel_response.json').read_text())
assert r['generator_grid_trials'][0]['rank']==48
print('condition and split',r['generator_grid_trials'][0]['condition'],r['generator_grid_trials'][0]['split_fraction'])
print('RMS event/held-out med and worst',r['median_worst_event_cell_rms'],r['median_worst_holdout_cell_rms'])
