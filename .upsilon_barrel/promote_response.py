from pathlib import Path
import shutil, json, os
import h5py
import numpy as np
from hashlib import sha256

root=Path('.upsilon_barrel')
variants=[(root/'recover',root),(root/'recover/phi_shift',root/'phi_shift')]
for stage,target in variants:
    with h5py.File(stage/'barrel_response.hdf5') as f:
        assert f.attrs['map_sha256']==sha256((stage/'angular_map.hdf5').read_bytes()).hexdigest()
        assert np.isclose(f.attrs['phi_origin_rad'],0 if target==root else np.pi/4)
        assert f['response_per_pb'].shape[0:3]==(3,4,4)
        assert len(f['data'])==3040
    summary=json.loads((stage/'barrel_response.json').read_text())
    assert summary['generator_grid_trials'][0]['rank']==48 and summary['old_barrel_data']==2296913 and summary['data']==2297120
with h5py.File(variants[0][0]/'barrel_response.hdf5') as a,h5py.File(variants[1][0]/'barrel_response.hdf5') as b:
    for key in ('reference_ul_pb','reference_ul_cov_pb2','gen_moment_estimates_pb','detector_cells','gen_pt_edges'):
        np.testing.assert_equal(a[key][:],b[key][:])
    for key in ('nominal_pb','sumw2_pb2','data'):
        x=a[key][:]
        y=b[key][:]
        np.testing.assert_allclose(x.reshape(-1,190,16).sum(axis=-1),y.reshape(-1,190,16).sum(axis=-1),rtol=1e-10,atol=1e-12)
for stage,target in variants:
    target.mkdir(exist_ok=True)
    names=['angular_map.hdf5','barrel_response.json','barrel_response.hdf5']
    if target==root:
        names[:0]=['training_dy2to10.hdf5','training_dy10to50.hdf5']
    for name in names:
        dest=target/name
        tmp=dest.with_suffix('.promote.tmp')
        # Same shared volume: preserve file bytes and metadata atomically.
        os.link(stage/name,tmp)
        tmp.replace(dest)
    print('Final validated',target,flush=True)
