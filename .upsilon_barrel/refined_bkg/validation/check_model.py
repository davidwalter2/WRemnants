import hashlib
import json
from pathlib import Path
import h5py
import numpy as np
import uproot
from upsilon_refined_templates import (background_samples, combine_backgrounds, fill_background,
                                      DY_PROCESSES, PREFIRE_NAMES, SCALE_NAMES, PDF_NAMES, ALPHAS_NAMES)
from wremnants.upsilon_systematics import PREFIRE_NAMES as prefire_names
out = Path('.upsilon_barrel/refined_bkg/validation')
nreco = 64
cells = np.array([[1,0.,1.25,13.,np.inf,0], [2,1.25,2.4,13.,np.inf,0]])
amap = out / 'angular_map.hdf5'
with h5py.File(amap,'w') as f:
    f.attrs.update(absolute_rapidity=True, n_costheta_bins=8, n_phi_bins=4, phi_origin_rad=0.,
                   phi_binning='fixed_abs_phi_over_pi')
    f['abs_phi_edges_over_pi'] = np.linspace(0,1,5)
    f['cells'] = cells
    f['costheta_cdf'] = np.broadcast_to(np.linspace(0,1,9), (2,4,9))
    f['mass_edges'] = [8.8,10.8]
for key,proc in background_samples().items():
    is_dy=key in DY_PROCESSES
    names=prefire_names + (PDF_NAMES + ALPHAS_NAMES + SCALE_NAMES if is_dy else [])
    cols=dict(cat=np.array([1,1,2,1,1]),pt=np.full(5,22.),y=np.array([.5,.5,2.,.5,1.9]),
              mass=np.full(5,9.8),costheta=np.array([-.2,-.2,0.,.5,.5]),phi=np.array([.4,.4,1.,2.,3.]),
              event=np.arange(5,dtype='uint64'),weight=np.array([2.,-1.,.25,.2,100.])*.001,
              prefireNom=np.full(5,.8))
    varied=np.full((5,len(names)),.8,dtype='float32')
    for j,name in enumerate(names):
        varied[:,j] += .1 if name.endswith('Up') else -.05
        if name in SCALE_NAMES:
            signed = (SCALE_NAMES.index(name) - 2.5)*.05
            varied[:,j] += signed if key=='dy2to10' else -signed
    with uproot.recreate(out/f'{key}_000of001.root') as f:
        types={k:v.dtype for k,v in cols.items()}
        f.mktree('Events',{**types,'systWeights':np.dtype((np.float32,(len(names),)))})
        f['Events'].extend({**cols,'systWeights':varied})
        f['metadata']=json.dumps(dict(sample=key,weight_unit='pb',syst_weight_names=names))
    fill_background(out,out,key)
    with h5py.File(out/f"fill_{key}.hdf5") as f:
        np.testing.assert_allclose(f['nominal_pb'][:].sum(),(.001+.00025+.0002)*.8)
        np.testing.assert_allclose(f['sumw2_pb2'][:].sum(), (4+1+.25**2+.2**2)*1e-6*.8**2)
orig=out/'baseline.hdf5'
rng=np.random.default_rng(42)
ul=np.full((3,1),.2)
response=rng.uniform(-.02,.02,(3,1,4,nreco))
response[:,:,0,:]+= .12
signal=(response[:,:,0]+2/3*response[:,:,1])*ul[...,None]
with h5py.File(orig,'w') as f:
    f.attrs.update(phi_origin_rad=0.,nquantiles=4,n_costheta_bins=8,n_phi_bins=4,
                   processes=json.dumps(['Y1S','Y2S','Y3S','DY2to10','DY10to50','UpsilonFeedIn']),
                   helicity_order=json.dumps(['UL','A0','A1','A2']),map_sha256=hashlib.sha256(amap.read_bytes()).hexdigest())
    f['detector_cells']=cells
    f['gen_pt_edges']=[0.,np.inf]
    f['reference_ul_pb']=ul
    f['response_per_pb']=response
    f['nominal_pb']=np.vstack([signal[:,0,:], np.zeros((3,nreco))])
    f['sumw2_pb2']=np.full((6,nreco),1e-9)
    f['data']=rng.poisson(signal.sum(axis=(0,1))*16806.8)
combine_backgrounds(out,orig)
with h5py.File(out/'barrel_response.hdf5') as f:
    for g in DY_PROCESSES.values():
        # Six anticorrelated shape directions cancel between slices: the aggregate
        # upper envelope should sit at nominal, even though either slice changes.
        assert all(k in f['detector_systematics_pb'][g] for k in ('DYscaleDown','DYscaleUp'))
    summed=sum(f['detector_systematics_pb'][g]['DYscaleUp'][:] for g in DY_PROCESSES.values())
    np.testing.assert_allclose(summed,0.,atol=1e-9)
print('Passed signed nominal, sumw2, background composition and joint envelope checks')
