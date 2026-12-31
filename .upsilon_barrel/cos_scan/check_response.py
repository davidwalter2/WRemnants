from pathlib import Path
import numpy as np
import h5py
from compare_upsilon_cos_bins import check_common_bins
from compare_upsilon_folded import expected_covariance, fit_observables, check_folded_mapping
root=Path('.upsilon_barrel')
for n in (4,6,8):
    path=root/('phi_folded' if n==4 else f'phi_folded_c{n}')
    if n!=4:
        check_common_bins(root/'phi_folded',path,4,n)
    check_folded_mapping(path)
    with h5py.File(path/'barrel_response.hdf5') as f:
        nominal=f['nominal_pb'][:].sum(axis=0)
        var=f['sumw2_pb2'][:].sum(axis=0)
        covariance=expected_covariance(f['response_per_pb'][:],nominal,var)
        ul=f['reference_ul_pb'][:]
        expected=fit_observables(ul[...,None]*np.array([1,2/3,0,0]),covariance)
        neff=nominal**2/var
        counts=f['data'][:]
        error=expected['error_pb']
        rho=expected['rho_UL_H2']
        if n==4: error_base=error; rho_base=rho
        print(n,'rho20',rho[:,1],'error ratios H1,H2',np.round((error/error_base)[:,1,2:],4),
              'delta rho range20+',(rho-rho_base)[:,1:].min(),(rho-rho_base)[:,1:].max(),
              'n_eff_min/p1',np.quantile(neff,[0,.01]).round(2),'lt50',(neff<50).sum(),
              'data min,empty,<5',counts.min(),(counts==0).sum(),(counts<5).sum())
