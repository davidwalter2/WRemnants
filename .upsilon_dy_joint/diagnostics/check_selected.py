"""Quantify DY LHE mass support and optimistic rate-only sensitivity of existing fit."""
import json
from pathlib import Path

import h5py
import numpy as np
import uproot
from build_upsilon_quantiles import AngularMap

base = Path(".upsilon_barrel/prefire_lumi")
source = base.parent / "prefire_bkg"
dest = Path(__file__).parent
grid = AngularMap.load(base / "angular_map.hdf5")
kin = ["cat", "pt", "y", "mass", "costheta", "phi"]
lumi=16806.804487
with h5py.File(base/"barrel_response.hdf5") as f:
    proc=json.loads(f.attrs["processes"])
    expected=f["nominal_pb"][:]*lumi
    variances=f["sumw2_pb2"][:].sum(axis=0)*lumi**2
    pt=f["gen_pt_edges"][:]
    absy=f["gen_absy_edges"][:]
    dy=expected[[proc.index("DY2to10"),proc.index("DY10to50")]].sum(axis=0)
    sig=f["response_per_pb"][:].reshape(-1,dy.size)
    data=f["data"][:]
shape=(len(pt)-1,len(absy)-1)
nr=len(dy)
cells=np.zeros((2,*shape,nr))
side=np.zeros((2,5,nr))
masses=np.array([8.,8.8,10.8,12.])
mass_slices=np.zeros((2,len(masses)+1))
for i,sample in enumerate(["dy2to10","dy10to50"]):
    files=sorted(source.glob(f"{sample}_*.root"))
    for path in files:
        with uproot.open(path) as f:
            a=f["Events"].arrays(kin+["weight","prefireNom","massVlhe","ptVlhe","yVlhe"],library="np")
        reco,polar,azi=grid.indices(*(a[k] for k in kin))
        keep=reco>=0
        r=(reco[keep]*grid.n_costheta_bins+polar[keep])*grid.n_phi_bins+azi[keep]
        w=a["weight"][keep]*a["prefireNom"][keep]*lumi
        m=a["massVlhe"][keep]
        y=np.abs(a["yVlhe"][keep])
        g=np.searchsorted(pt,a["ptVlhe"][keep],side="right")-1
        j=np.searchsorted(absy,y,side="right")-1
        mass_slices[i]+=np.bincount(np.searchsorted(masses,m,side="right"),weights=w,minlength=5)
        ig=(m>=8)&(m<12)&(j>=0)&(j<shape[1])&(g>=0)&(g<shape[0])
        index=(g[ig]*shape[1]+j[ig])*nr+r[ig]
        cells[i]+=np.bincount(index,weights=w[ig],minlength=int(np.prod(shape))*nr).reshape(*shape,nr)
        c=np.where(m<8,0,np.where(m>=12,1,np.where(y>=2.4,2,np.where(ig,3,4))))
        side[i]+=np.bincount(c*nr+r,weights=w,minlength=5*nr).reshape(5,nr)
np.testing.assert_allclose(cells.sum(axis=(1,2)),side[:,3],atol=1e-7)
np.testing.assert_allclose(side.sum(axis=(0,1)),dy,atol=1e-7)
rates=cells.sum(axis=0).reshape(-1,nr)
model=np.maximum(expected.sum(axis=0)+variances,1e-15)
weighted=np.vstack([rates,sig])/np.sqrt(model)
scale=np.linalg.norm(weighted,axis=1)
nw=weighted/scale[:,None]
hessian=nw@nw.T
cov=np.linalg.inv(hessian)/scale[:,None]/scale[None,:]
fit_err=np.sqrt(np.diag(cov))[:len(rates)]
sigma_fixed=1/np.linalg.norm(weighted[:len(rates)],axis=1)
out=dict(lumi_pb_inv=lumi,source=str(source),observable="selected candidate yields vs LHE dimuon kinematics, full existing inclusive DY continuum",
    mass_edges=masses.tolist(),mass_yields=mass_slices.tolist(),
    region_labels=["LHE mass below 8","LHE mass at least 12","8 to 12, absolute LHE rapidity >=2.4","in nominal LHE cell","other"],
    region_yields=side.sum(axis=2).tolist(),expected_dy_events=dy.sum(),data_events=int(data.sum()),
    in_domain_by_pt_absy=rates.sum(axis=1).reshape(shape).tolist(),
    source_fraction_lowmass_by_cell=(cells[0].sum(axis=2)/cells.sum(axis=(0,3))).tolist(),
    fractional_rate_error_other_fixed=sigma_fixed.reshape(shape).tolist(),
    fractional_rate_error_resonance_helicities_free=fit_err.reshape(shape).tolist(),
    minimum_scaled_gram_eigenvalue=float(np.linalg.eigvalsh(hessian)[0]))
(dest/"selected_dy_lhe.json").write_text(json.dumps(out,indent=2)+"\n")
