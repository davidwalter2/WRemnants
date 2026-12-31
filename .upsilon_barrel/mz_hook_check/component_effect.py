from pathlib import Path
import h5py
import json
import numpy as np
from wremnants.upsilon_reweighting import STATES, load_upsilon_payload
from wums import ioutils
from collections import defaultdict
_, _, src, h = load_upsilon_payload()
root=Path(".upsilon_mz_validation/runs")
windows=[(9.2,9.7),(9.85,10.15),(10.2,10.5)]
counts=defaultdict(lambda:0)
domain=defaultdict(lambda:0)
obsedges={}
for i,s in enumerate(STATES):
    data=next((root/f"{s}_0").glob('*.hdf5'))
    with h5py.File(data) as f:
        r=ioutils.pickle_load_h5py(f[s])
        w=r['dataset']['xsec']*16806.8/r['weight_sum']
        A=h[i]/h[i,...,0,None]
        print(s,'last gen bin A0/1/2 by |y|',np.round(A[-1,:,1:],3).tolist())
        for obs in ('ptll','yll','cosThetaStarll'):
            jac=r['output'][f'nominal_mllRegions_dH_{obs}'].get()
            fixed=r['output'][f'nominal_mllRegions_support_{obs}'].get().values()
            mass=jac.axes['mll'].edges
            obsedges[obs]=jac.axes[obs].edges
            for iw,ww in enumerate(windows):
                l,u=np.searchsorted(mass,ww)
                np.testing.assert_equal(mass[[l,u]],ww)
                resp=jac.values()[l:u].sum(axis=0)
                H=h[i]
                basis=resp*H[None,...,0,None]
                # per gen bin, keep its index for ratio of last-bin contribution
                iso=basis[...,0]+(2/3)*basis[...,1]
                delta=resp[...,1:] * (H[...,1:] - H[...,0,None]*np.array([2./3,0.,0.]))
                baseline=w*iso.sum(axis=(1,2))+w*fixed[l:u,:,0].sum(axis=(0,2))
                spec=w*delta.sum(axis=(1,2))
                if iw==i and obs=='ptll':
                    edges=obsedges[obs]
                    mask=(edges[:-1]>=70)&(edges[1:]<=100)
                    yfrac=w*iso[mask].sum(axis=(0,1))/baseline[mask].sum()
                    delta2=w*delta[mask,...,2].sum(axis=(0,1))/baseline[mask].sum()
                    print("HIGH OWN Y3",s,"rates-only %",np.round(100*yfrac,2).tolist(),"A2 increments pp",np.round(100*delta2,2).tolist())
                counts[obs,iw]+=np.column_stack([baseline,spec])
                domain[obs,iw]+=w*iso.sum(axis=2)
for obs in ('ptll','yll','cosThetaStarll'):
    ed=obsedges[obs]; c=(ed[1:]+ed[:-1])/2
    for iw in range(3):
        m=counts[obs,iw]; d=domain[obs,iw]
        def show(lo,hi):
            mask=(c>=lo)&(c<hi); b,a0,a1,a2=m[mask].sum(axis=0)
            if b:
                print(f'{iw+1}S {obs} {lo:g}..{hi:g}',np.round(100*np.array([a0,a1,a2,a0+a1+a2])/b,2).tolist(),'iso',round(b,1),'last bin%',round(100*d[mask,-1].sum()/b,2))
        if obs=='ptll':
            for l,u in [(20,150),(20,30),(30,40),(40,50),(50,70),(70,100),(100,150)]:
                show(l,u)
        elif obs=='cosThetaStarll':
            for l,u in [(-1,-.7),(-.3,.3),(.7,1)]: show(l,u)
        else:
            show(-2.4,-1.2); show(-.6,.6); show(1.2,2.4)
