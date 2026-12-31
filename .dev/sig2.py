import numpy as np, ROOT, narf
from wremnants.production import muon_calibration as mc
from wremnants.utilities import common
d=common.data_dir
edges,pdata,pvar=mc.resolution_parameter_arrays()
_,pmc,_=mc.resolution_parameter_arrays(filenamedata=f"{d}/calibration/resolutionMC_LBL_JZ_deltaphim_Apr3.root")
s2=lambda p,pt: p[...,0]+p[...,1]*pt**2+p[...,2]/(1+p[...,3]/pt**2)
for pt in (30,40,50):
    sd=s2(pdata,pt); sm=s2(pmc,pt); sig=sd-sm
    dv=np.stack([s2(pvar[...,k],pt) for k in range(72)],-1)-sd[:,None]
    print(f"pt {pt}: sigma2 data-mc per eta bin (1e-5):", np.round(sig*1e5,2))
    print("   n eta bins with sig2<=0:",(sig<=0).sum(), " n (bin,var) with sig2+10*Delta<0:",(sig[:,None]+10*dv<0).sum(), "of", dv.size)
    print("   max |10 Delta|/sig2 (median over bins):", np.median(np.abs(10*dv).max(1)/np.abs(sig)))
