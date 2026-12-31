import json, numpy as np
from pathlib import Path
from export_upsilon_reweighting import reference
from singlemu_upsilon_binning import GEN_PT_EDGES, ABS_Y_EDGES
from singlemu_upsilon_response import TURNON_EDGES
pt=np.unique(np.r_[GEN_PT_EDGES,TURNON_EDGES])
xsecs=json.loads(Path(".upsilon_mz_validation/closure.json").read_text())
for i,proc in enumerate([f"Upsilon{i}SToMuMu_2016PostVFP" for i in (1,2,3)],1):
    rate,cov,info=reference(Path(".upsilon_mz_reweight/reference"),i,pt,np.array(ABS_Y_EDGES),4,xsecs[proc]["xsec_pb"])
    denom=rate[pt[1:]<=35].sum(axis=0)
    below=lambda cut: rate[pt[1:]<=cut].sum(axis=0)/denom
    print(proc,"lowbin rates pb",denom, "fraction pT below 23",below(23),"below 25",below(25),"below 28",below(28),"below 30",below(30),
          "80+ rates pb",rate[-1],"80+ relative err",np.sqrt(cov.diagonal()[-3:])/rate[-1], flush=True)
