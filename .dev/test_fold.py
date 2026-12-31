import numpy as np, ROOT, hist
from wremnants.production import muon_calibration as mc, response_table
T="/ceph/submit/data/user/d/david_w/WMassAnalysis/histmaker_results/261204_resolutionFolded/muon_response_table_splines_v2.npz"
ax=hist.axis.Regular(32,26,58,name="pt")
fe=mc.make_folded_resolution_helper(T, ax, ipw=False, exact=True)
fc=mc.make_folded_resolution_helper(T, ax, ipw=False, exact=False)
ex=mc.make_table_resolution_helper(T, exact=True)
tab=response_table.make_response_table_helper(T)
def RV(a,t): return ROOT.VecOps.RVec[t](list(a))
genPt,eta=40.,0.3
r=fe.__call__(eta,1,True,genPt,eta,1,1.0); E=np.array([r.data()[i] for i in range(32*72)]).reshape(72,32).T
r=fc.__call__(eta,1,True,genPt,eta,1,1.0); C=np.array([r.data()[i] for i in range(32*72)]).reshape(72,32).T
# numerical: integrate (w-1) f over reco pt in each bin, dq = pgen/(pt^2 c) dpt
c=np.cosh(eta); pgen=genPt*np.cosh(eta)
N=np.zeros((32,72))
for b in range(32):
    pts=np.linspace(26+b,27+b,201)[:-1]+0.0025
    for pt in pts:
        q=pgen/(pt*c); f=tab.eval(0,genPt,eta,1,q)[1]
        w=ex.__call__(RV([pt],"float"),RV([eta],"float"),RV([1],"int"),RV([genPt],"float"),RV([eta],"float"),RV([1],"int"),1.0)
        N[b]+=np.array([w[k]-1 for k in range(72)])*f*pgen/(pt**2*c)*0.005
for k in (0,30,60):
    print(k, "exact folded", np.round(E[10:16,k]*1e7,3), "\n   numeric   ", np.round(N[10:16,k]*1e7,3), "\n   chain fold", np.round(C[10:16,k]*1e7,3))
