import numpy as np, ROOT, hist
from wremnants.production import muon_calibration as mc, response_table
T="/ceph/submit/data/user/d/david_w/WMassAnalysis/histmaker_results/261204_resolutionFolded/muon_response_table_splines_v2.npz"
ex=mc.make_table_resolution_helper(T, exact=True)
ch=mc.make_table_resolution_helper(T, exact=False)
tab=response_table.make_response_table_helper(T)
_, sp = mc.make_muon_smearing_helpers(scale_var_method="smearingWeightsSplines")
res,nv=mc.make_resolution_variations()
def RV(a,t): return ROOT.VecOps.RVec[t](list(a))
for genPt,genEta in ((40.,0.3),(35.,1.2),(45.,-2.0)):
    q=np.linspace(0.55,1.45,9001); dq=q[1]-q[0]
    recPt=genPt/q; eta=genEta
    W={m:[] for m in ("ex","ch","dropin")}; f=[]
    for qi,rp in zip(q,recPt):
        args=(RV([rp],"float"),RV([eta],"float"),RV([1],"int"),RV([genPt],"float"),RV([eta],"float"),RV([1],"int"))
        r=ex.__call__(*args,1.0); W["ex"].append(np.array([r[k] for k in range(72)])); r=ch.__call__(*args,1.0); W["ch"].append(np.array([r[k] for k in range(72)]))
        r=sp.__call__(RV([rp],"float"),RV([eta],"float"),tab(*args),1.0); W["dropin"].append(np.array([r[k] for k in range(72)]))
        f.append(tab.eval(0,genPt,eta,1,qi)[1])
    f=np.array(f)
    for m in W: W[m]=np.array(W[m])
    print(f"genPt {genPt} eta {eta}: max|chain-dropin| {np.abs(W['ch']-W['dropin']).max():.2e}")
    for m in ("ex","ch"):
        d=(W[m]-1)*f[:,None]
        # moments per unit of the mean D
        Dm=np.array([np.sum(f*np.array([res.D(res.ieta(eta),k,qq,genPt*np.cosh(eta),np.cosh(eta))[0] for qq in q[::50]]).mean()) for k in (0,30,60)])
        for k in (0,30,60):
            Dk=np.array([res.D(res.ieta(eta),k,qq,genPt*np.cosh(eta),np.cosh(eta))[0] for qq in q])
            ED=np.sum(f*Dk)*dq
            print(f"   {m} var {k}: int {np.sum(d[:,k])*dq/ED:+.3f}  mean(q-1) {np.sum((q-1)*d[:,k])*dq/ED:+.3f}  var {np.sum((q-1)**2*d[:,k])*dq/ED:+.3f}  (units of E[D]={ED:.2e})")
