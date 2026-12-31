import numpy as np
d=np.load("/ceph/submit/data/user/d/david_w/WMassAnalysis/histmaker_results/261204_resolutionFolded/muon_response_table_splines.npz")
t=d["table"][0]; q=d["q_grid"]; pt=d["pt_nodes"]; eta=d["eta_edges"]
F,f,fp,g,Gv=[t[...,i] for i in range(5)]
dq=q[1]-q[0]
neg=np.where(f<0,f,0).sum(-1)*dq
print("integral of negative f: max",neg.min(),"median",np.median(neg))
for w in (0.02,0.05,0.1,0.2):
    m=np.abs(q-1)<w
    print(f"|q-1|<{w}: frac f<=0 {np.mean(f[...,m]<=0):.4f}")
print("total int g (should be ~E[q^2]~1):",np.quantile(Gv[...,-1],[0,0.01,0.5,0.99,1]))
print("F end:",np.quantile(F[...,-1],[0,0.01,0.5]), " F start:",np.quantile(F[...,0],[0.5,0.99,1]))
ie=np.argwhere(F[...,0]>0.005); print("cells with F(0.5)>0.005 (ipt,ieta,ich):",len(ie), [ (round(pt[a],1),round(eta[b],2),c) for a,b,c in ie[:10]])
# worst negative area cells
idx=np.unravel_index(np.argsort(neg.ravel())[:5],neg.shape)
for a,b,c in zip(*idx): print("neg area",neg[a,b,c],pt[a],eta[b],c)
