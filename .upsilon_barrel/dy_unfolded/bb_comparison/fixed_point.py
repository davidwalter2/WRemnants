"""Inspect individual process weights and compare profiled BB penalties at the lite minimum."""
import h5py
import hdf5plugin
import json
import numpy as np
from pathlib import Path
from scipy.special import xlogy

out = Path(__file__).resolve().parent
with h5py.File(out.parent / "upsilon_masked.hdf5") as f, h5py.File(out.parent/"barrel_observed.hdf5") as g:
    n = g["observed"][:]
    def get(k):
        h = f[k]
        return h[:].reshape(h.attrs["original_shape"])[:len(n)]
    nominal = get("hsumw")
    var = get("hsumw2")
    pnom = nominal.sum(axis=1)
    ktot = pnom**2 / var.sum(axis=1)
    p = g["postfit_by_process"][:].T
    beta = (n + ktot - p.sum(axis=1)) / ktot
    byproc = p / beta[:,None]
    mu = byproc.sum(axis=1)
    extra = float(g["nuisance_constraint_deviance"][()])
    names = f["hprocs"].asstr()[:].tolist()
    vf = (var * np.divide(byproc,nominal, out=np.zeros_like(byproc), where=nominal!=0)**2).sum(axis=1)
    vl = mu**2/ktot
    def dev(v):
        t = 0.5*(mu-v+np.sqrt((mu-v)**2+4*v*n))
        return float((2*(t-n+xlogy(n, n/t)) + (t-mu)**2/v).sum()) + extra
    print("process: nominal negatives, nominal zero with variance, fitted negatives at lite minimum, nominal zero, minimum nominal and fitted yields")
    print([(name,int(sum(nominal[:,i]<0)),int(sum((nominal[:,i]==0)&(var[:,i]>0))),int(sum(byproc[:,i]<0)),int(sum(nominal[:,i]==0)),float(nominal[:,i].min()),float(byproc[:,i].min())) for i,name in enumerate(names)])
    print("nobs zero", sum(n==0))
    print("normal lite/full saturated D at gamma-lite fit",dev(vl),dev(vf))
    print("relative variance full/lite at gamma-lite fit [min,5%,50%,95%,max]",np.quantile(vf/vl,[0,.05,.5,.95,1]))
    imax = int(np.argmax(vf/vl))
    partvar = var[imax]*np.divide(byproc[imax],nominal[imax],out=np.zeros_like(byproc[imax]),where=nominal[imax]!=0)**2
    iproc = np.argmax(partvar)
    print("largest variance ratio: detector index, process, nominal/fitted yield, nominal/morphed variance, count > 10:",imax,names[iproc],nominal[imax,iproc],byproc[imax,iproc],var[imax,iproc],partvar[iproc], np.sum(vf/vl>10))
    for label,y in (("nominal",nominal),("lite optimum",byproc)):
        active=(nominal!=0)&(var>0)&(y!=0)
        k = np.divide(nominal**2,var,out=np.ones_like(var),where=var!=0)
        ratios = np.full_like(y,np.inf)
        np.add(1,np.divide(k,y,out=np.zeros_like(y),where=active),out=ratios,where=active)
        threshold = n / np.min(ratios,axis=1)
        start = threshold+1.
        den = (1.-n/start)[:,None]*y+k
        beta = np.divide(k,den,out=np.ones_like(k),where=active)
        invalid = (start<=0) | np.any((beta<=0)&active,axis=1) | ((beta*y).sum(axis=1)<=0)
        print(label,"gamma-full exact implemented inner Newton start: rows with invalid objective",int(np.sum(invalid)))
