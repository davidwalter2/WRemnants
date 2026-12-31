"""Check profiled postfit means and component yields using Rabbit's own model."""
import h5py
import json
import numpy as np
from pathlib import Path
import sys
from rabbit import fitter, inputdata, io_tools
from rabbit.param_models import helpers

out = Path(__file__).resolve().parent
root = out.parents[2]
sys.path.insert(0,str(root/"rabbit/bin"))
from rabbit_fit import make_parser
card = str(out.parent/"upsilon_masked.hdf5")
args = make_parser().parse_args([card,"-t","0","--unblind","--binByBinStatMode","full","--binByBinStatType","normal-multiplicative"])
data = inputdata.FitInputData(card,None)
model = helpers.load_models([["Mu"]],data,**vars(args))
fit = fitter.make_fitter(data,model,args,do_blinding=False)
fit.defaultassign()
fit.set_nobs(data.data_obs)
with h5py.File(out/"fitresults_full_normal.hdf5") as f:
    p = io_tools.get_fitresult(f)["parms"].get()
    fit.x.assign(p.values()[[list(p.axes[0]).index(k) for k in fit.parms.astype(str)]])
    total,components,beta = fit._compute_yields_with_beta(profile=True,compute_norm=True,full=False)
    total,components,beta = [x.numpy() for x in (total,components,beta)]
    nominal_fit,unprofiled = fit._compute_yields_noBBB(full=False)
    unprofiled = unprofiled.numpy()
    results = {"profiled_min_total_events":float(total.min()),"nonpositive_total_means":int((total<=0).sum()),
               "negative_profiled_betas":int((beta<0).sum()),
               "processes":{str(proc):{"negative_yields_pre_BB":int((unprofiled[:,i]<0).sum()),
                                       "negative_yields_post_BB":int((components[:,i]<0).sum()),
                                       "min_post_BB":float(components[:,i].min())}
                            for i,proc in enumerate(data.procs.astype(str))}}
    np.testing.assert_allclose(components.sum(axis=1),total)
    np.testing.assert_allclose(2*float(fit.reduced_nll()),2*io_tools.get_fitresult(f)["nllvalreduced"],rtol=1e-10)
(out/"full_normal_means.json").write_text(json.dumps(results,indent=2)+"\n")
print(results)
