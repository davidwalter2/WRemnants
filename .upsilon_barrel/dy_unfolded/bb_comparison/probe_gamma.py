"""Evaluate Rabbit's experimental gamma-full objective at the input card and lite fit."""
from pathlib import Path
import sys
import h5py
import numpy as np
import tensorflow as tf
from rabbit import fitter, inputdata, io_tools
from rabbit.param_models import helpers

directory = Path(__file__).resolve().parent
root = directory.parents[2]
sys.path.insert(0, str(root/"rabbit/bin"))
from rabbit_fit import make_parser
card = str(directory.parent/"upsilon_masked.hdf5")
args = make_parser().parse_args([card,"-t","0","--unblind","--binByBinStatMode","full","--binByBinStatType","gamma"])
data = inputdata.FitInputData(card,None)
model = helpers.load_models([["Mu"]],data,**vars(args))
f = fitter.make_fitter(data,model,args,do_blinding=False)
f.defaultassign()
f.set_nobs(data.data_obs)
with h5py.File(directory.parent/"fitresults_observed.hdf5") as h:
    parms = io_tools.get_fitresult(h)["parms"].get()
    order = [list(parms.axes[0]).index(name) for name in f.parms.astype(str)]
    result = parms.values()[order]
for name,theta in (("default",None),("lite best fit",result)):
    if theta is not None:
        f.x.assign(theta)
    with tf.GradientTape() as tape:
        objective = f.reduced_nll()
    gradient = tape.gradient(objective,f.x).numpy()
    print(name,"NLL",float(objective),"nonfinite gradients",int((~np.isfinite(gradient)).sum()),"/",len(gradient),flush=True)
