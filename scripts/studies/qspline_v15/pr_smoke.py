"""Smoke test PR 797 native weights, closure constructors and recoil imports."""

import sys
from types import SimpleNamespace
import ROOT
import numpy as np
from wremnants.production import muon_calibration as m
from wremnants.utilities import common

assert "narf.tfliteutils" not in sys.modules
for pixel in [False, True]:
    h = m.make_response_weight_helper(SimpleNamespace(requirePixelHits=pixel))
    p = ROOT.VecOps.AsRVec(np.array([40.0, 28.0], "f4"))
    e = ROOT.VecOps.AsRVec(np.array([0.2, -1.7], "f4"))
    c = ROOT.VecOps.AsRVec(np.array([1, -1], "i4"))
    vals = h(p, e, c, p, e, c)
    print(pixel, [(v.first, v.second) for v in vals], flush=True)
    assert all(
        np.isfinite(v.first) and np.isfinite(v.second) and v.second != 0 for v in vals
    )
for name in ["parametrized", "binned"]:
    helper = getattr(m, "make_Z_non_closure_" + name + "_helper")(
        common.closure_filepaths[name], scale_var_method="smearingWeightsSplines"
    )
    print(type(helper), flush=True)
from wremnants.production import recoil_tools

assert "narf.tfliteutils" in sys.modules
print("OK")
