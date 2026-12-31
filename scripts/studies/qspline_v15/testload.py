"""Check real C++ point weights against the Python model for each artifact."""

import os
import ROOT
import numpy as np

ROOT.gInterpreter.ProcessLine(".O 3")
from wremnants.production import muon_calibration as m
from fit import samples, out, lr, extended, extension

for k in (
    ["muon200"] if os.getenv("SPARSE") else samples + (extended if os.getenv("EXTENDED") else [])
):
    print("checking", k, flush=True)
    f = str((extension if k in extended or k == "muon200" else out) / (k + ".npz"))
    with np.load(f) as z:
        assert np.min(z["nopix_indep_r1_T"]) >= 1.5
    h = m.make_quantile_spline_response_helper(f)
    model = lr.ResponseModel(f)
    rng = np.random.default_rng(797)
    n = 3000
    p = rng.uniform(*model.z["pt_edges"][[0, -1]], n).astype("f4")
    e = rng.uniform(-2.39, 2.39, n).astype("f4")
    c = rng.choice([-1, 1], n).astype("i4")
    r = (p / rng.uniform(0.95, 1.05, n)).astype("f4")
    vals = [ROOT.VecOps.AsRVec(v) for v in (r, e, c, p, e, c)]
    pairs = h(*vals)
    obs = np.array([(v.first, v.second) for v in pairs])
    q = p.astype(float) / r
    _, f0, fp, fpp = model.evaluate("all", model.eta_bin(e), (c > 0).astype(int), p, q)
    gen = c / (p.astype(float) * np.cosh(e.astype(float)).astype("f4").astype(float))
    ref = np.stack(
        [-fp / f0 / gen, (1 + 2 * q * fp / f0 + 0.5 * q * q * fpp / f0) / gen**2], axis=1
    )
    diff = np.max(abs(obs - ref) / (1 + abs(ref)), axis=0)
    print(k, diff, flush=True)
    assert np.isfinite(obs).all()
    assert np.all(diff < 1e-5)
