"""Load the PR evaluator under a separate namespace for comparisons."""

import inspect
import subprocess
import ROOT
from wremnants.production import muon_calibration as m


def original():
    src = subprocess.check_output(
        ["git", "show", "1d4dd41f:wremnants/production/include/muon_response_quantile_splines.hpp"],
        text=True,
    )
    src = src.replace("WREMNANTS_MUON_RESPONSE_QUANTILE_SPLINES_H", "TRIAL_SPLINE_H").replace(
        "namespace wrem", "namespace trial"
    )
    assert ROOT.gInterpreter.Declare(src)
    ns = vars(m).copy()
    for f in [m.make_quantile_spline_response, m.make_quantile_spline_response_helper]:
        exec(inspect.getsource(f).replace("ROOT.wrem.", "ROOT.trial."), ns)
    return ns["make_quantile_spline_response_helper"]()
