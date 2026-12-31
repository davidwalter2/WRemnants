"""Compare sparse and dense efficiency weights for W and dilepton events."""

import hist
import numpy as np
import ROOT

import narf
import wremnants.production  # noqa: F401

assert ROOT.gInterpreter.Declare('#include "muon_efficiencies_smooth.hpp"')
assert ROOT.gInterpreter.Declare('#include "upsilon_iso_sf.hpp"')


def test_sparse_efficiency():
    for ut in (False, True):
        axes = [
            hist.axis.Regular(4, -2.4, 2.4),
            hist.axis.Regular(5, 25, 55),
            hist.axis.Regular(2, -2, 2, flow=False),
            hist.axis.StrCategory(
                ["trigger", "antitrigger", "iso", "antiiso", "isoantitrig"]
            ),
            hist.axis.Integer(0, 4),
        ]
        if ut:
            axes.append(hist.axis.Regular(3, -30, 30))
        h = hist.Hist(*axes, storage=hist.storage.Weight())
        rng = np.random.default_rng(72)
        h.view(flow=True).value[...] = rng.uniform(
            0.7, 1.3, size=h.view(flow=True).shape
        )
        for iso in (False, True):
            key = (
                "muon_efficiency_smooth_helper_stat"
                + ("_iso" if iso else "")
                + ("_utDep" if ut else "")
            )
            for analysis in ("Wmass", "Dilepton"):
                helpers = []
                for sparse in (False, True):
                    hh = narf.hist_to_pyroot_boost(h)
                    params = (f"wrem::AnalysisType::{analysis}", 4, 3, 2, type(hh))
                    if sparse:
                        params += (ROOT.narf.SparseTensor[6, 4, 3, 2],)
                    helpers.append(getattr(ROOT.wrem, key)[params](ROOT.std.move(hh)))

                cases = []
                first = (
                    [35.0, 0.5] + ([5.0] if ut else []) + [1] + ([True] if iso else [])
                )
                if analysis == "Wmass":
                    cases.append(first)
                else:
                    for eta, charge in [(0.5, 1), (-1.2, -1), (2.6, 1)]:
                        second = (
                            [43.0, eta]
                            + ([-4.0] if ut else [])
                            + [charge]
                            + ([False] if iso else [])
                        )
                        cases.append(first + [True] + second + [False])
                for args in cases:
                    ref = helpers[0](*args, -1.4)
                    sparse = helpers[1](*args, -1.4)
                    got = sparse.dense()
                    np.testing.assert_allclose(
                        [got.data()[i] for i in range(24)],
                        [ref.data()[i] for i in range(24)],
                        rtol=1e-14,
                    )
                    if iso and analysis == "Wmass":
                        # Upsilon uses its own isolation SF and suppresses Z variations.
                        reset = ROOT.wrem.fill_constant_weight_tensor(sparse, -1.4)
                        assert reset.count() == 0 and reset.baseline() == -1.4


if __name__ == "__main__":
    test_sparse_efficiency()
