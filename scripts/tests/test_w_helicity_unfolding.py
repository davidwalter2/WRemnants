"""Run with python scripts/tests/test_w_helicity_unfolding.py after setup.sh."""

import math
import unittest

import numpy as np
import ROOT

from wremnants.production import helicity_utils  # noqa: F401 (loads the C++ helpers)
from wremnants.utilities import binning


def components(tensor):
    return [tensor.data()[i] for i in range(binning.axis_w_helicity.size)]


class TestWHelicityUnfolding(unittest.TestCase):
    def test_moments(self):
        self.assertEqual(list(binning.axis_w_helicity), [-1, 0, 4])
        self.assertEqual(list(binning.axis_helicity_multidim), list(range(-1, 8)))
        cs = ROOT.wrem.CSVars()
        cs.cosphi, cs.sinphi = 0.6, 0.8
        for c in (-1.0, -0.4, 0.0, 0.4, 1.0):
            cs.costheta, cs.sintheta = c, math.sqrt(1 - c * c)
            np.testing.assert_allclose(
                components(ROOT.wrem.wHelicityMoments(cs)), [1, 4 - 10 * c * c, 4 * c]
            )

    def test_response(self):
        # A signed A0 term and nonzero unmeasured components distinguish the
        # residual UL template from a simple slice of the nine-component tensor.
        cs = ROOT.wrem.CSVars()
        cs.costheta, cs.sintheta = 0.8, 0.6
        cs.cosphi, cs.sinphi = 1.0, 0.0
        terms = ROOT.wrem.csAngularFactors(cs)
        total = sum(terms.data()[i] for i in range(9))
        fractions = ROOT.wrem.csAngularFactors(cs, 1 / total)
        a0, a4 = -0.46 / total, 0.8 / total
        np.testing.assert_allclose(
            components(ROOT.wrem.wHelicityWeights(fractions)), [1 - a0 - a4, a0, a4]
        )
        zero = ROOT.wrem.csAngularFactors(cs, 0.0)
        self.assertEqual(components(ROOT.wrem.wHelicityWeights(zero)), [1, 0, 0])

    def test_inclusive_axes(self):
        axes, cols, cuts = binning.get_unfolding_dilepton_axes(
            ["ptVGen", "absYVGen", "qVGen", "helicitySig"],
            {},
            "prefsr",
            add_out_of_acceptance_axis=True,
            edges_override=binning.w_helicity_edges,
        )
        self.assertEqual(cuts, [])
        self.assertEqual(
            cols, ["prefsrV_pt", "prefsrV_absY", "prefsrV_charge", "prefsr_acceptance"]
        )
        for axis, edge, index in zip(axes[:2], [44.0, 2.5], [5, 3]):
            self.assertFalse(axis.traits.overflow)
            self.assertEqual(axis.index(edge), index)
            self.assertEqual(axis.index(1000.0), index)


if __name__ == "__main__":
    unittest.main()
