import unittest

import numpy as np
from scipy.integrate import quad

from scripts.studies.muon_flow_w_object_cdf import PT, other_legs_below, probabilities


class ObjectCdf(unittest.TestCase):
    def test_smear_and_zero_boundaries(self):
        sigma = 0.04
        raw = np.array([38., 15., 26., 56.])
        probs, veto = probabilities(raw, np.array([sigma**2, 0., 0., -1.]))
        density = lambda z: np.exp(-0.5 * z**2) / np.sqrt(2*np.pi)
        expected = [quad(density, (raw[0]/hi-1)/sigma, (raw[0]/lo-1)/sigma)[0]
                    for lo, hi in zip(PT[:-1], PT[1:])]
        np.testing.assert_allclose(probs[0], expected, atol=2e-15)
        np.testing.assert_allclose(probs[1:].sum(axis=1), [0, 1, 0])
        self.assertEqual(probs[2, 0], 1.)
        np.testing.assert_allclose(veto[1:], [0, 1, 1])

    def test_competing_veto_legs(self):
        above = np.array([1., 0.2, 0.4, 1., 0., 1., 0.3])
        group = np.array([0, 0, 0, 1, 1, 1, 2])
        np.testing.assert_allclose(other_legs_below(above, group), [.48, 0, 0, 0, 0, 0, 1])


if __name__ == "__main__":
    unittest.main()
