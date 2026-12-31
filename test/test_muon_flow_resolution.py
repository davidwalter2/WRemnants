"""Small numerical regression tests for finite resolution transport."""

import unittest
import math

import numpy as np

from scripts.studies.muon_flow_resolution import flow_resolution_weights


def gaussian_logpdf(x, sigma):
    return -0.5 * ((x - 1.0) / sigma)**2 - np.log(np.sqrt(2 * np.pi) * sigma)


class ResolutionWeightsTest(unittest.TestCase):
    def test_raw_support_and_smeared_migrations(self):
        # A truncated raw Gaussian convolved with another Gaussian has a
        # closed form, including at observed points outside the raw interval.
        y = np.linspace(0.93, 1.07, 25)
        low, high = 0.974, 1.021
        raw_sigma = 0.025
        def density(width):
            if width == 0:
                return np.exp(gaussian_logpdf(y, raw_sigma)) * ((y >= low) & (y <= high))
            total = np.hypot(raw_sigma, width)
            mean = (width**2 + raw_sigma**2 * y) / total**2
            cond_width = raw_sigma * width / total
            cdf = np.vectorize(math.erf)
            fraction = .5 * (cdf((high - mean) / (np.sqrt(2) * cond_width))
                             - cdf((low - mean) / (np.sqrt(2) * cond_width)))
            return np.exp(gaussian_logpdf(y, total)) * fraction
        mc = np.array([[.0001, 0, 0, 1]])
        data = mc.copy()
        data[0, 1] = .02**2 / 40**2
        var = np.repeat(data[:, :, None], 3, axis=2)
        var[0, 1] = np.square([.03, .015, 0]) / 40**2
        actual = flow_resolution_weights(y, 40 + 0*y, 0*y, [-2, 2], data, mc, var,
                                         lambda x: gaussian_logpdf(x, raw_sigma), raw_bounds=(low, high))
        expected = np.column_stack([density(width) / density(.02) for width in [.03, .015, 0]])
        np.testing.assert_allclose(actual, expected, atol=2e-11, rtol=2e-9)

    def test_gaussian_smearing_and_normalization(self):
        # A c*pT² relative variance is a constant absolute curvature variance.
        # The true convolved distributions, including complete unsmearing, are Gaussian.
        y = np.linspace(0.78, 1.22, 451)
        p = np.full_like(y, 40)
        mc = np.array([[0.0001, 0, 0, 1]])
        data = mc.copy()
        data[0, 1] = 0.018**2 / 40**2
        varied = np.repeat(data[:, :, None], 4, axis=-1)
        varied[0, 1] *= [1, 1.5, 0.1, -0.5]
        raw_sigma = 0.025
        nominal = gaussian_logpdf(y, np.hypot(raw_sigma, 0.018))
        expected = np.column_stack([
            np.exp(gaussian_logpdf(y, np.sqrt(raw_sigma**2 + max(c, 0) * 40**2)) - nominal)
            for c in varied[0, 1]
        ])
        for full in (False, True):
            w = flow_resolution_weights(
                y, p, 0 * y, [-2, 2], data, mc, varied,
                lambda x: gaussian_logpdf(x, raw_sigma), full_boundaries=full,
            )
            core = abs(y - 1) < 6 * np.hypot(raw_sigma, 0.018)
            np.testing.assert_allclose(w[core], expected[core], rtol=1e-8)
            np.testing.assert_array_equal(w[:, 0], np.ones_like(y))
            integral = np.sum(np.exp(nominal)[:, None] * (w - 1), axis=0) * (y[1] - y[0])
            np.testing.assert_allclose(integral, 0, atol=1e-9)

    def test_identity_region_and_quadrature_modes(self):
        # Variance crosses zero at x=1. Tracks on that side stay unchanged
        # in the common-draw test, while positive-variance neighbours can migrate in.
        y = np.array([0.94, 0.988, 0.999, 1.001, 1.012, 1.06])
        p = np.full_like(y, 40)
        mc = np.array([[0.001, 1e-8, 0, 1]])
        data = mc.copy()
        data[0, 0] -= 0.0005
        data[0, 1] += 0.0005 / 40**2
        varied = np.repeat(data[:, :, None], 3, axis=-1)
        varied[0, 1] += np.array([0, 0.00005, -0.00005]) / 40**2
        args = (y, p, 0 * y, [-2, 2], data, mc, varied, lambda x: gaussian_logpdf(x, 0.025))
        full = flow_resolution_weights(*args, order=48, full_boundaries=True)
        fast = flow_resolution_weights(*args, order=48)
        np.testing.assert_allclose(fast, full, rtol=2e-8)
        # The identity contribution alone would incorrectly give weight 1 here.
        self.assertGreater(abs(full[3, 1] - 1.0), 0.01)
        frozen = flow_resolution_weights(y, p, 0 * y, [-2, 2], mc, mc, varied, args[-1])
        np.testing.assert_array_equal(frozen, np.ones_like(frozen))
        resmeared = flow_resolution_weights(
            y, p, 0 * y, [-2, 2], mc, mc, varied, args[-1], freeze_nominal_zero=False
        )
        self.assertGreater(abs(resmeared - 1).max(), 0.01)
