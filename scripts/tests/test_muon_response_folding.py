"""Run with python scripts/tests/test_muon_response_folding.py after setup.sh."""

import math
import random
import unittest
from array import array

import ROOT

from wremnants.production import muon_calibration
from wremnants.utilities import common


def axes(*axes):
    kinds = ROOT.std.vector["int"]()
    edges = ROOT.std.vector["std::vector<double>"]()
    for kind, values in axes:
        kinds.push_back(kind)
        edges.push_back(ROOT.std.vector["double"](values))
    return kinds, edges


def z_leg(pt, eta, phi, charge, matched=True):
    return pt, eta, phi, charge, 0.02, matched, pt, eta, charge


class TestMuonResponseFolding(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        ROOT.gInterpreter.Declare('#include "muon_response_folding.hpp"')
        cls.response = muon_calibration.make_quantile_spline_response_helper()
        cls.nominal = ROOT.wrem.FoldedNominalHelper()

    def z_helper(self, *observables):
        bins = axes(*observables)
        return ROOT.wrem.FoldedZTrajectoryHelper(
            self.response, 26, 60, 60, 120, *bins, 1, 1, 0.15, True, 0.05
        )

    def test_mt_inverse(self):
        kin = ROOT.wrem.folding_detail
        for u_parallel in (-50.0, 0.0, 50.0):
            for u_perp in (0.0, 0.01, 25.0):
                for edge in (1.0, 20.0, 40.0, 80.0):
                    x = kin.x_of_mt_fixed_recoil(edge, u_parallel, u_perp**2)
                    met = math.hypot(x + u_parallel, u_perp)
                    mt = math.sqrt(2 * x * (met + x + u_parallel))
                    self.assertAlmostEqual(mt, edge, places=10)

    def test_w_acceptance_floor(self):
        # A selected muon can have gen pT below threshold. With equal reco
        # and gen eta, the q coordinate at a pT edge e is simply genPt/e.
        response = self.response.response_ptr()
        model = response.muon(25.5, response.eta_bin(0.05), 0)
        pwin = model(25.5 / 26).F - model(25.5 / 58).F
        self.assertTrue(0 < pwin < 0.05)
        bins = axes((0, [26.0, 27.0, 58.0]))
        for ipw, floor in ((True, 0.05), (True, 1e-6), (False, 0.0)):
            helper = ROOT.wrem.FoldedWTrajectoryHelper(
                self.response, 26, 58, *bins, 40, 0.15, ipw, floor
            )
            traj = helper(26.1, 0.05, 0, -1, True, 25.5, 0.05, -1, 35, 3.0, 0.1, 1.0)
            self.assertEqual(traj.n_contributing, 1)
            expected = pwin / max(pwin, floor) if ipw else pwin
            self.assertAlmostEqual(sum(self.nominal(traj)), expected, places=11)

    def test_single_bin_flux(self):
        # Check signs and pT-dependent terms without using the production
        # analytic derivatives. A finite window has a nonzero net flux.
        _, res = muon_calibration.make_muon_smearing_helpers(
            scale_var_method="smearingWeightsSplines"
        )
        _, _, _, scale = muon_calibration.make_jpsi_crctn_helpers(
            common.calib_filepaths,
            muon_corr_mc="none",
            muon_corr_data="massfit",
            scale_var_method="smearingWeightsSplines",
            make_uncertainty_helper=True,
        )
        folded = muon_calibration.make_folded_response_helpers(
            self.response,
            resolution_helper=res,
            scale_helpers={"muonScaleSyst_responseWeights": scale},
        )
        helper = ROOT.wrem.FoldedWTrajectoryHelper(
            self.response, 40, 41, *axes((0, [40.0, 41.0])), 40, 0.15, False, 0.0
        )
        traj = helper(40.3, 0.25, 0, -1, True, 40, 0.25, -1, 34, 3, 0.05, 1)
        response = self.response.response_ptr()
        model = response.muon(40, response.eta_bin(0.25), 0)
        qlo, qhi = 40 / 41, 1.0
        for name, _, variation, _, _ in folded.families:
            result = variation(traj)
            self.assertEqual(len(result), 1)
            n = 72 if "Resolution" in name else scale.nUnc
            k = max(range(n), key=lambda i: abs(result[0](i)))
            actual = result[0](k)
            self.assertNotEqual(actual, 0.0)
            if "Resolution" in name:

                def flux(q):
                    var = res.sigmasq_variation(40 / q, 0.25)
                    return q**2 * var[0](k) * model(q).f

                h = 1e-6
                expected = (
                    flux(qhi + h) - flux(qhi - h) - flux(qlo + h) + flux(qlo - h)
                ) / (4 * h)
            else:

                def probability(step):
                    def edge(q):
                        shifts = scale.qop_shift(40 / q, 0.25, -1)
                        return model(q - step * shifts.first(k) / traj.legs[0].qopgen).F

                    return edge(qhi) - edge(qlo)

                expected = (probability(0.01) - probability(-0.01)) / 0.02
            self.assertTrue(
                math.isclose(actual, expected, rel_tol=2e-5), (name, actual, expected)
            )

    def test_w_dphi_window(self):
        # Realised pT=42, MET=(-5,2) -> fixed recoil (-37,-2).
        response = self.response.response_ptr()
        model = response.muon(40, response.eta_bin(0.05), 0)
        bins = axes((0, [26.0, 32.0, 36.0, 38.0, 58.0]), (1, [0.0, 20.0, 40.0]))
        met = math.hypot(-5, 2), math.atan2(2, -5)
        for alpha, xmin in (
            (0.0, 26.0),
            (math.pi / 4, 35.0),
            (math.pi / 2, 37.0),
            (3 * math.pi / 4, 39.0),
        ):
            helper = ROOT.wrem.FoldedWTrajectoryHelper(
                self.response, 26, 58, *bins, 40, 0.15, True, 0.05, True, alpha
            )
            traj = helper(42, 0.05, 0, -1, True, 40, 0.05, -1, *met, 0.1, 1.0)
            self.assertEqual(traj.n_contributing, 1)
            pwin = model(40 / xmin).F - model(40 / 58).F
            self.assertAlmostEqual(traj.legs[0].scale, 1 / max(pwin, 0.05), places=11)
            self.assertAlmostEqual(traj.legs[0].x[0], xmin, places=11)
            for x in traj.obs[0]:
                self.assertGreater(math.atan2(2, 37 - x), alpha)

    def test_rapidity_double_crossing(self):
        # With nearly equal eta, the finite muon mass makes yll nonmonotone.
        for sign in (-1, 1):
            eta1 = sign * 0.49999839067459106
            eta2 = sign * 0.500004231929779
            kin = ROOT.wrem.folding_detail.DileptonLegKin(eta1, 0, 45, eta2, math.pi)
            roots = array("d", [0.0, 0.0])
            self.assertEqual(kin.x_of_yll_roots(sign * 0.5, 26, 60, roots), 2)
            self.assertTrue(26 < roots[0] < 40 < roots[1] < 60)
            partner = ROOT.Math.PtEtaPhiMVector(45, eta2, math.pi, ROOT.wrem.kMuonMass)
            for x in roots:
                leg = ROOT.Math.PtEtaPhiMVector(x, eta1, 0, ROOT.wrem.kMuonMass)
                self.assertAlmostEqual(
                    (leg + partner).Rapidity(), sign * 0.5, places=12
                )
            for kind, edge in ((2, sign * 0.5), (3, 0.5)):
                helper = self.z_helper((kind, [edge]))
                traj = helper(
                    *z_leg(40, eta1, 0, -1),
                    *z_leg(45, eta2, math.pi, 1, matched=False),
                    1.0,
                )
                self.assertEqual(len(traj.obs[0]), 3)
                self.assertEqual(
                    [abs(y) > 0.5 for y in traj.obs[0]], [False, True, False]
                )

    def test_z_selected_pairs(self):
        helper = self.z_helper(
            (0, [60.0, 80.0, 90.0, 100.0, 120.0]), (1, [0.0, 4.0, 8.0, 12.0, 20.0])
        )
        rng = random.Random(42)
        nselected = 0
        for _ in range(100):
            pt1, pt2 = rng.uniform(35, 52), rng.uniform(35, 52)
            eta1, eta2 = rng.uniform(-2.2, 2.2), rng.uniform(-2.2, 2.2)
            phi2 = math.pi + rng.uniform(-0.3, 0.3)
            p1 = ROOT.Math.PtEtaPhiMVector(pt1, eta1, 0, ROOT.wrem.kMuonMass)
            p2 = ROOT.Math.PtEtaPhiMVector(pt2, eta2, phi2, ROOT.wrem.kMuonMass)
            if not 60 < (p1 + p2).M() < 120:
                continue
            nselected += 1
            kin = ROOT.wrem.folding_detail.DileptonLegKin(eta1, 0, pt2, eta2, phi2)
            self.assertAlmostEqual(kin.x_of_mll((p1 + p2).M()), pt1, places=9)
            self.assertAlmostEqual(
                kin.x_of_yll((p1 + p2).Rapidity(), 26, 60), pt1, places=8
            )
            traj = helper(*z_leg(pt1, eta1, 0, -1), *z_leg(pt2, eta2, phi2, 1), 1.0)
            self.assertEqual(traj.n_contributing, 2)
            weights = self.nominal(traj)
            self.assertAlmostEqual(sum(weights), 2.0, places=12)
            self.assertEqual(len(traj.obs[0]), len(weights))
            self.assertEqual(len(traj.obs[1]), len(weights))
            self.assertTrue(all(60 < m < 120 for m in traj.obs[0]))
        self.assertGreater(nselected, 0)


if __name__ == "__main__":
    unittest.main()
