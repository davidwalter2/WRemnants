"""Run with python scripts/tests/test_folded_response_templates.py after setup.sh."""

import unittest
from types import SimpleNamespace

import hist
import numpy as np
import ROOT

from wremnants.production import muon_calibration as mc
from wremnants.utilities import common
from wums.ioutils import H5PickleProxy


class TestFoldedTemplates(unittest.TestCase):
    def test_probability_floor(self):
        args = SimpleNamespace(
            muonResponseFolded=True,
            muonScaleVariation="smearingWeightsSplines",
            muonResponseSplines="quantile",
            noSmearing=False,
            nToysMC=0,
        )
        for floor in (0, -1, 0.001, 0.05, 1):
            args.muonResponseFoldedPWindowFloor = floor
            mc.validate_folded_response_args(args)
        for floor in (np.nan, np.inf, -np.inf, 1.1):
            args.muonResponseFoldedPWindowFloor = floor
            with self.assertRaisesRegex(ValueError, "PWindowFloor"):
                mc.validate_folded_response_args(args)

    def test_independent_vectors(self):
        args = SimpleNamespace(
            muonResponseFolded=True,
            muonResponseFoldedPWindowFloor=common.muon_response_pwindow_floor,
            muonScaleVariation="smearingWeightsSplines",
            muonResponseSplines="quantile",
            noSmearing=False,
            nToysMC=0,
            mcStatFolds=2,
        )
        mc.validate_folded_response_args(args)
        args.nToysMC = 1
        with self.assertRaisesRegex(ValueError, "nToysMC"):
            mc.validate_folded_response_args(args)
        args.nToysMC = 0
        args.jackknifeN = 2
        with self.assertRaisesRegex(ValueError, "jackknifeN"):
            mc.validate_folded_response_args(args)
        args.muonResponseFolded = False
        mc.validate_folded_response_args(args)

    def test_fixed_met_compatibility(self):
        args = SimpleNamespace(
            muonResponseFolded=True,
            muonResponseFoldedPWindowFloor=common.muon_response_pwindow_floor,
            muonResponseFoldedFixedMET=True,
            muonResponseFoldedFixedIso=True,
            muonScaleVariation="smearingWeightsSplines",
            muonResponseSplines="quantile",
            noSmearing=False,
            nToysMC=0,
            addAxisSignUt=False,
            utAngleCosineCut=None,
        )
        mc.validate_folded_response_args(args)
        args.addAxisSignUt = True
        with self.assertRaisesRegex(ValueError, "addAxisSignUt"):
            mc.validate_folded_response_args(args)
        args.addAxisSignUt = False
        args.utAngleCosineCut = [0.0, 1.0]
        with self.assertRaisesRegex(ValueError, "utAngleCosineCut"):
            mc.validate_folded_response_args(args)
        args.muonResponseFolded = False
        with self.assertRaisesRegex(ValueError, "require --muonResponseFolded"):
            mc.validate_folded_response_args(args)

    def test_matched_legs(self):
        # The folded denominator and matched yield both count legs.
        template, nclip, nbad = mc.folded_response_template(
            [5.0, 5.0], [10.0, 0.0], np.array([[0.5], [0.5]]), [10.0, 5.0], n_legs=2
        )
        np.testing.assert_allclose(template[:, 0], [5.5, 5.0])
        self.assertEqual((nclip, nbad), (0, 1))

    def test_signed_weights(self):
        # Signed contributions can put the matched yield outside [0, n_legs*N].
        template, nclip, nbad = mc.folded_response_template(
            [1.0, 1.0, -1.0, 0.0],
            np.ones(4),
            np.array([[-0.4, 4.0], [0.4, -0.4], [0.2, -0.2], [0.0, 0.0]]),
            [3.0, -3.0, -1.0, 0.0],
            n_legs=2,
        )
        np.testing.assert_allclose(
            template, [[0.1, 10], [0.1, 2.2], [-1.2, -0.8], [0, 0]]
        )
        self.assertEqual((nclip, nbad), (3, 0))
        template, nclip, _ = mc.folded_response_template(
            [1.0],
            [1.0],
            np.array([[0.0, -2.0]]),
            [1.0],
            extra_delta=np.array([[19.0, -1.0]]),
        )
        np.testing.assert_allclose(template, [[10.0, 0.1]])
        self.assertEqual(nclip, 2)

    def test_point_fallback_with_flow_and_folds(self):
        # Exercise nominal flow and separate folds, preserving down/up order.
        axes = [
            hist.axis.Regular(1, 26, 58, name="pt"),
            hist.axis.Integer(0, 2, name="mcStatFold", underflow=False, overflow=False),
        ]
        var = hist.axis.Integer(0, 1, name="var")
        du = hist.axis.Integer(0, 2, name="downUpVar")
        point_name = "muonScaleSyst_responseWeights"
        family = "nominal_muonScaleSyst_folded"
        out = {}
        for name, tail, val in (
            ("nominal", [], 2.0),
            (mc.FOLDED_MATCHED, [], 2.0),
            (mc.FOLDED_NOMINAL, [], 2.0),
            (family + "_delta", [var], 0.1),
            (family + "_extra_delta", [var, du], 0.05),
            ("nominal_" + point_name, [var, du], 0.0),
        ):
            h = hist.Hist(*axes, *tail)
            mc._inner_var_values(h, len(axes))[...] = val
            out[name] = H5PickleProxy(h)
        out[mc.FOLDED_NOMINAL].get().values(flow=True)[0, 1] = -1.0
        point = mc._inner_var_values(out["nominal_" + point_name].get(), len(axes))
        point[0, 1, 0] = [1.7, 2.6]
        folded = SimpleNamespace(
            n_legs=1,
            families=[(point_name, "muonScaleSyst_folded", None, [var, du], True)],
        )
        mc.convert_folded_response_hists({"sample": {"output": out}}, folded)
        values = mc._inner_var_values(out[family].get(), len(axes))
        expected = np.empty_like(values)
        expected[...] = [1.95, 2.15]
        expected[0, 1, 0] = [1.7, 2.6]
        np.testing.assert_allclose(values, expected)

    def test_extra_matched_muon(self):
        # A second prompt muon just below the veto threshold changes acceptance.
        # Only the selected leg is folded, so the other leg keeps its point shift.
        response = mc.make_quantile_spline_response_helper()
        _, res = mc.make_muon_smearing_helpers(
            scale_var_method="smearingWeightsSplines"
        )
        _, _, _, scale = mc.make_jpsi_crctn_helpers(
            common.calib_filepaths,
            muon_corr_mc="none",
            muon_corr_data="massfit",
            scale_var_method="smearingWeightsSplines",
            make_uncertainty_helper=True,
        )
        folded = mc.make_folded_response_helpers(
            response,
            resolution_helper=res,
            scale_helpers={"muonScaleSyst_responseWeights": scale},
        )
        df = ROOT.RDataFrame(1)
        for col, expr in {
            "goodMuons": "ROOT::RVec<int>{0,1}",
            "matched": "ROOT::RVec<int>{1,1}",
            "goodMuons_pt0": "40.f",
            "goodMuons_eta0": "0.05f",
            "goodMuons_phi0": "0.f",
            "goodMuons_charge0": "-1",
            "goodMuons_relIso0": "0.02f",
            "MET_corr_rec_pt": "40.",
            "MET_corr_rec_phi": "3.14",
            "nominal_weight": "2.",
        }.items():
            df = df.Define(col, expr)
        kin, extra = [], []
        for name, value, selected in (
            ("recoPt", 14.8, 40.0),
            ("recoEta", 0.7, 0.05),
            ("recoCharge", 1, -1),
            ("genPt", 14.95, 40.1),
            ("genEta", 0.7, 0.05),
            ("genCharge", 1, -1),
        ):
            ctype = "int" if "Charge" in name else "float"
            kin.append(f"matched_{name}")
            df = df.Define(kin[-1], f"ROOT::RVec<{ctype}>{{{value}, {selected}}}")
            extra.append(ROOT.VecOps.RVec[ctype]([value]))
        df = df.Define("matched_response_weight", response, kin)
        axes = [hist.axis.Regular(1, 26, 58, name="pt")]
        cols = ["goodMuons_pt0"]
        results = [df.HistoBoost("nominal", axes, [*cols, "nominal_weight"])]
        mc.add_folded_response_hists(
            df, axes, cols, results, folded, "matched", pt_range=(26, 58), dphi_min=0.25
        )
        out = {r.GetValue().name: H5PickleProxy(r.GetValue()) for r in results}
        args = [*extra, response(*extra), 2.0]
        for name, helper in (("muonResolutionSyst", res), ("muonScaleSyst", scale)):
            delta = out[f"nominal_{name}_folded_extra_delta"].get().values()[0]
            ref = helper(*args)
            expected = np.array([ref(*idx) - 2.0 for idx in np.ndindex(delta.shape)])
            self.assertGreater(np.max(np.abs(expected)), 0.0)
            np.testing.assert_allclose(delta.ravel(), expected, atol=1e-12)
        mc.convert_folded_response_hists({"sample": {"output": out}}, folded)
        self.assertFalse(any(name.endswith("_delta") for name in out))
        for name in ("muonResolutionSyst", "muonScaleSyst"):
            self.assertTrue(
                np.isfinite(out[f"nominal_{name}_folded"].get().values()).all()
            )


if __name__ == "__main__":
    unittest.main()
