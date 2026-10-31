#!/usr/bin/env python3
"""Small numerical and real loader/helper tests; no SCETlib build needed."""

import pickle
import tempfile
import unittest
from collections import OrderedDict

import hist
import lz4.frame
import numpy as np

from wremnants.postprocessing.scetlib_ad import helicity_corrections as hc
from wremnants.production import theory_corrections as tc


def fixture():
    ref = hist.Hist(
        hist.axis.Variable([0, 10, 50, 100], name="massVgen"),
        hist.axis.Variable([0, 1, 2], name="absYVgen"),
        hist.axis.Variable([0, 2, 3, 5], name="ptVgen"),
        hist.axis.Integer(0, 1, name="chargeVgen", underflow=False, overflow=False),
        hist.axis.Integer(-1, 8, name="helicity", underflow=False, overflow=False),
    )
    ref.values()[..., 0] = np.arange(18).reshape(3, 2, 3, 1) + 10
    ref.values()[..., 1] = ref.values()[..., 0] * 0.2
    ref.values()[..., 5] = ref.values()[..., 0] * 0.1
    labels = np.arange(18).reshape(3, 2, 3, 1)
    labels[1, 0, 1, 0] = labels[1, 0, 0, 0]
    status = np.zeros(labels.shape, dtype=int)
    status[2, 1, 1] = hc.STATUS["empty"]
    status[2, 1, 2] = hc.STATUS["outside"]
    target = np.stack([ref.values() * 2, ref.values() * 3], axis=-1)
    target[1, 0, 1, 0, :, :] *= 4
    return ref, labels, status, target


class MockBackend:
    param_names = [
        "np_eff_lambda2",
        "scale_kappa_R",
        "scale_x2",
        "alphas",
        "pdf_eig0",
        "tnp_s",
    ]
    anchor = np.array([0.0, 1.0, 0.6, 0.118, 0.0, 0.0])
    rapidity_factor = 2.0
    bins = np.array([[50, 100, 1, 2, 3, 5], [10, 50, 0, 1, 0, 2]])

    def matched(self, point):
        return np.array([3.0, 5.0]) * (1 + point[0])

    def fixed_order(self, point):
        if point[0] != 0 or point[2] != 0.6 or point[5] != 0:
            raise AssertionError("Resummation-only parameter moved FO")
        out = np.zeros((2, 9))
        out[:, 0] = [2.0, 4.0]
        out[:, 1] = out[:, 0] * (0.1 * point[1] + point[4] * 0.01 + point[3])
        return out


class HelicityTests(unittest.TestCase):
    def test_aggregation_tensor_and_identity(self):
        ref, labels, status, target = fixture()
        corr, audit = hc.grouped_tensor(ref, target, labels, status, ["central", "v1"])
        mask = labels == labels[1, 0, 0, 0]
        d, n = ref.values()[mask].sum(0), target[mask].sum(0)
        np.testing.assert_allclose(corr.values()[1, 0, 1, 0, :, 0, 1], d / d[0])
        np.testing.assert_allclose(corr.values()[1, 0, 0, 0, :, 1, :], n / d[0])
        identity = np.zeros((9, 2, 2))
        identity[0] = 1
        for index in [(0, 0, 0, 0), (2, 1, 1, 0), (2, 1, 2, 0)]:
            np.testing.assert_array_equal(corr.values()[index], identity)
        np.testing.assert_array_equal(corr.values(flow=True)[0, 1, 1, 0], identity)
        self.assertIn("below_support", audit["reason"])

    def test_axes_and_shards(self):
        ref, *_ = fixture()
        perm = [4, 2, 0, 3, 1]
        shuffled = hist.Hist(*(ref.axes[i] for i in perm))
        shuffled.values()[...] = ref.values().transpose(perm)
        np.testing.assert_array_equal(
            hc.canonical_reference(shuffled).values(), ref.values()
        )
        self.assertEqual(
            hc.grid_indices(MockBackend.bins, ref), [(2, 1, 2, 0), (1, 0, 0, 0)]
        )
        with self.assertRaisesRegex(ValueError, "Duplicate"):
            hc.grid_indices(np.repeat(MockBackend.bins[:1], 2, axis=0), ref)
        bad = MockBackend.bins.copy()
        bad[0, 1] = 99
        with self.assertRaisesRegex(ValueError, "reference"):
            hc.grid_indices(bad, ref)

    def test_variations(self):
        ref, *_ = fixture()
        points = OrderedDict(
            central={},
            np={"np_eff_lambda2": 1.0},
            transition={"scale_x2": 0.35},
            tnp={"tnp_s": 1.0},
            scale={"scale_kappa_R": 2.0},
            pdf1={"pdf_eig0": 1.0},
            alphas={"alphas": 0.120},
        )
        target, covered, mapping = hc.evaluate_variations(
            MockBackend(), ref, MockBackend.anchor, points
        )
        self.assertEqual(covered.sum(), 2)
        v = target[1, 0, 0, 0]
        np.testing.assert_allclose(v[:, 1], 2 * v[:, 0])
        np.testing.assert_allclose(v[:, 2:4], np.repeat(v[:, :1], 2, axis=1))
        self.assertNotEqual(v[1, 4], v[1, 0])
        self.assertNotEqual(v[1, 5], v[1, 0])
        self.assertNotEqual(v[1, 6], v[1, 0])
        self.assertEqual([m["label"] for m in mapping], list(points))

    def test_rejections_and_partial(self):
        ref, labels, status, target = fixture()
        bad = status.copy()
        bad[2, 0, 0] = 3
        with self.assertRaisesRegex(ValueError, "fail"):
            hc.grouped_tensor(ref, target, labels, bad, ["c", "v"])
        covered = np.ones(labels.shape, dtype=bool)
        covered[1, 0, 0] = False
        with self.assertRaisesRegex(ValueError, "Incomplete"):
            hc.grouped_tensor(
                ref,
                target,
                labels,
                status,
                ["c", "v"],
                covered=covered,
                allow_partial=True,
            )
        covered[1, 0, 1] = False
        corr, audit = hc.grouped_tensor(
            ref, target, labels, status, ["c", "v"], covered=covered, allow_partial=True
        )
        self.assertIn("missing_cache_validation_only", audit["reason"])
        bad = target.copy()
        bad[1, 0, 0, 0, 1, 0] = np.nan
        with self.assertRaises(ValueError):
            hc.grouped_tensor(ref, bad, labels, status, ["c", "v"])

    def test_loader_routing_and_metadata(self):
        ref, labels, status, target = fixture()
        corr, _ = hc.grouped_tensor(ref, target, labels, status, ["central", "v1"])
        gen = "mockHelicity_pdfvars"
        with tempfile.TemporaryDirectory() as tmp:
            for label, factor in [("Z", 1.0), ("Ztautau", 2.0)]:
                h = corr.copy()
                h.values()[..., 1, :] *= factor
                with lz4.frame.open(f"{tmp}/{gen}_Corr{label}.pkl.lz4", "wb") as stream:
                    pickle.dump(
                        {
                            label: {
                                tc.get_corr_name(gen): h,
                                "correction_metadata": hc.WEIGHT_METADATA,
                            }
                        },
                        stream,
                    )
            helpers = tc.load_corr_helpers(
                ["Zmumu_13TeVGen", "Ztautau_13TeVGen"], [gen], base_dir=tmp
            )
            mu, tau = (helpers[p][gen] for p in helpers)
            self.assertEqual(mu.correction_metadata, hc.WEIGHT_METADATA)
            np.testing.assert_allclose(
                tau.hist.values()[..., 1, :], 2 * mu.hist.values()[..., 1, :]
            )
            self.assertEqual(mu.hist.axes.name[-3:], ("helicity", "corr", "vars"))

    def test_nominal_weight_path(self):
        class Frame:
            def __init__(self):
                self.calls = []

            def Define(self, *args):
                self.calls.append(args)
                return self

            def Alias(self, *args):
                self.calls.append(args)
                return self

        gen = next(iter(tc.theory_corr_weight_map))
        frame = tc.define_theory_corr_weight_column(
            Frame(), gen, generator_nominal=True
        )
        self.assertEqual(frame.calls[-1][1], "nominal_weight_uncorr/central_pdf_weight")
        old = tc.define_theory_corr_weight_column(Frame(), gen)
        self.assertIn("LHEPdfWeight", old.calls[-1][1])

    def test_cpp_application(self):
        import ROOT

        ref, labels, status, target = fixture()
        corr, _ = hc.grouped_tensor(ref, target, labels, status, ["central", "pdf1"])
        gen = "testHelicity"
        helper = tc.makeCorrectionsTensor(
            corr, ROOT.wrem.CentralCorrByHelicityHelper, tensor_rank=3
        )
        helper.correction_metadata = hc.WEIGHT_METADATA
        helpers = {"Zmumu_13TeVGen": {gen: helper}}
        for central in (True, False):
            df = ROOT.RDataFrame(4)
            columns = {
                "weight": "4.",
                "central_pdf_weight": "2.5",
                "exp_weight": "1.5",
                "ew_theory_corr_weight": "1.",
                "massVgen": "rdfentry_ == 0 ? 5. : (rdfentry_ == 3 ? 200. : 75.)",
                "absYVgen": ".5",
                "ptVgen": "1.",
                "chargeVgen": "0",
                "csSineCosThetaPhigen": "wrem::CSVars{0., rdfentry_ == 1 ? -1. : 1., 0., 1.}",
            }
            for name, expr in columns.items():
                df = df.Define(name, expr)
            df = tc.define_theory_corr(df, "Zmumu_13TeVGen", helpers, [gen], central)
            df = tc.define_nominal_weight(df)
            for i in range(2):
                df = df.Define(f"v{i}", f"{gen}Weight_tensor({i})")
            result = df.AsNumpy(["v0", "v1", "nominal_weight"])
            np.testing.assert_allclose(result["v0"], [6, 12, 12, 6])
            np.testing.assert_allclose(result["v1"], [6, 18, 18, 6])
            np.testing.assert_allclose(
                result["nominal_weight"], result["v0"] if central else 15.0
            )

    def test_angular_closure(self):
        # Integrate the grouped reference angular model after reweighting. The
        # HDF5 moments do not contain the individual events' higher modes.
        ref, labels, status, target = fixture()
        corr, audit = hc.grouped_tensor(ref, target, labels, status, ["central", "v1"])
        c, w = np.polynomial.legendre.leggauss(16)
        p = np.arange(32) * (2 * np.pi / 32)
        c, p = np.meshgrid(c, p, indexing="ij")
        s = np.sqrt(1 - c * c)
        factors = np.stack(
            [
                1 + c * c,
                0.5 * (1 - 3 * c * c),
                2 * s * c * np.cos(p),
                0.5 * s * s * np.cos(2 * p),
                s * np.cos(p),
                c,
                s * s * np.sin(2 * p),
                2 * s * c * np.sin(p),
                s * np.sin(p),
            ],
            -1,
        )
        moments = factors * np.array([0, 20 / 3, 5, 20, 4, 4, 5, 5, 4])
        moments += np.array([1, 2 / 3, 0, 0, 0, 0, 0, 0, 0])
        weights = (
            np.broadcast_to(w[:, None], c.shape) * 2 * np.pi / 32 * 3 / (16 * np.pi)
        )
        for group, d, n, reason in zip(
            audit["group_ids"], audit["reference"], audit["target"], audit["reason"]
        ):
            if reason != "pass":
                continue
            coeff = corr.values()[tuple(np.argwhere(labels == group)[0])]
            ratio = (factors @ coeff[:, 1, :]) / (factors @ coeff[:, 0, :])
            density = factors @ d
            closed = np.einsum("ij,ijv,ijh,ij->hv", density, ratio, moments, weights)
            np.testing.assert_allclose(closed, n, atol=1e-11, rtol=1e-12)


if __name__ == "__main__":
    unittest.main()
