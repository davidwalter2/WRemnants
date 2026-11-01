#!/usr/bin/env python3
"""Small numerical and real loader/helper tests; no SCETlib build needed."""

import configparser
import json
import pathlib
import pickle
import tempfile
import unittest
from collections import OrderedDict
from types import SimpleNamespace
from unittest.mock import patch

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
    def test_lp_shard_native_columns(self):
        from wremnants.postprocessing.scetlib_ad.helicity_backend import _LPShard

        values = np.arange(18, dtype=float).reshape(2, 9)
        native = SimpleNamespace(
            names=["alphas"],
            anchor=np.array([0.118]),
            bins=np.ones((2, 6)),
            evaluate=lambda point, folded: dict(
                value=values,
                labels=["sigma_UL_matched", *[f"sigma_{i}" for i in range(8)]],
            ),
        )
        shard = _LPShard(native, 2.0)
        np.testing.assert_array_equal(shard.helicities(native.anchor), values)
        native.evaluate = lambda point, folded: dict(value=values, labels=["bad"])
        with self.assertRaisesRegex(ValueError, "column order"):
            shard.helicities(native.anchor)

    def test_lp_v2_own_endpoint_and_matched_sigma4(self):
        ref = hist.Hist(
            hist.axis.Variable([91, 92], name="massVgen"),
            hist.axis.Variable([0, 0.2], name="absYVgen"),
            hist.axis.Variable([0, 0.5, 1], name="ptVgen"),
            hist.axis.Integer(0, 1, name="chargeVgen", underflow=False, overflow=False),
            hist.axis.Integer(-1, 8, name="helicity", underflow=False, overflow=False),
        )

        class LP:
            lp_matched = True
            param_names = ["np_eff_lambda2", "alphas", "pdf_eig0", "scale_kappa_R"]
            anchor = np.array([0.0, 0.118, 0.0, 1.0])
            rapidity_factor = 2.0
            bins = np.array([[91, 92, 0, 0.2, 0, 0.5]])

            def helicities(self, p):
                v = np.zeros((1, 9))
                v[0, 0] = 3 + p[0]
                v[0, 1] = 0.2 * p[3] + p[2] + p[1]
                v[0, 5] = 0.01 + p[0] * 0.1
                return v

        backend = LP()
        points = OrderedDict(
            central={},
            np={"np_eff_lambda2": 1.0},
            pdf={"pdf_eig0": 1.0},
            alphas={"alphas": 0.120},
            scale={"scale_kappa_R": 2.0},
        )
        target, covered, mapping = hc.evaluate_variations(
            backend, ref, backend.anchor, points
        )
        for k, changes in enumerate(points.values()):
            p = backend.anchor.copy()
            for n, v in changes.items():
                p[backend.param_names.index(n)] = v
            np.testing.assert_array_equal(
                target[0, 0, 0, 0, :, k], 2 * backend.helicities(p)[0]
            )
        self.assertEqual(covered.sum(), 1)  # No neighbor is needed.
        self.assertEqual(target[0, 0, 0, 0, 1, 0], target[0, 0, 0, 0, 1, 1])
        self.assertNotEqual(target[0, 0, 0, 0, 5, 0], target[0, 0, 0, 0, 5, 1])

    def test_matched_endpoint_schema_adapter(self):
        from wremnants.postprocessing.scetlib_ad.helicity_backend import HelicityBackend

        ref = hist.Hist(
            hist.axis.Variable([50, 100], name="massVgen"),
            hist.axis.Variable([0, 1], name="absYVgen"),
            hist.axis.Variable([0, 0.5, 1], name="ptVgen"),
            hist.axis.Integer(0, 1, name="chargeVgen", underflow=False, overflow=False),
            hist.axis.Integer(-1, 8, name="helicity", underflow=False, overflow=False),
        )
        with tempfile.TemporaryDirectory() as tmp:
            root = pathlib.Path(tmp)
            conf = root / "matched.conf"
            conf.write_text("[QCD]\nalphas_mu0=.118\n")
            defaults = root / "prod/scetlib_run/defaults.conf"
            defaults.parent.mkdir(parents=True)
            defaults.write_text(conf.read_text())
            paths = [root / "endpoint", root / "donor"]
            for endpoint, path in zip((True, False), paths):
                path.mkdir()
                (path / "READY").touch()
                (path / "fo.conf").write_text(conf.read_text())
                manifest = dict(
                    format=(
                        "scetlib-helicity-matched-only-v1"
                        if endpoint
                        else "scetlib-helicity-bundle-v1"
                    ),
                    names=["alphas"],
                    anchor=[0.118],
                    components=[] if endpoint else [-2, *range(8)],
                    n_eig=0,
                    has_as=True,
                    member_plan={},
                    bins=[
                        [50, 100, 0, 1, 0, 0.5] if endpoint else [50, 100, 0, 1, 0.5, 1]
                    ],
                    folded_factor=2.0,
                    raw_units="pb integrated over positive Y bin",
                    angular_convention="positive-rapidity Collins-Soper; fold with beam-axis reversal",
                    files_sha256={
                        "matched.conf": hc.sha256(conf),
                        "fo.conf": hc.sha256(conf),
                    },
                )
                (path / "manifest.json").write_text(json.dumps(manifest))

            class Native:
                def __init__(self, path, threads):
                    m = json.loads((path / "manifest.json").read_text())
                    self.bins = np.asarray(m["bins"])
                    self.names = m["names"]
                    self.anchor = np.array(m["anchor"])
                    self.endpoint = m["components"] == []
                    self.setup = SimpleNamespace(
                        sing=SimpleNamespace(gradient_central=lambda: self.anchor)
                    )

                def evaluate(self, point, folded=False):
                    factor = 2 if folded else 1
                    if self.endpoint:
                        return dict(value=np.array([3.0 * point[0]]) * factor)
                    values = np.zeros((1, 10))
                    values[0, :3] = [100.0, 2.0, point[0]]
                    return dict(
                        value=values * factor,
                        labels=[
                            "sigma_UL_matched",
                            "sigma_UL_FO",
                            *[f"sigma_{i}" for i in range(8)],
                        ],
                    )

            module = SimpleNamespace(
                HelicityCache=Native,
                MatchedEndpointCache=Native,
                scetlib_setup=SimpleNamespace(repo_root=lambda: root),
            )
            with patch.dict("sys.modules", {"helicity_cache": module}):
                backend = HelicityBackend(conf, paths, threads=1)
                points = OrderedDict(central={}, alphas={"alphas": 0.120})
                target, covered, mapping = hc.evaluate_variations(
                    backend, ref, backend.anchor, points
                )
                np.testing.assert_allclose(
                    target[0, 0, 0, 0, 0], [6 * 0.118, 6 * 0.120]
                )
                np.testing.assert_allclose(
                    target[0, 0, 0, 0, 1] / target[0, 0, 0, 0, 0],
                    [0.118 / 2, 0.120 / 2],
                )
                from scripts.tests.validate_cache_helicity import check_native_numerator

                result = check_native_numerator(
                    dict(
                        fine_target_cross_sections=target,
                        target_evaluated=covered,
                        grouped_cross_sections=dict(covered=covered),
                        variation_points=mapping,
                    ),
                    ref,
                    paths,
                    1,
                )
                self.assertLess(result["max_error_over_target_UL"], 1e-14)

    def test_first_bin_donor_all_variations_across_shards(self):
        ref = hist.Hist(
            hist.axis.Variable([50, 100], name="massVgen"),
            hist.axis.Variable([0, 1], name="absYVgen"),
            hist.axis.Variable([0, 0.5, 1], name="ptVgen"),
            hist.axis.Integer(0, 1, name="chargeVgen", underflow=False, overflow=False),
            hist.axis.Integer(-1, 8, name="helicity", underflow=False, overflow=False),
        )
        base = np.array([1.0, 0.118, 0.0, 0.0])
        names = ["scale_kappa_R", "alphas", "pdf_eig0", "np_eff_lambda2"]
        points = OrderedDict(
            central={},
            scale={"scale_kappa_R": 2.0},
            pdf={"pdf_eig0": 1.0},
            alphas={"alphas": 0.120},
            np={"np_eff_lambda2": 1.0},
        )

        def donor_fo(p):
            a = p[0] + 100 * p[1] + p[2]
            return np.array([[2.0, a, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0]])

        endpoint = SimpleNamespace(
            bins=np.array([[50, 100, 0, 1, 0, 0.5]]),
            param_names=names,
            anchor=base,
            rapidity_factor=2.0,
            matched=lambda p: np.array([3.0 * (1 + p[3])]),
            fixed_order=lambda p: np.full((1, 9), np.nan),
        )
        donor = SimpleNamespace(
            bins=np.array([[50, 100, 0, 1, 0.5, 1]]),
            param_names=names,
            anchor=base,
            rapidity_factor=2.0,
            matched=lambda p: np.array([100.0]),
            fixed_order=donor_fo,
        )
        for shards in ([endpoint, donor], [donor, endpoint]):
            backend = SimpleNamespace(iter_shards=lambda: iter(shards))
            target, covered, _ = hc.evaluate_variations(backend, ref, base, points)
            expected = np.array([12.8, 13.8, 13.8, 13.0, 12.8]) / 2
            np.testing.assert_allclose(
                target[0, 0, 0, 0, 1] / target[0, 0, 0, 0, 0], expected
            )
            np.testing.assert_array_equal(target[0, 0, 0, 0, 0], [6, 6, 6, 6, 12])
            meta = hc.first_bin_proxy_metadata(ref, covered, np.ones_like(covered))
            self.assertEqual(
                meta["cells"], [dict(target=[0, 0, 0, 0], donor=[0, 0, 1, 0])]
            )
        with self.assertRaisesRegex(ValueError, "requires covered donor"):
            hc.evaluate_variations(endpoint, ref, base, points)
        donor.fixed_order = lambda p: np.zeros((1, 9))
        with self.assertRaisesRegex(ValueError, "Zero FO"):
            hc.evaluate_variations(
                SimpleNamespace(iter_shards=lambda: iter([endpoint, donor])),
                ref,
                base,
                points,
            )

    def test_kinematic_mask_before_grouping(self):
        ref = hist.Hist(
            hist.axis.Variable([90, 100], name="massVgen"),
            hist.axis.Variable([4, 5], name="absYVgen"),
            hist.axis.Variable([0, 300, 13000], name="ptVgen"),
            hist.axis.Integer(0, 1, name="chargeVgen", underflow=False, overflow=False),
            hist.axis.Integer(-1, 8, name="helicity", underflow=False, overflow=False),
        )
        ref.values()[..., 0] = 10
        labels = np.zeros((1, 1, 2, 1), dtype=int)
        target = ref.values()[..., None] * 2
        # Huge dummy in the empty cell must not enter the shared group sum.
        target[0, 0, 1, 0, 0, 0] = 1e9
        covered = np.array([[[[True], [False]]]])
        result, audit = hc.grouped_tensor(
            ref, target, labels, np.zeros_like(labels), ["central"], covered=covered
        )
        self.assertEqual(int(audit["kinematically_empty"].sum()), 1)
        self.assertEqual(result.values()[0, 0, 0, 0, 0, 1, 0], 2)
        self.assertEqual(result.values()[0, 0, 1, 0, 0, 1, 0], 1)
        self.assertEqual(audit["reference"][0, 0], 10)
        self.assertEqual(audit["target"][0, 0, 0], 20)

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

    def test_signed_reference_group(self):
        ref, labels, status, target = fixture()
        ref.values()[1, 0, 0, 0] *= -0.5
        corr, audit = hc.grouped_tensor(ref, target, labels, status, ["central", "v1"])
        group = labels[1, 0, 0, 0]
        row = list(audit["group_ids"]).index(group)
        self.assertGreater(audit["reference"][row, 0], 0.0)
        np.testing.assert_allclose(
            corr.values()[1, 0, 0, 0, :, 1, :],
            audit["target"][row] / audit["reference"][row, 0],
        )
        with self.assertRaisesRegex(ValueError, "Zero FO"):
            hc.matched_helicities(np.ones(1), np.zeros((1, 9)))

    def test_signed_alternate_preserved(self):
        ref, labels, status, target = fixture()
        target[..., 1] *= -1.0
        corr, audit = hc.grouped_tensor(
            ref, target, labels, status, ["central", "signed"]
        )
        np.testing.assert_array_equal(
            audit["nonpositive_target_ul"][:, 1], audit["reason"] == "pass"
        )
        self.assertLess(corr.values()[1, 0, 0, 0, 0, 1, 1], 0.0)
        target[..., 0] *= -1.0
        with self.assertRaisesRegex(ValueError, "Nonpositive central"):
            hc.grouped_tensor(ref, target, labels, status, ["central", "signed"])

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

    def test_shifted_anchor_with_native_parameters(self):
        from scripts.corrections.cache_to_theorycorr import helicity_evaluation_point

        conf = configparser.ConfigParser()
        conf.read_dict(
            {"QCD": {"alphas_mu0": ".118"}, "Nonperturbative": {"lambda2": ".25"}}
        )
        backend = SimpleNamespace(
            param_names=["alphas", "np_eff_lambda2", "hq_blend"],
            anchor=np.array([0.118, 0.25, 0.0]),
            conf=conf,
            native_anchor_check=True,
        )
        overrides, base, cfg, native_only = helicity_evaluation_point(
            backend, ["lambda2=0.5"]
        )
        np.testing.assert_array_equal(base, [0.118, 0.5, 0.0])
        self.assertEqual(cfg["Nonperturbative"]["lambda2"], "0.5")
        self.assertEqual(overrides, {"lambda2": 0.5})
        self.assertEqual(native_only, ["hq_blend"])
        backend.native_anchor_check = False
        with self.assertRaisesRegex(ValueError, "native-only"):
            helicity_evaluation_point(backend, [])

    def test_unused_cache_cells(self):
        ref, labels, status, target = fixture()

        class EmptyOutside(MockBackend):
            def fixed_order(self, point):
                values = super().fixed_order(point)
                values[0] = 0.0
                return values

        backend = EmptyOutside()
        points = OrderedDict(central={})
        with self.assertRaisesRegex(ValueError, "Zero FO"):
            hc.evaluate_variations(backend, ref, backend.anchor, points)
        active = status == hc.STATUS["pass"]
        values, covered, _ = hc.evaluate_variations(
            backend, ref, backend.anchor, points, active=active
        )
        self.assertEqual(covered.sum(), 2)
        np.testing.assert_array_equal(values[2, 1, 2, 0], 0.0)
        self.assertGreater(values[1, 0, 0, 0, 0, 0], 0.0)
        fo = np.zeros((2, 9))
        fo[:, 0] = 1.0
        np.testing.assert_array_equal(
            hc.matched_helicities(np.array([-1.0, 2.0]), fo)[:, 0], [-1.0, 2.0]
        )

    def test_shard_streaming(self):
        ref, *_ = fixture()
        backend = MockBackend()
        points = OrderedDict(central={}, pdf1={"pdf_eig0": 1.0})
        expected, coverage, mapping = hc.evaluate_variations(
            backend, ref, backend.anchor, points
        )
        shards = []
        for i in range(2):
            shard = SimpleNamespace(
                bins=backend.bins[i : i + 1],
                param_names=backend.param_names,
                anchor=backend.anchor,
                rapidity_factor=2.0,
                matched=lambda p, i=i: backend.matched(p)[i : i + 1],
                fixed_order=lambda p, i=i: backend.fixed_order(p)[i : i + 1],
            )
            shards.append(shard)
        streamed = SimpleNamespace(iter_shards=lambda: iter(reversed(shards)))
        result, present, recorded = hc.evaluate_variations(
            streamed, ref, backend.anchor, points
        )
        np.testing.assert_array_equal(result, expected)
        np.testing.assert_array_equal(present, coverage)
        self.assertEqual(recorded, mapping)
        streamed.iter_shards = lambda: iter([shards[0], shards[0]])
        with self.assertRaisesRegex(ValueError, "Duplicate"):
            hc.evaluate_variations(streamed, ref, backend.anchor, points)

    def test_bundle_adapter(self):
        from wremnants.postprocessing.scetlib_ad.helicity_backend import HelicityBackend

        ref, *_ = fixture()
        with tempfile.TemporaryDirectory() as tmp:
            root = pathlib.Path(tmp)
            (root / "prod/scetlib_run").mkdir(parents=True)
            (root / "prod/scetlib_run/defaults.conf").write_text(
                "[QCD]\nalphas_mu0=.118\n"
            )
            conf = root / "matched.conf"
            conf.write_text("[QCD]\nalphas_mu0=.118\n")
            paths = []
            for i, row in enumerate(MockBackend.bins):
                path = root / str(i)
                path.mkdir()
                (path / "READY").touch()
                paths.append(path)
                (path / "fo.conf").write_text("[QCD]\nalphas_mu0=.118\n")
                manifest = dict(
                    format="scetlib-helicity-bundle-v1",
                    names=["alphas"],
                    anchor=[0.118],
                    components=[-2, *range(8)],
                    n_eig=0,
                    has_as=True,
                    member_plan={},
                    bins=[row.tolist()],
                    folded_factor=2.0,
                    raw_units="pb integrated over positive Y bin",
                    angular_convention="positive-rapidity Collins-Soper; fold with beam-axis reversal",
                    files_sha256={"matched.conf": hc.sha256(conf), "fo.conf": "mock"},
                )
                (path / "manifest.json").write_text(json.dumps(manifest))

            class Native:
                live = 0
                maximum = 0

                def __init__(self, path, threads):
                    Native.live += 1
                    Native.maximum = max(Native.maximum, Native.live)
                    self.bins = np.array(
                        json.loads((path / "manifest.json").read_text())["bins"]
                    )
                    self.names = ["alphas"]
                    self.anchor = np.array([0.118])
                    self.setup = SimpleNamespace(
                        sing=SimpleNamespace(gradient_central=lambda: self.anchor)
                    )

                def __del__(self):
                    Native.live -= 1

                def evaluate(self, point, folded):
                    v = np.zeros((1, 10))
                    v[:, :3] = [3.0, 2.0, 0.2]
                    return dict(
                        value=v * (2 if folded else 1),
                        sigma_i=v[:, 2:] / v[:, 1:2] * v[:, 0:1] * (2 if folded else 1),
                        labels=[
                            "sigma_UL_matched",
                            "sigma_UL_FO",
                            *[f"sigma_{i}" for i in range(8)],
                        ],
                    )

            module = SimpleNamespace(
                HelicityCache=Native,
                scetlib_setup=SimpleNamespace(repo_root=lambda: root),
            )
            with patch.dict("sys.modules", {"helicity_cache": module}):
                backend = HelicityBackend(conf, paths, threads=1)
                target, covered, mapping = hc.evaluate_variations(
                    backend, ref, backend.anchor, OrderedDict(central={})
                )
                np.testing.assert_allclose(target[covered][:, 0, 0], 6.0)
                np.testing.assert_allclose(target[covered][:, 1, 0], 0.6)
                self.assertEqual(Native.maximum, 1)
                self.assertEqual(Native.live, 0)
                from scripts.tests.validate_cache_helicity import check_native_numerator

                payload = dict(
                    fine_target_cross_sections=target,
                    target_evaluated=covered,
                    grouped_cross_sections=dict(covered=covered),
                    variation_points=mapping,
                )
                checked = check_native_numerator(payload, ref, paths, 1)
                self.assertEqual(checked["bins"], 2)
                self.assertLess(checked["max_error_over_target_UL"], 1e-15)
                with self.assertRaisesRegex(ValueError, "Duplicate"):
                    HelicityBackend(conf, [paths[0], paths[0]])
                originals = [(p / "manifest.json").read_text() for p in paths]
                for path, scope in zip(
                    paths, ("fo-parameters-only", "current-nuisances")
                ):
                    m = json.loads((path / "manifest.json").read_text())
                    m.update(
                        format="scetlib-helicity-bundle-v2",
                        fo_pdf_policy="central-ratio-scaled",
                        central_fo_ratio_scope=scope,
                    )
                    (path / "manifest.json").write_text(json.dumps(m))
                with self.assertRaisesRegex(ValueError, "central_fo_ratio_scope"):
                    HelicityBackend(conf, paths)
                m = json.loads((paths[0] / "manifest.json").read_text())
                del m["central_fo_ratio_scope"]
                (paths[0] / "manifest.json").write_text(json.dumps(m))
                normalized = HelicityBackend(conf, paths)
                self.assertEqual(
                    normalized.manifests[0]["central_fo_ratio_scope"],
                    "current-nuisances",
                )
                for path, original in zip(paths, originals):
                    (path / "manifest.json").write_text(original)
                conf.write_text("[QCD]\nalphas_mu0=.120\n")
                with self.assertRaisesRegex(ValueError, "--conf"):
                    HelicityBackend(conf, paths)
                (paths[0] / "READY").unlink()
                with self.assertRaisesRegex(ValueError, "not READY"):
                    HelicityBackend(conf, paths)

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
        from wremnants.postprocessing.scetlib_ad import lambda_central

        with tempfile.TemporaryDirectory() as tmp:
            outdir = pathlib.Path(tmp) / "TheoryCorrections"
            outdir.mkdir()
            for label, factor in [("Z", 1.0), ("Ztautau", 2.0)]:
                h = corr.copy()
                h.values()[..., 1, :] *= factor
                with lz4.frame.open(
                    f"{outdir}/{gen}_Corr{label}.pkl.lz4", "wb"
                ) as stream:
                    pickle.dump(
                        {
                            label: {
                                tc.get_corr_name(gen): h,
                                "correction_metadata": hc.WEIGHT_METADATA,
                            },
                            "file_meta_data": {
                                "mock_cache": {
                                    "config": {
                                        "Nonperturbative": {"lambda2": ".25"},
                                        "QCD": {"alphas_mu0": ".118"},
                                    }
                                }
                            },
                        },
                        stream,
                    )
            helpers = tc.load_corr_helpers(
                ["Zmumu_13TeVGen", "Ztautau_13TeVGen"], [gen], base_dir=str(outdir)
            )
            mu, tau = (helpers[p][gen] for p in helpers)
            self.assertEqual(mu.correction_metadata, hc.WEIGHT_METADATA)
            np.testing.assert_allclose(
                tau.hist.values()[..., 1, :], 2 * mu.hist.values()[..., 1, :]
            )
            self.assertEqual(mu.hist.axes.name[-3:], ("helicity", "corr", "vars"))

            configs = lambda_central.build_corr_config_meta([gen], data_dir=tmp)
            self.assertEqual(set(configs), {"Z", "Ztautau"})
            self.assertEqual(configs["Ztautau"]["config"]["QCD"]["alphas_mu0"], ".118")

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

    def test_scetlib_tensor_contract(self):
        try:
            from scetlib_run.helicity import wremnants_correction_tensor
        except ImportError:
            self.skipTest("SCETlib Python package not on PYTHONPATH")
        ref, labels, status, target = fixture()
        labels = np.arange(labels.size).reshape(labels.shape)
        status = np.zeros_like(status)
        ours, _ = hc.grouped_tensor(
            ref, target, labels, status, ["central", "v1"], min_mass=0.0
        )
        upstream_target = hist.Hist(
            *(
                hist.axis.Variable(ref.axes[n].edges, name=m)
                for n, m in zip(hc.AXES[:3], ["Q", "absY", "qT"])
            ),
            hist.axis.StrCategory(
                ["UL"] + list(map(str, range(8))), name="helicity", overflow=False
            ),
            hist.axis.StrCategory(["central", "v1"], name="vars", overflow=False),
        )
        upstream_target.values()[...] = target[:, :, :, 0, :, :]
        expected = wremnants_correction_tensor(upstream_target, ref)
        np.testing.assert_array_equal(
            ours.values(flow=True), expected.values(flow=True)
        )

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
