"""In-situ efficiency helpers on synthetic MC efficiencies: conservation of
pass + fail, the stored derivatives, and the consistency checks of the inputs."""

import os
import pickle
import tempfile
import unittest

import h5py
import hist
import lz4.frame
import numpy as np

from wremnants.production import muon_efficiencies_insitu as insitu
from wums import ioutils

N_ETA = 2
LABELS = insitu.insitu_parameter_labels(N_ETA)
NOMINAL, FAIL_ISO, FAIL_HLT, FAIL_ID = range(4)


def dump(path, content):
    with lz4.frame.open(path, "wb") as fout:
        pickle.dump({"test": content, "meta_data": {}}, fout)
    return path


def write_effMC(path, seed=1):
    rng = np.random.default_rng(seed)
    opts = dict(underflow=False, overflow=False)
    eta = hist.axis.Regular(N_ETA, -2.4, 2.4, name="eta", **opts)
    pt = hist.axis.Regular(4, 26, 65, name="pt", **opts)
    charge = hist.axis.Regular(2, -2, 2, name="charge", **opts)
    ut = hist.axis.Regular(3, -30, 100, name="ut", **opts)
    effMC = {}
    for step, axes in (
        ("idip", (eta, pt, charge)),
        ("trigger", (eta, pt, charge, ut)),
        ("iso", (eta, pt, ut)),
    ):
        h = hist.Hist(*axes, storage=hist.storage.Weight())
        h.values()[...] = rng.uniform(0.7, 0.999, h.shape)
        effMC[step] = h
    return dump(path, {"process": "test", "effMC": effMC})


def make_theta(seed=2):
    # The constant terms put the scale factors on both sides of 1 and of the cap.
    rng = np.random.default_rng(seed)
    theta = rng.normal(0, 0.01, len(LABELS))
    n_c2d = insitu.insitu_n_coeff_pt * insitu.insitu_n_coeff_ut
    n_id = 2 * N_ETA * insitu.insitu_n_coeff_pt
    constant = np.r_[
        np.arange(0, n_id, insitu.insitu_n_coeff_pt),
        np.arange(n_id, len(LABELS), n_c2d),
    ]
    theta[constant] = rng.uniform(-0.1, 0.3, constant.size)
    return theta


def write_sf(path, theta, **extra):
    return dump(path, {"theta_central": dict(zip(LABELS, theta)), **extra})


class Helpers:
    """The C++ helpers of one linearisation point; a leg is (pt, eta, charge, ut)."""

    def __init__(self, effMC_file, sf_file, single_leg):
        self.tensor, self.central, _ = insitu.make_muon_insitu_efficiency_helper(
            effMC_file, single_leg=single_leg, central_sf_file=sf_file
        )
        self.single_leg = single_leg

    def args(self, probe, tag, category, prompt=True):
        tag_args = () if self.single_leg else (*tag, True)
        return (*probe, prompt, *tag_args, category)

    def weight(self, *args, **kwargs):
        return self.central(*self.args(*args, **kwargs))

    def gradient(self, *args, **kwargs):
        """Stored dlnW/dtheta of all coefficients."""
        res = self.tensor(*self.args(*args, **kwargs), 1.0)
        res = np.array([res(i) for i in range(len(LABELS))])
        return np.log(res) / insitu.insitu_delta


class TestHelpers(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        cls.tmp = tempfile.TemporaryDirectory()
        cls.addClassCleanup(cls.tmp.cleanup)
        cls.effMC_file = write_effMC(os.path.join(cls.tmp.name, "effMC.pkl.lz4"))
        cls.effMC = insitu.make_muon_insitu_effMC_helper(cls.effMC_file)
        cls.theta = make_theta()
        cls.sf_file = write_sf(os.path.join(cls.tmp.name, "sf.pkl.lz4"), cls.theta)
        cls.helpers = [
            Helpers(cls.effMC_file, cls.sf_file, single_leg)
            for single_leg in (True, False)
        ]
        rng = np.random.default_rng(3)
        # beyond the window edges as well, where the helper clamps; float32 as in
        # the helper arguments
        cls.points = [
            tuple(
                (
                    float(np.float32(rng.uniform(24, 70))),
                    float(np.float32(rng.uniform(-2.4, 2.4))),
                    int(rng.choice([-1, 1])),
                    float(np.float32(rng.uniform(-40, 110))),
                )
                for _ in ("probe", "tag")
            )
            for _ in range(100)
        ]

    def leg(self, leg):
        """MC efficiency and uncapped scale factor per step."""
        pt, eta, charge, ut = leg
        b = self.effMC["idip"].axes[0].index(eta)
        q = int(charge > 0)
        ipt = self.effMC["idip"].axes[1].index(np.clip(pt, 26, 64.99))
        iut = self.effMC["iso"].axes[2].index(np.clip(ut, -30, 99.99))
        n_pt, n_ut = insitu.insitu_n_coeff_pt, insitu.insitu_n_coeff_ut
        b_pt = np.stack(
            insitu._cheb(insitu._xtil(np.array([pt]), *insitu.insitu_pt_range), n_pt)
        )[:, 0]
        b_ut = np.stack(
            insitu._cheb(insitu._xtil(np.array([ut]), *insitu.insitu_ut_range), n_ut)
        )[:, 0]
        b_2d = np.outer(b_pt, b_ut).ravel()
        n_id, n_hlt = 2 * N_ETA * n_pt, 2 * N_ETA * n_pt * n_ut
        out = {}
        for step, index, offset, basis in (
            ("idip", (b, ipt, q), (q * N_ETA + b) * n_pt, b_pt),
            ("trigger", (b, ipt, q, iut), n_id + (q * N_ETA + b) * b_2d.size, b_2d),
            ("iso", (b, ipt, iut), n_id + n_hlt + b * b_2d.size, b_2d),
        ):
            eff = self.effMC[step].values()[index]
            sf = 1 + basis @ self.theta[offset : offset + basis.size]
            out[step] = eff, sf
        return out

    def is_capped(self, leg):
        return any(sf > insitu.insitu_sf_cap(e) for e, sf in self.leg(leg).values())

    def test_pass_plus_fail(self):
        """The four categories partition the probes, so neither the central
        weights nor any coefficient may change their sum."""
        capped = [self.is_capped(probe) for probe, _ in self.points]
        self.assertGreater(sum(capped), 10)
        self.assertGreater(len(capped) - sum(capped), 10)
        for helpers in self.helpers:
            for probe, tag in self.points:
                e = {step: eff for step, (eff, _) in self.leg(probe).items()}
                fractions = {
                    NOMINAL: e["idip"] * e["trigger"] * e["iso"],
                    FAIL_ISO: e["idip"] * e["trigger"] * (1 - e["iso"]),
                    FAIL_HLT: e["idip"] * (1 - e["trigger"]),
                    FAIL_ID: 1 - e["idip"],
                }
                total, gradient = 0.0, np.zeros(len(LABELS))
                for category, fraction in fractions.items():
                    w = fraction * helpers.weight(probe, tag, category)
                    total += w
                    gradient += w * helpers.gradient(probe, tag, category)
                # what is left is the tag leg, which alone acts for a nonprompt probe
                w_tag = helpers.weight(probe, tag, NOMINAL, prompt=False)
                g_tag = helpers.gradient(probe, tag, NOMINAL, prompt=False)
                self.assertAlmostEqual(total, w_tag, places=10)
                np.testing.assert_allclose(gradient, w_tag * g_tag, atol=1e-6)

    def test_central_weights(self):
        """Scale factor and fail factor of the ID step, and their cap."""
        for probe, tag in self.points:
            eff, sf = self.leg(probe)["idip"]
            fail = self.helpers[0].weight(probe, tag, FAIL_ID)
            expected = max((1 - eff * sf) / (1 - eff), insitu.insitu_fail_floor)
            self.assertAlmostEqual(fail, expected, places=9)

    def test_stored_derivatives(self):
        """The stored response is the derivative of the central weight."""
        step = 1e-5
        direction = np.random.default_rng(4).normal(0, 1, len(LABELS))
        for helpers in self.helpers:
            shifted = [
                Helpers(
                    self.effMC_file,
                    write_sf(
                        os.path.join(self.tmp.name, f"sf_{sign}.pkl.lz4"),
                        self.theta + sign * step * direction,
                    ),
                    helpers.single_leg,
                )
                for sign in (1, -1)
            ]
            n_checked = 0
            for probe, tag in self.points:
                # the capped scale factor does not follow the coefficients
                if self.is_capped(probe) or self.is_capped(tag):
                    continue
                n_checked += 1
                for category in (NOMINAL, FAIL_ISO, FAIL_HLT, FAIL_ID):
                    up, down = (h.weight(probe, tag, category) for h in shifted)
                    stored = helpers.gradient(probe, tag, category) @ direction
                    numerical = np.log(up / down) / (2 * step)
                    self.assertLess(
                        abs(stored - numerical), 1e-4 * max(1, abs(numerical))
                    )
            self.assertGreater(n_checked, 5)

    def test_bound_matches_helper(self):
        """The fit penalty starts from the scale factor the MC was weighted with,
        and measures the coefficients in the unit of the fitted nuisances."""
        aux = insitu.build_insitu_bound_aux(
            self.effMC, theta_central=self.theta, include_edges=False
        )
        self.assertEqual(aux["coeff_scale"][0], insitu.insitu_unit)
        h = self.effMC["idip"]
        cells = [
            (float(pt), float(eta), charge, 0.0)
            for eta in h.axes[0].centers
            for charge in (-1, 1)
            for pt in h.axes[1].centers
        ]
        e, sf = aux["effmc"][: len(cells)], 1 + aux["offset"][: len(cells)]
        weights = [self.helpers[0].weight(cell, None, FAIL_ID) for cell in cells]
        np.testing.assert_allclose((1 - e * sf) / (1 - e), weights, rtol=1e-9)


class TestInputChecks(unittest.TestCase):
    def setUp(self):
        tmp = tempfile.TemporaryDirectory()
        self.addCleanup(tmp.cleanup)
        self.dir = tmp.name
        self.effMC = {
            name: write_effMC(self.path(f"effMC_{name}.pkl.lz4"), seed)
            for seed, name in enumerate(("z", "w"))
        }
        self.sf = write_sf(self.path("sf.pkl.lz4"), make_theta(5))
        self.other_sf = write_sf(self.path("other_sf.pkl.lz4"), make_theta(6))
        self.z = self.histmaker_file("z", self.sf)
        self.w = self.histmaker_file("w", self.sf)

    def path(self, name):
        return os.path.join(self.dir, name)

    def histmaker_file(self, name, sf, postfix="", **changes):
        config = insitu.make_insitu_config(self.effMC[name], sf)
        return self.write_meta(f"{name}{postfix}", {"insituConfig": config | changes})

    def write_meta(self, name, args):
        path = self.path(f"{name}.hdf5")
        with h5py.File(path, "w") as fout:
            ioutils.pickle_dump_h5py("meta_info", {"args": args}, fout)
        return path

    def check(self, *files, sf=None, effMC=("z", "w")):
        return insitu.check_insitu_inputs(
            files, [self.effMC[name] for name in effMC], sf or self.sf
        )

    def test_consistent(self):
        config = self.check(self.z, self.z, self.w)
        self.assertEqual(config["delta"], insitu.insitu_delta)
        self.assertEqual(config["unit"], insitu.insitu_unit)
        self.assertEqual(config["sf_file"], self.sf)
        self.assertEqual(config["effMC_files"], sorted(self.effMC.values()))

    def test_mismatch(self):
        for changes in ({"delta": 0.01}, {"fail_floor": 0.1}, {"pt_range": (26, 60)}):
            with self.assertRaisesRegex(ValueError, next(iter(changes))):
                self.check(self.z, self.histmaker_file("w", self.sf, "_x", **changes))
        with self.assertRaisesRegex(ValueError, "different central scale factors"):
            self.check(self.z, self.histmaker_file("w", self.other_sf, "_x"))
        with self.assertRaisesRegex(ValueError, "insituSFFile"):
            self.check(self.z, self.w, sf=self.other_sf)
        with self.assertRaisesRegex(ValueError, "insituEffMCFile"):
            self.check(self.z, self.w, effMC=("z",))
        with self.assertRaisesRegex(ValueError, "does not record"):
            self.check(self.z, self.write_meta("legacy", {"insituSFFile": self.sf}))

    def test_iteration(self):
        meta = {"meta_info_input": {"insitu_config": self.check(self.z, self.w)}}
        unit = insitu.insitu_unit_from_fit(meta, self.sf)
        self.assertEqual(unit, insitu.insitu_unit)
        for wrong in (self.other_sf, None):
            with self.assertRaisesRegex(ValueError, "prevSFFile"):
                insitu.insitu_unit_from_fit(meta, wrong)
        # fits from before the configuration was stored
        legacy = {"insituSFFile": "/elsewhere/sf.pkl.lz4"}
        meta = {"meta_info_input": {"meta_info": {"args": legacy}}}
        self.assertEqual(insitu.insitu_unit_from_fit(meta, self.sf), 0.01)
        with self.assertRaisesRegex(ValueError, "prevSFFile"):
            insitu.insitu_unit_from_fit(meta, self.other_sf)

    def test_sf_windows(self):
        sf = write_sf(self.path("w.pkl.lz4"), make_theta(), pt_range=(26, 60))
        with self.assertRaisesRegex(ValueError, "pt_range"):
            insitu.load_insitu_central(sf, N_ETA)


if __name__ == "__main__":
    unittest.main()
