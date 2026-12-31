"""Folded muon response templates for raw and quantile recoil projections and
Collins-Soper angle quantiles."""

import hist
import numpy as np
import pytest
import ROOT

import narf
from wremnants.production import muon_calibration
from wremnants.production.histmaker_tools import make_quantile_helper
from wremnants.production.muon_efficiencies_insitu import insitu_ut_edges
from wremnants.utilities import common


def _helper(axes, rng):
    """A quantile helper as from make_quantile_helper: a CDF along the first axis in cells of
    the others."""
    h = hist.Hist(*axes, storage=hist.storage.Double())
    pdf = rng.uniform(0.2, 1.0, h.values(flow=True).shape)
    cdf = np.cumsum(pdf, axis=0)
    h.values(flow=True)[...] = (cdf - 0.5 * pdf) / cdf[-1:]
    conv = narf.hist_to_pyroot_boost(h, tensor_rank=0)
    return ROOT.narf.make_hist_helper(ROOT.std.move(conv))


@pytest.fixture(scope="module")
def setup():
    rng = np.random.default_rng(1)
    ut = hist.axis.Regular(130, -30, 100, name="ut")
    eta = hist.axis.Regular(6, -2.4, 2.4, name="eta")
    pt = hist.axis.Variable([26, 30, 34, 38, 42, 46, 50, 56, 65], name="pt")
    charge = hist.axis.Regular(2, -2, 2, name="charge")
    # the tables of mz_dilepton.py: cos(theta*) in quantiles of phi*
    helpers = make_quantile_helper(
        f"{common.data_dir}/angularCoefficients/mz_dilepton_scetlib_dyturbo_CT18Z_N3p0LL_N2LO_Corr_maxFiles_m1_csQuantiles.hdf5",
        ["cosThetaStarll", "phiStarll"],
        ["ptll", "absYll"],
        name="nominal_csQuantiles",
        n_quantiles=[8],
    )
    cs = muon_calibration.make_folded_cs_extra(*helpers)
    _, ptll, yll = helpers[0].axes
    uts = [
        muon_calibration.make_folded_recoUT_extra(
            _helper([ut, eta, pt, *([charge] if q else [])], rng), (-30, 100 - 1e-4), q
        )
        for q in (False, True)
    ]
    response = muon_calibration.make_quantile_spline_response_helper()
    raw = muon_calibration.make_folded_recoUT_extra(None, (-30, 100 - 1e-4), False)
    return dict(
        cs=cs, ut=uts[0], utq=uts[1], raw=raw, ptll=ptll, yll=yll, pt=pt, r=response
    )


def _trajectory(setup, extra, kinds, edges, event, iso=(0, 0)):
    obs, names = extra
    vec = ROOT.std.vector["int"]()
    axes = []
    q = np.linspace(0, 1, 9)
    for i, name in enumerate(names):
        vec.push_back(muon_calibration.FOLDED_Z_EXTRA_KIND + i)
        axes.append(np.asarray(insitu_ut_edges) if name == "recoUT" else q)
    for k, e in zip(kinds, edges):
        vec.push_back(k)
        axes.append(np.asarray(e, dtype=float))
    v = ROOT.std.vector["std::vector<double>"]()
    for e in axes:
        v.push_back(ROOT.std.vector["double"](list(map(float, e))))
    helper = ROOT.wrem.FoldedZTrajectoryHelper[type(obs)](
        setup["r"], 26.0, 65.0, 60.0, 120.0, vec, v, *iso, 0.15, False, 0.05, obs
    )
    traj = helper(*event)
    prob = np.array(list(ROOT.wrem.FoldedNominalHelper()(traj)))
    values = np.array([list(ROOT.wrem.folded_obs(traj, i)) for i in range(len(axes))])
    return traj, values, prob, axes


def _binned(values, prob, axes):
    return np.histogramdd(values.T, bins=axes, weights=prob)[0]


def _events(n, seed=2):
    rng = np.random.default_rng(seed)
    out = []
    while len(out) < n:
        pt = rng.uniform(30, 60, 2)
        eta = rng.uniform(-2.3, 2.3, 2)
        phi = np.array([0.3, 0.3 + np.pi + rng.normal(0, 0.15)])
        if phi[1] > np.pi:
            phi[1] -= 2 * np.pi
        m2 = 2 * pt[0] * pt[1] * (np.cosh(eta[0] - eta[1]) - np.cos(phi[0] - phi[1]))
        if not 70**2 < m2 < 110**2:
            continue
        gen = pt * (1 + rng.normal(0, 0.01, 2))
        q = int(rng.choice([-1, 1]))
        legs = [
            [pt[i], eta[i], phi[i], s * q, 0.1, True, gen[i], eta[i], s * q]
            for i, s in ((0, 1), (1, -1))
        ]
        out.append((*legs[0], *legs[1], 1.0))
    return out


# kinds: MLL 0, PTLL 1, ABSYLL 3, PT_FIRST 4, PT_SECOND 5
@pytest.mark.parametrize("name", ["cs", "ut", "utq"])
def test_crossings_against_a_fine_scan(setup, name):
    """The same trajectories cut in steps of 5 MeV, where the bins need no crossings."""
    kinds, edges = (
        ([1, 3], [setup["ptll"].edges, setup["yll"].edges])
        if name == "cs"
        else ([4], [setup["pt"].edges])
    )
    fine = np.linspace(26, 65, 7801)
    diff = []
    for event in _events(60):
        _, v, p, ax = _trajectory(setup, setup[name], kinds, edges, event)
        _, vf, pf, _ = _trajectory(
            setup, setup[name], kinds + [4, 5], edges + [fine, fine], event
        )
        n = len(ax)
        assert p.sum() == pytest.approx(pf.sum(), rel=1e-9)
        assert len(p) < len(pf) / 5
        diff.append(np.abs(_binned(v, p, ax) - _binned(vf[:n], pf, ax)).sum() / p.sum())
    # what remains is the width of the fine steps that contain a crossing
    assert np.mean(diff) < 5e-3
    assert np.max(diff) < 3e-2


@pytest.mark.parametrize("probe, tag, phi", [(45.0, 48.0, 2.8), (27.0, 60.0, 3.1)])
def test_raw_recoil_crossings(setup, probe, tag, phi):
    """Each leg follows the raw projection, even outside the quantile lookup range."""
    probe_leg = (probe, 0.2, 0.0, -1, 0.1, True, probe, 0.2, -1)
    tag_leg = (tag, -0.2, phi, 1, 0.1, True, tag, -0.2, 1)
    event = (*probe_leg, *tag_leg, 1.0)
    traj, values, _, axes = _trajectory(setup, setup["raw"], [], [], event)
    assert traj.n_contributing == 2
    c = np.cos(float(np.float32(phi)))
    start = 0
    for i in (0, 1):
        x = np.asarray(list(traj.legs[i].x))
        ut = x + tag * c if i == 0 else probe + x * c
        stop = start + len(x) - 1
        np.testing.assert_allclose(values[0, start:stop], (ut[1:] + ut[:-1]) / 2)
        for edge in axes[0]:
            if ut.min() < edge < ut.max():
                assert np.min(np.abs(ut - edge)) < 1e-10
        start = stop
    if probe == 27.0:
        assert values[0].min() < -30.0
    else:
        assert values[0].min() < 0.0 < values[0].max()


@pytest.mark.parametrize("kind", [-1, 8, muon_calibration.FOLDED_Z_EXTRA_KIND])
def test_invalid_or_duplicate_axis_is_rejected(setup, kind):
    with pytest.raises(Exception, match="FoldedZTrajectoryHelper: invalid axis"):
        _trajectory(setup, setup["ut"], [kind], [[0, 1]], _events(1)[0])


def test_isolation_cut_per_leg(setup):
    """Only the leg whose isolation is tested is restricted by it."""
    event = list(_events(1, seed=5)[0])
    event[4] = 0.15  # crossing exactly at the reconstructed pt of the first leg
    pt = event[0]
    full, passing, failing = (
        _trajectory(setup, setup["ut"], [4], [setup["pt"].edges], event, iso=(m, 0))[0]
        for m in (0, 1, -1)
    )
    x = lambda t, leg: np.array(list(t.legs[leg].x))
    assert x(passing, 0).min() >= pt - 1e-3
    assert x(failing, 0).max() <= pt + 1e-3
    for t in (passing, failing):
        np.testing.assert_allclose(x(t, 1), x(full, 1))


@pytest.mark.parametrize("leg", [0, 1])
def test_event_outside_the_window_does_not_contribute(setup, leg):
    """A muon above the pt window with a true pt inside it: the event is not in the
    histogram, and must not be folded into it."""
    event = list(_events(1, seed=5)[0])
    args = (setup, setup["ut"], [4], [setup["pt"].edges])
    assert _trajectory(*args, event)[0].n_contributing == 2
    # The failID probe's variable axis without overflow includes the last edge.
    event[9 * leg] = 65.0
    assert _trajectory(*args, event)[0].n_contributing == 2
    event[9 * leg] = 65.5
    assert _trajectory(*args, event)[0].n_contributing == 0
