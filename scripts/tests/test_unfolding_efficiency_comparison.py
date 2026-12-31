"""Numerical checks for the unfolding comparison, without rendering plots."""

from types import SimpleNamespace

import h5py
import hist
import numpy as np
import pytest
import tensorflow as tf

from rabbit.inputdata import FitInputData
from rabbit.tensorwriter import TensorWriter
from scripts.plotting.plot_unfolding_efficiency_comparison import Fit


def test_correlated_mc_requires_rabbit_projections(tmp_path):
    card = tmp_path / "beta.hdf5"
    with h5py.File(card, "w") as f:
        f["hbetavariations"] = np.zeros((1, 2, 1))
    with pytest.raises(ValueError, match="beta variations"):
        Fit(card, None, "beta", None)


@pytest.mark.parametrize("sparse", [False, True])
@pytest.mark.parametrize("asymmetric", [False, True])
def test_masked_postfit_and_derivative(tmp_path, sparse, asymmetric):
    writer = TensorWriter(sparse=sparse)
    ax = hist.axis.Regular(3, 0, 3, name="ptVGen")
    for name, values in [("reco", [4, 8, 2]), ("chZ_masked", [10, 0, 20])]:
        writer.add_channel([ax], name, masked=name != "reco")
        h = hist.Hist(ax, storage=hist.storage.Weight())
        h.values()[...] = h.variances()[...] = values
        if name == "reco":
            writer.add_data(h, name)
        writer.add_process(h, "sig", name, signal=True)
        writer.add_norm_systematic(
            "eff", "sig", name, [1.2, 0.9] if asymmetric else 1.2, symmetrize=None
        )
    writer.write(outfolder=str(tmp_path), outfilename="toy")
    d = FitInputData(tmp_path / "toy.hdf5")
    norm, lnk = Fit.channel(d, 3, 6)
    np.testing.assert_array_equal(norm[:, 0], [10, 0, 20])

    def yields(theta):
        return Fit.postfit(d, norm, lnk, np.array([theta]))[0][:, 0]

    np.testing.assert_allclose(yields(1.0), norm[:, 0] * 1.2)
    down = 0.9 if asymmetric else 1 / 1.2
    np.testing.assert_allclose(yields(-1.0), norm[:, 0] * down)
    _, jac = Fit.postfit(d, norm, lnk, np.array([0.2]))
    numerical = (yields(0.200001) - yields(0.199999)) / 2e-6
    np.testing.assert_allclose(jac[:, 0], numerical, rtol=1e-8)


@pytest.mark.parametrize(
    "changes, expected",
    [
        ({"noBinByBinStat": True}, 0.0),
        ({}, 13.0 * (40.0 / 30.0) ** 2),
        ({"binByBinStatMode": "full"}, 25.0),
        ({"binByBinStatMode": "full", "minBBKstat": 30.0}, 9.0),
        ({"binByBinStatDynamic": True}, 25.0),
        ({"binByBinStatType": "normal-additive"}, 13.0),
    ],
)
def test_postfit_mc_variance(changes, expected):
    d = SimpleNamespace(
        dtype=tf.float64,
        sumw=tf.constant([[10.0, 20.0, 30.0]], tf.float64),
        sumw2=tf.constant([[4.0, 9.0, 0.0]], tf.float64),
    )
    options = dict(
        noBinByBinStat=False, binByBinStatType="gamma", binByBinStatMode="lite"
    )
    options.update(changes)
    yp = np.array([[20.0, 20.0, 30.0]])
    np.testing.assert_allclose(Fit.mc_variance(d, slice(None), yp, options), [expected])


def test_requested_projection_order_and_z_flow():
    ch = "chZ_masked"
    pt = hist.axis.Regular(2, 0, 2, name="ptVGen", underflow=False)
    y = hist.axis.Regular(2, 0, 2, name="absYVGen", underflow=False)
    values = np.arange(1.0, 10.0).reshape(3, 3)
    fit = Fit.__new__(Fit)
    fit.label = "toy"
    fit.systs = ["eff"]
    fit.cov = np.eye(1)
    fit.channels = {
        ch: dict(
            axes=[pt, y],
            flow=True,
            y0=values.ravel(),
            y=values.ravel(),
            mc=values.ravel(),
            jac=np.ones((9, 1)),
        )
    }
    hp = hist.Hist(y, pt, storage=hist.storage.Weight())
    hp.values(flow=True)[...] = values.T
    hp.variances(flow=True)[...] = values.T + 1.0
    stored = {"hist_postfit_inclusive": SimpleNamespace(get=lambda: hp)}
    key = f"Project {ch} absYVGen ptVGen"
    result = {"mappings": {key: {"channels": {ch: stored}}}}
    fit.validate(result, ch)
    hp.variances(flow=True)[0, 0] += 1.0
    with pytest.raises(ValueError, match="uncertainties"):
        fit.validate(result, ch)
    # Only the rapidity distribution includes the transverse momentum overflow.
    _, pt_proj = fit.project(ch, "ptVGen", None)
    _, y_proj = fit.project(ch, "absYVGen", None)
    np.testing.assert_array_equal(pt_proj[0][2], values[:2, :2].sum(axis=1))
    np.testing.assert_array_equal(y_proj[0][2], values[:, :2].sum(axis=0))
