"""Gen-reco correlation of the signal MC stat (setupRabbit.py --correlateSignalMCstat).

Events with a gen bin and, if reconstructed, a bin of one of two reco channels: the
nominal one, fitted in pt and a region axis the gen fit does not have, and a fail
category. The reco weights have an extra spread (pileup) and a scale (efficiency SF) that
the gen-level yields do not have. The beta variations have to reproduce the covariance
computed from the events, and the total variance of the gen-level yields is preserved.
"""

from types import SimpleNamespace

import hist
import numpy as np
import pytest

from rabbit.tensorwriter import TensorWriter
from wremnants.postprocessing import rabbit_helpers

LUMI = 16.8
NAME = "postfsr_yieldsUnfolding_theory_weight"


def _fill(axes, cols, weight):
    h = hist.Hist(*axes, storage=hist.storage.Weight())
    h.fill(*cols, weight=weight)
    return h


def _datagroups(writer, channel, reco_channel, hists):
    group = SimpleNamespace(hists={})
    return SimpleNamespace(
        writer=writer,
        channel=channel,
        recoChannel=reco_channel,
        groups={"Zmumu": group},
        gen_axes_names=["ptVGen"],
        lumi=LUMI,
        lumiScale=1.0,
        expandProcesses=lambda samples: ["Zmumu"],
        loadHistsForDatagroups=lambda base, name, **kwargs: group.hists.update(
            syst=hists[f"{base}_{name}"]
        ),
    )


@pytest.fixture(scope="module")
def setup():
    rng = np.random.default_rng(1)
    n = 400_000
    gen = rng.uniform(0, 50, n)  # 40-50 is the overflow
    acc = rng.uniform(size=n) < 0.95
    reco = gen + rng.normal(0, 4, n)
    region = rng.integers(0, 2, n)
    where = rng.choice(3, n, p=[0.6, 0.2, 0.2])  # nominal, fail, not reconstructed
    w = rng.uniform(0.8, 1.2, n) * 1e-3
    w_reco = w * rng.gamma(5.0, 0.2, n) * np.where(where == 1, 1.3, 0.9)

    ax_gen = hist.axis.Regular(4, 0, 40, name="ptVGen", underflow=False)
    ax_acc = hist.axis.Boolean(name="acceptance")
    ax_pt = hist.axis.Regular(10, 0, 40, name="ptll")
    ax_reg = hist.axis.Integer(0, 2, name="region", flow=False)
    ax_mu = hist.axis.Regular(5, 0, 40, name="pt")

    writer = TensorWriter()
    to_yield = 1000 * LUMI
    hists, truth = {}, {}
    gen_bin = np.minimum((gen // 10).astype(int), 4)
    for channel, base, axes, cols, sel in [
        ("ch0", "nominal", [ax_reg, ax_pt], [region, reco], where == 0),
        ("ch1", "failIso", [ax_mu], [reco], where == 1),
    ]:
        c = [x[sel] for x in cols]
        # as in the datagroups, the scale of a histogram depends on its channel
        scale = to_yield if base == "failIso" else 1.0
        hists[f"{base}_{NAME}"] = _fill(
            [*reversed(axes), ax_gen, ax_acc],
            [*reversed(c), gen[sel], acc[sel]],
            w[sel] * scale,
        )
        h = _fill(axes, c, w_reco[sel] * to_yield)
        writer.add_channel(h.axes, channel)
        writer.add_process(h, "Zmumu", channel, signal=True)

        index = [a.index(x) for a, x in zip(axes, c)]
        shape = [a.size for a in axes]
        inside = np.all([(i >= 0) & (i < s) for i, s in zip(index, shape)], axis=0)
        flat = np.ravel_multi_index([i[inside] for i in index], shape)
        use = acc[sel][inside]
        cov = np.zeros((5, int(np.prod(shape))))
        np.add.at(
            cov,
            (gen_bin[sel][inside][use], flat[use]),
            (w * w_reco)[sel][inside][use],
        )
        truth[channel] = cov / np.sqrt(h.variances().ravel() / to_yield**2)[None, :]

    hgen = _fill([ax_gen], [gen[acc]], w[acc])
    writer.add_channel(hgen.axes, "chZ_masked", masked=True, flow=True)
    writer.add_process(hgen, "Zmumu", "chZ_masked", signal=True)

    gen_dg = _datagroups(writer, "chZ_masked", "ch0", hists)
    kwargs = dict(samples="signal_samples")
    rabbit_helpers.add_explicit_BinByBinStat(
        gen_dg, ["ptll"], source=("nominal", NAME), **kwargs
    )
    rabbit_helpers.add_explicit_BinByBinStat(
        _datagroups(writer, "ch1", None, hists),
        [],
        source=("failIso", NAME),
        gen_datagroups=gen_dg,
        **kwargs,
    )
    return writer, hgen, truth


@pytest.mark.parametrize("channel", ["ch0", "ch1"])
def test_variations_match_the_event_level_covariance(setup, channel):
    writer, _, truth = setup
    variation = writer.dict_beta_variations["chZ_masked"][channel]["Zmumu"]
    assert variation.shape == truth[channel].shape
    # the sums over the gen or reco bins average out the noise of the formula, up to
    # ~2.5% for the gen overflow. Ignoring the spread of the reco weights would be 9% off
    for axis in (0, 1):
        np.testing.assert_allclose(
            variation.sum(axis=axis), truth[channel].sum(axis=axis), rtol=0.04
        )
    big = truth[channel] > 0.2 * truth[channel].max()
    np.testing.assert_allclose(variation[big], truth[channel][big], rtol=0.05)


def test_total_variance_is_preserved(setup):
    writer, hgen, _ = setup
    sources = writer.dict_beta_variations["chZ_masked"]
    explained = sum(np.sum(s["Zmumu"] ** 2, axis=1) for s in sources.values())
    remaining = writer.dict_sumw2["chZ_masked"]["Zmumu"]
    assert np.all(remaining > 0) and np.all(explained > 0)
    np.testing.assert_allclose(remaining + explained, hgen.variances(flow=True))


def test_reco_fit_without_the_gen_variable_raises(setup):
    writer, _, _ = setup
    h = hist.Hist(
        hist.axis.Regular(2, 0, 2, name="other"),
        hist.axis.Regular(4, 0, 40, name="ptVGen", underflow=False),
        hist.axis.Boolean(name="acceptance"),
        storage=hist.storage.Weight(),
    )
    dg = _datagroups(writer, "chZ_masked", "ch0", {f"nominal_{NAME}": h})
    with pytest.raises(NotImplementedError, match="correlateSignalMCstat"):
        rabbit_helpers.add_explicit_BinByBinStat(dg, ["ptll"], source=("nominal", NAME))


def test_low_mass_background_cannot_populate_full_phase_space():
    reco = hist.axis.Regular(1, 0, 1, name="ptll", flow=False)
    gen = hist.axis.Regular(2, 0, 2, name="ptVGen", flow=False)
    acc = hist.axis.Boolean(name="acceptance")
    writer = TensorWriter()
    for channel, ax, masked in (("chW", reco, False), ("chZ_full_masked", gen, True)):
        h = hist.Hist(ax, storage=hist.storage.Weight())
        h.values()[...] = h.variances()[...] = 20
        writer.add_channel(h.axes, channel, masked=masked)
        writer.add_process(h, "Zmumu", channel, signal=True)

    z = _datagroups(writer, "chZ_full_masked", "chZ", {})
    w = _datagroups(writer, "chW", None, {})
    signal = SimpleNamespace(name="signal")
    z.groups["Zmumu"].members = [signal]
    w.groups["Zmumu"].members = [signal, SimpleNamespace(name="low_mass")]

    def load(*args, members=None, **kwargs):
        h = hist.Hist(reco, gen, acc, storage=hist.storage.Weight())
        # Signal only in gen bin 1. Out-of-acceptance signal counts for full
        # phase space. The low-mass sample has no gen counterpart.
        h.values()[0, 1, :] = [5, 5]
        if members is None:
            h.values()[0, 0, 0] = 10
        h.variances()[...] = h.values()
        w.groups["Zmumu"].hists["syst"] = h

    w.loadHistsForDatagroups = load
    rabbit_helpers.add_explicit_BinByBinStat(
        w, [], source=("nominal", NAME), gen_datagroups=z
    )
    var = writer.dict_beta_variations[z.channel][w.channel]["Zmumu"]
    np.testing.assert_allclose(var[:, 0], [0, 10 / np.sqrt(20) / (LUMI * 1000)])


def test_signed_weights_use_migration_variance():
    reco = hist.axis.Regular(1, 0, 1, name="ptll", flow=False)
    gen = hist.axis.Regular(2, 0, 2, name="ptVGen", flow=False)
    acc = hist.axis.Boolean(name="acceptance")
    response = _fill(
        [reco, gen, acc],
        [[0.5] * 4, [0.5, 0.5, 1.5, 1.5], [True] * 4],
        [-3, 2, 2, 3],
    )
    writer = TensorWriter()
    writer.add_channel([reco], "ch0")
    writer.add_process(response.project("ptll"), "Zmumu", "ch0", signal=True)
    writer.add_channel([gen], "chZ_masked", masked=True)
    truth = hist.Hist(gen, storage=hist.storage.Weight())
    truth.values()[...] = truth.variances()[...] = 100
    writer.add_process(truth, "Zmumu", "chZ_masked", signal=True)
    dg = _datagroups(writer, "chZ_masked", "ch0", {f"nominal_{NAME}": response})
    rabbit_helpers.add_explicit_BinByBinStat(dg, ["ptll"], source=("nominal", NAME))
    beta = writer.dict_beta_variations[dg.channel]["ch0"]["Zmumu"]
    # The first cell's signed yield is negative, but both have sum(w**2) = 13.
    np.testing.assert_allclose(beta[:, 0], np.array([13, 13]) / np.sqrt(26))
