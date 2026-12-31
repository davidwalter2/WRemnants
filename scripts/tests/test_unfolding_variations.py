"""The cross-section variations of the unfolding must be linear in the signal
fraction, and the masked channels are named after the boson."""

from types import SimpleNamespace

import hist
import numpy as np
import pytest

from wremnants.postprocessing import rabbit_helpers

GEN = ["ptGen", "absEtaGen"]


class FakeDatagroups:
    """Records the systematic and returns the histograms the writer would get."""

    def __init__(self, response, xnorm, nominal_name):
        self.response = response
        self.xnorm = xnorm
        self.nominalName = nominal_name
        self.channel = "chW_masked" if xnorm else "ch0"
        self.procGroups = {"signal_samples": ["Wmunu"]}
        self.scalemap_source = None

    def getHistsForProcAndSyst(self, proc, syst, nominal_name=None, **kwargs):
        self.scalemap_source = f"{nominal_name}_{syst}"
        return self.response.copy()

    def expandProcess(self, process):
        return ["Wmunu"]

    def processMembers(self, group):
        return [SimpleNamespace(name="Wplusmunu")]

    def addSystematic(self, **kwargs):
        self.syst = kwargs


@pytest.fixture
def response():
    h = hist.Hist(
        hist.axis.Regular(4, 0, 4, name="pt", flow=False),
        hist.axis.Regular(2, 0, 2, name="ptGen"),
        hist.axis.Regular(2, 0, 2, name="absEtaGen", underflow=False),
        hist.axis.Boolean(name="acceptance"),
        storage=hist.storage.Weight(),
    )
    rng = np.random.default_rng(1)
    shape = h.values(flow=True).shape
    # gen bins of very different size, as for steeply falling spectra
    size = 10 ** rng.uniform(0, 4, size=(1, *shape[1:]))
    h.values(flow=True)[...] = rng.uniform(0.1, 1, size=shape) * size
    h.variances(flow=True)[...] = h.values(flow=True)
    return h


def reco_logk(response, scale_norm, nominal_name="nominal"):
    dg = FakeDatagroups(response, False, nominal_name)
    rabbit_helpers.add_noi_unfolding_variations(
        dg, "W", False, GEN, scale_norm=scale_norm
    )
    hvar = dg.syst["preOpMap"]["Wplusmunu"](response, **dg.syst["preOpArgs"])
    # the overflow in |eta| is not a gen bin with a parameter
    var = hvar.project("pt", *GEN).values(flow=True)
    nom = response.project("pt").values()
    return dg, dg.syst["scale"] * np.log(var / nom[:, None, None])


def test_reco_variation_is_linear_in_the_signal_fraction(response):
    unit = 0.01
    dg, logk = reco_logk(response, unit)
    scalemap = rabbit_helpers.get_scalemap(dg, GEN, "postfsr").values(flow=True)
    acc = response[{"acceptance": True}].values(flow=True)
    fraction = acc / response.project("pt").values()[:, None, None]
    n_eta = scalemap.shape[1]
    np.testing.assert_allclose(
        logk[:, :, :n_eta][:, :, :2],
        (unit * scalemap * fraction[:, :, :n_eta])[:, :, :2],
        rtol=1e-3,
    )


def test_unit_is_only_a_choice_of_coordinates(response):
    _, small = reco_logk(response, 0.01)
    _, large = reco_logk(response, 1.0)
    np.testing.assert_allclose(large, 100 * small, rtol=1e-6, atol=1e-9)


def test_masked_channel_moves_by_the_same_relative_change(response):
    unit = 0.01
    dg = FakeDatagroups(response, True, "postfsr")
    rabbit_helpers.add_noi_unfolding_variations(dg, "W", False, GEN, scale_norm=unit)
    hgen = response[{"acceptance": True}].project(*GEN)
    hvar = dg.syst["action"](hgen, hgen, **dg.syst["actionArgs"])
    var = hvar.project(*GEN, *[f"_{n}" for n in GEN]).values(flow=True)
    nom = hgen.values(flow=True)
    logk = dg.syst["scale"] * np.log(var[:, :2] / nom[:, :2, None, None])
    scalemap = rabbit_helpers.get_scalemap(dg, GEN, "postfsr").values(flow=True)
    for i, j in np.ndindex(nom.shape[0], 2):
        expected = np.zeros(logk.shape[2:])
        expected[i, j] = unit * scalemap[i, j]
        np.testing.assert_allclose(
            logk[i, j][:, :2], expected[:, :2], rtol=1e-3, atol=1e-9
        )


def test_fail_channel_uses_its_own_response(response):
    dg, _ = reco_logk(response, 0.01, nominal_name="failHLT")
    assert dg.syst["histname"] == "failHLT_postfsr_yieldsUnfolding"
    # one scale map for all channels, that of the nominal one
    assert dg.scalemap_source == "nominal_postfsr_yieldsUnfolding"


def test_masked_channel_names():
    assert rabbit_helpers.masked_channel_name("W") == "chW_masked"
    assert rabbit_helpers.masked_channel_name("Z", full=True) == "chZ_full_masked"
    assert rabbit_helpers.masked_channel_name("Z", index=2) == "ch2_masked"
    assert rabbit_helpers.find_masked_channel(["ch0_masked"], "W") == "ch0_masked"
    assert (
        rabbit_helpers.find_masked_channel(["ch0_masked", "chZ_masked"], "Z")
        == "chZ_masked"
    )
    with pytest.raises(ValueError):
        rabbit_helpers.find_masked_channel(["chZ_masked"], "W")
