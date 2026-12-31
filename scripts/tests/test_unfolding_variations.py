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


def test_empty_gen_flow_is_finite(response):
    response.view(flow=True)[:, 0, :, :].value[...] = 0
    dg, logk = reco_logk(response, 0.01)
    assert np.isfinite(logk).all()
    np.testing.assert_array_equal(logk[:, 0, :], 0.0)


def test_fitresult_map_on_masked_channel(response, monkeypatch):
    import rabbit.io_tools

    hgen = response[{"acceptance": True}].project(*GEN)
    fit = hgen.copy()
    fit.variances(flow=True)[...] = (0.2 * fit.values(flow=True)) ** 2
    channels = {
        "ch0_masked": {},
        "ch1_masked": {"hist_postfit_inclusive": SimpleNamespace(get=lambda: fit)},
    }
    monkeypatch.setattr(
        rabbit.io_tools,
        "get_fitresult",
        lambda *args, **kwargs: ({"mappings": {"Select": {"channels": channels}}}, {}),
    )
    dg = FakeDatagroups(response, True, "postfsr")
    rabbit_helpers.add_noi_unfolding_variations(dg, "W", False, GEN, fitresult="fit")
    hvar = dg.syst["action"](hgen, hgen, **dg.syst["actionArgs"])
    assert fit.axes.name == tuple(GEN)
    assert set(hvar.axes.name) == {"ptGen", "absEtaGen", "_ptGen", "_absEtaGen"}
    values = hvar.project(*GEN, "_ptGen", "_absEtaGen").values().reshape(4, 4)
    change = (values / hgen.values().reshape(4, 1) - 1) * dg.syst["scale"]
    np.testing.assert_allclose(change, 0.2 * np.eye(4), atol=1e-9)


def test_response_must_match_the_scale_map_binning(response):
    dg, _ = reco_logk(response, 0.01)
    wrong = hist.Hist(
        response.axes["pt"],
        hist.axis.Regular(2, 0, 20, name="ptGen"),
        response.axes["absEtaGen"],
        response.axes["acceptance"],
        storage=hist.storage.Weight(),
    )
    with pytest.raises(ValueError, match="binning for ptGen"):
        dg.syst["preOpMap"]["Wplusmunu"](wrong, **dg.syst["preOpArgs"])


def test_simultaneous_inputs_use_nominal_z(monkeypatch):
    import runpy

    from wremnants.utilities.io_tools import base_io

    resolve = runpy.run_module("scripts.rabbit.setupRabbit")["_unfolding_inputs"]
    inputs = SimpleNamespace(
        inputFile=["z", "z", "w"],
        baseName=["nominal", "failHLT", "nominal"],
        muonInsituEfficiency=True,
        genAxes=[],
        unfoldingScalemap=["zfit"],
        unfoldSimultaneousWandZ=True,
    )
    meta = {
        "z": dict(command="mz_dilepton.py", args=dict(unfoldingAxes=["ptVGen"])),
        "w": dict(command="mw_with_mu_eta_pt.py", args=dict(unfoldingAxes=["ptGen"])),
    }
    monkeypatch.setattr(base_io, "get_metadata", meta.get)
    names, axes, maps, sources = resolve(inputs)
    assert names == [
        ("chZ_masked", "chZ_full_masked"),
        None,
        ("chW_masked", "chW_full_masked"),
    ]
    assert axes == [["ptVGen"], ["ptVGen"], ["ptGen"]]
    assert maps == ["zfit", "zfit", None]
    assert sources == [0, 0, 2]
    meta["z"]["args"]["pt"] = [39, 26, 65]
    meta["w"]["args"].update(pt=[30, 26, 56], unfoldingAxesZ=["ptVGen", "helicitySig"])
    with pytest.raises(ValueError, match="unfoldingAxesZ"):
        resolve(inputs)
    meta["w"]["args"]["unfoldingAxesZ"] = ["ptVGen"]
    with pytest.raises(ValueError, match="unfoldingPtZ 26 65"):
        resolve(inputs)
    meta["w"]["args"]["unfoldingPtZ"] = [26, 65]
    assert resolve(inputs)[3] == [0, 0, 2]
    meta["z"]["args"]["eta"] = [48, -2.4, 2.4]
    meta["w"]["args"]["eta"] = [42, -2.1, 2.1]
    with pytest.raises(ValueError, match="--eta"):
        resolve(inputs)
    meta["w"]["args"]["eta"] = [24, -2.4, 2.4]
    meta["z"]["args"]["mll"] = [70, 110]
    with pytest.raises(ValueError, match="--mll"):
        resolve(inputs)
    meta["z"]["args"]["mll"] = [60, 120]
    assert resolve(inputs)[3] == [0, 0, 2]
    inputs.unfoldingScalemap.append("otherfit")
    with pytest.raises(ValueError, match="same --genAxes"):
        resolve(inputs)
    inputs.baseName[1] = "nominal"
    with pytest.raises(ValueError, match="exactly one nominal Z"):
        resolve(inputs)
    inputs.unfoldSimultaneousWandZ = False
    names = resolve(inputs)[0]
    assert [n[0] for n in names] == ["ch0_masked", "ch1_masked", "chW_masked"]


def test_sigmaul_legacy_channel():
    from wremnants.postprocessing.theory_fit_writer import _resolve_sigmaul_channel

    channels = {"ch0_masked": {}}
    result = {"mappings": {"Select": {"channels": channels}}}
    assert _resolve_sigmaul_channel(result, "Select", None) == "ch0_masked"
    with pytest.raises(KeyError):
        _resolve_sigmaul_channel(result, "Select", "chZ_masked")
    channels["chZ_masked"] = {}
    assert _resolve_sigmaul_channel(result, "Select", None) == "chZ_masked"


def test_large_scale_map_keeps_the_masked_slope(response, monkeypatch):
    dg = FakeDatagroups(response, True, "postfsr")
    dg.writer = SimpleNamespace(clip=np.log(10))
    warnings = []
    monkeypatch.setattr(rabbit_helpers.logger, "warning", warnings.append)
    scale = rabbit_helpers.get_scalemap(
        dg, GEN, "postfsr", rename_axes={name: "_" + name for name in GEN}
    )
    scale.values(flow=True)[...] = 1.0
    scale.values()[0, 0] = 1e6
    scale.values()[1, 1] = 1e-2
    rabbit_helpers.add_noi_unfolding_variations(dg, "W", False, GEN, scalemap=scale)
    assert any("--clipSystVariations" in w for w in warnings)
    hgen = response[{"acceptance": True}].project(*GEN)
    hvar = dg.syst["action"](hgen, hgen, **dg.syst["actionArgs"])
    values = hvar.project(*GEN, "_ptGen", "_absEtaGen").values().reshape(4, 4)
    slopes = np.log(np.diag(values) / hgen.values().ravel()) * dg.syst["scale"]
    np.testing.assert_allclose(slopes, scale.values().ravel(), rtol=3e-4)
