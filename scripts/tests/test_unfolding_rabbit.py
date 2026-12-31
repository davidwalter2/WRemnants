"""Exercise simultaneous W and Z unfolding through the setupRabbit CLI."""

import runpy
import sys

import h5py
import hist
import numpy as np
import pytest

from wremnants.production.muon_efficiencies_insitu import insitu_settings
from wums import ioutils

# Rows are reco bins, columns are gen bins. The Z acceptance differs between
# nominal, failed probes and the Z background in the W channel.
Z_NOMINAL = np.array([[24, 6], [6, 4]])
Z_FAIL = np.array([[1, 4], [3, 2]])
Z_IN_W = np.array([[3, 1], [1, 3], [2, 3], [4, 2]])
W_NOMINAL = np.array([[6, 4], [8, 2], [3, 7], [5, 5]])


def _axis(name):
    return hist.axis.Regular(2, 0, 2, name=name, flow=False)


def _write_input(path, wmass):
    script = "mw_with_mu_eta_pt" if wmass else "mz_dilepton"
    gen_axis = "ptGen" if wmass else "ptVGen"
    if wmass:
        grids = {"nominal": (["pt", "charge"], {"Wmunu": W_NOMINAL, "Zmumu": Z_IN_W})}
    else:
        grids = {
            "nominal": (["ptll"], {"Zmumu": Z_NOMINAL}),
            "failIso": (["pt"], {"Zmumu": Z_FAIL}),
        }
    meta = dict(
        command=f"scripts/histmakers/{script}.py",
        args=dict(
            era="2016PostVFP",
            unfoldingAxes=[gen_axis],
            insituConfig=dict(
                insitu_settings,
                effMC_file="toy",
                effMC_sha256="toy",
                sf_file=None,
                sf_sha256=None,
            ),
        ),
    )
    outputs = {"SingleMuon": {}}
    for base, (reco, responses) in grids.items():
        axes = [_axis(name) for name in reco]
        data = hist.Hist(*axes, storage=hist.storage.Weight(), metadata={})
        data.values()[...] = data.variances()[...] = 100
        outputs["SingleMuon"][base] = ioutils.H5PickleProxy(data)
        for proc, counts in responses.items():
            gen = _axis("ptGen" if proc == "Wmunu" else "ptVGen")
            response = hist.Hist(
                *axes,
                gen,
                hist.axis.Boolean(name="acceptance"),
                storage=hist.storage.Weight(),
                metadata={},
            )
            response.values()[..., 1] = counts.reshape(response.shape[:-1])
            response.variances()[...] = response.values()
            output = outputs.setdefault(proc, {})
            output[base] = ioutils.H5PickleProxy(response.project(*reco))
            name = f"{base}_prefsr_yieldsUnfolding"
            output[name] = ioutils.H5PickleProxy(response)
            output[name + "_theory_weight"] = ioutils.H5PickleProxy(response.copy())
            if base == "nominal" and gen.name == gen_axis:
                truth = hist.Hist(gen, storage=hist.storage.Weight(), metadata={})
                truth.values()[...] = truth.variances()[...] = 100
                output["prefsr"] = ioutils.H5PickleProxy(truth)

    with h5py.File(path, "w") as f:
        ioutils.pickle_dump_h5py("meta_info", meta, f)
        for proc, output in outputs.items():
            data = proc == "SingleMuon"
            info = dict(
                dataset=dict(name=proc, is_data=data, xsec=1),
                output=output,
                weight_sum=1000,
            )
            if data:
                info["lumi"] = 1.0
            ioutils.pickle_dump_h5py(proc, info, f)


@pytest.mark.parametrize("trim_reco", [False, True])
def test_simultaneous_unfolding(tmp_path, monkeypatch, trim_reco):
    z, w = tmp_path / "z.hdf5", tmp_path / "w.hdf5"
    _write_input(z, wmass=False)
    _write_input(w, wmass=True)
    argv = [
        "setupRabbit.py",
        "-i",
        str(z),
        str(z),
        str(w),
        "--baseName",
        "nominal",
        "failIso",
        "nominal",
        "--fitvar",
        "ptll",
        "pt",
        "pt-charge",
        "--analysisMode",
        "unfolding",
        "--poiAsNoi",
        "--doStatOnly",
        "--unfoldSimultaneousWandZ",
        "--correlateSignalMCstat",
        "--muonInsituEfficiency",
        "--fakeEstimation",
        "none",
        "--excludeProcGroups",
        "Fake",
        "--massVariation",
        "0",
        "--realData",
        "-o",
        str(tmp_path / "out"),
    ]
    if trim_reco:
        argv.extend(["--axlim", "ptll", "0", "1"])
    monkeypatch.setattr(sys, "argv", argv)
    result = runpy.run_module("scripts.rabbit.setupRabbit", run_name="__main__")
    writer = result["writer"]

    assert set(writer.channels) == {"ch0", "ch1", "ch2", "chZ_masked", "chW_masked"}
    for masked, proc, responses in [
        ("chZ_masked", "Zmumu", {"ch0": Z_NOMINAL, "ch1": Z_FAIL, "ch2": Z_IN_W}),
        ("chW_masked", "Wmunu", {"ch2": W_NOMINAL}),
    ]:
        assert writer.channels[masked]["masked"]
        sources = writer.dict_beta_variations[masked]
        assert sources.keys() == responses.keys()

        # Each gen bin gets one shared parameter. Only the nominal response
        # sets the scale, even for the fail category and the Z background.
        nominal = Z_NOMINAL if proc == "Zmumu" else W_NOMINAL
        scale = nominal.sum(axis=0).mean() / nominal.sum(axis=0)
        logk = writer.dict_logkavg[masked][proc]
        params = sorted(logk)
        assert len(params) == 2
        np.testing.assert_allclose(
            np.column_stack([logk[p] for p in params]), np.diag(scale), rtol=5e-6
        )

        total_variance = writer.dict_sumw2[masked][proc].copy()
        for channel, counts in responses.items():
            if trim_reco and channel == "ch0":
                counts = counts[:1]
            logk = writer.dict_logkavg[channel][proc]
            assert sorted(logk) == params
            fractions = counts / counts.sum(axis=1, keepdims=True)
            np.testing.assert_allclose(
                np.column_stack([logk[p] for p in params]), fractions * scale, rtol=5e-6
            )

            # Unit-weight events, scaled by xsec / weight_sum in the masked channel.
            beta = sources[channel][proc]
            expected = counts.T / np.sqrt(counts.sum(axis=1)) / 1000
            np.testing.assert_allclose(beta, expected)
            total_variance += (beta**2).sum(axis=1)
        np.testing.assert_allclose(total_variance, 100 / 1000**2)
