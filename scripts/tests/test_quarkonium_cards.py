"""Small response fixtures exercise the real masked card writers and result checks."""

import json

import h5py
import numpy as np
import pytest

from scripts.studies.quarkonia import export_upsilon_covariance as export
from scripts.studies.quarkonia import setup_jpsi_rabbit as jpsi
from scripts.studies.quarkonia import setup_upsilon_masked_rabbit as upsilon
from scripts.studies.quarkonia.masked_quarkonia import (
    RAW_DY_SCALES,
    detector_variations,
)


def _templates(src, processes, ul, n):
    src.attrs.update(
        helicity_order=json.dumps(["UL", "A0", "A1", "A2"]),
        processes=json.dumps(processes),
        luminosity_pb_inverse=10.0,
        n_costheta_bins=1,
        n_phi_bins=1,
    )
    src["gen_pt_edges"] = [20.0, np.inf]
    src["gen_absy_edges"] = [0.0, 1.2]
    src["data"] = np.arange(100.0, 100.0 + n)
    src["reference_ul_pb"] = ul
    response = np.broadcast_to(
        np.array([1.0, 0.3, -0.2, 0.1])[:, None], (*ul.shape, 4, n)
    ).copy()
    response[..., 2, 0] = 0.4
    src["response_per_pb"] = response
    nominal = np.full((len(processes), n), 0.2)
    nominal[: ul.shape[0]] = ul * 1.2
    src["nominal_pb"] = nominal
    src["sumw2_pb2"] = nominal * 0.01
    return response


def test_jpsi_build(tmp_path):
    edges = [2.90, 2.94, 2.98, 3.04, 3.15, 3.22, 3.26, 3.30]
    with h5py.File(tmp_path / "jpsi_response.hdf5", "w") as src:
        _templates(src, ["JPsi", "JPsiFeedIn", "DY2to10"], np.array([[2.0]]), 7)
        src["det_pt_edges"] = src["gen_pt_edges"]
        src["det_absy_edges"] = src["gen_absy_edges"]
        src["det_mass_edges"] = edges
        dy = src.create_group("detector_systematics_pb/DY2to10")
        for key in RAW_DY_SCALES | {"DYpdfNNPDF31_1Up"}:
            dy[key] = np.arange(7) * 0.01
    with pytest.warns(UserWarning, match="raw DY"):
        jpsi.build(tmp_path)
    with h5py.File(tmp_path / "jpsi_masked.hdf5") as card:
        np.testing.assert_equal(card["hdata_obs"][:], np.arange(101, 106))
        np.testing.assert_equal(card["jpsi/det_mass_edges"][:], edges[1:-1])
        assert card["hmeasured_response"].attrs["exposure_parameter"] == "lumi"
        assert len(card["hnoiidxs"]) == 4
        jp = list(card["hprocs"].asstr()[:]).index("JPsi")
        h1 = list(card["hsysts"].asstr()[:]).index(card["jpsi/names"].asstr()[2])
        norm = upsilon.array_from_card(card, "hnorm")
        shifts = upsilon.array_from_card(card, "hlogk")
        np.testing.assert_allclose(norm[-4:, jp], [2, 4 / 3, 0, 0])
        np.testing.assert_allclose(shifts[:, jp, 0, h1], [-4.0] * 5 + [0, 0, 2, 0])
        assert "DYpdfNNPDF31_1" in card["hsysts"].asstr()[:]
    with pytest.raises(ValueError, match="subset"):
        jpsi.build(tmp_path, slope_axes="angle")


def test_systematic_endpoints(tmp_path):
    with h5py.File(tmp_path / "inputs.hdf5", "w") as src:
        src["data"] = [10.0]
        members = src.create_group("detector_systematics_pb/DY2to10")
        members["DYpdfNNPDF31_1Up"] = [1.0]

        def variations():
            return list(detector_variations(src, ["DY2to10"], {}, omitted_scales=[]))

        ((_, _, _, up, down),) = variations()
        np.testing.assert_equal(up, -down)
        members["testUp"] = [1.0]
        with pytest.raises(ValueError, match="both endpoints"):
            variations()
        members["testDown"] = [-2.0]
        members["DYscaleMuR2MuF2"] = [0.0]
        with pytest.raises(ValueError, match="Unused"):
            variations()


@pytest.mark.parametrize("symmetric", [True, False])
def test_upsilon_build(tmp_path, symmetric):
    processes = (
        upsilon.PROCESSES
        if symmetric
        else (*upsilon.PROCESSES, *upsilon.BACKGROUND_NORMS)
    )
    down = -0.1 if symmetric else -0.05
    with h5py.File(tmp_path / "barrel_response.hdf5", "w") as src:
        response = _templates(src, processes, np.array([[2.0], [3.0], [4.0]]), 6)
        src.attrs.update(map_sha256="toy", phi_origin_rad=0.0)
        src["detector_cells"] = [[1, 0, 0, 0, 0, 0], [2, 0, 0, 0, 0, 0]]
        src["detector_cell_offsets"] = [0, 2, 6]
        for side, weight in (("Up", 0.1), ("Down", down)):
            key = "ecalL1Prefire" + side
            src["signal_response_systematics_per_pb/" + key] = response * weight
            for i, state in enumerate(upsilon.STATES):
                src[f"detector_systematics_pb/{state}/{key}"] = (
                    src["nominal_pb"][i] * weight
                )
    upsilon.build(tmp_path)
    with h5py.File(tmp_path / "upsilon_masked.hdf5") as card:
        assert len(card["hnoiidxs"]) == 12
        np.testing.assert_equal(card["hdata_obs"][:], np.arange(100, 106))
        mr = card["hmeasured_response/Y1S"]
        assert list(mr["shape"].asstr()[:]) == ["CMS_prefire_ecal"]
        d = mr["derivatives"][:]
        np.testing.assert_allclose(d[:, :, 0] + d[:, :, 1], response[0, 0].T * 2)
        np.testing.assert_allclose(
            -d[:, :, 0] + d[:, :, 1], response[0, 0].T * down * 20
        )
    with h5py.File(tmp_path / "barrel_response.hdf5", "a") as src:
        src["detector_cell_offsets"][1] = 7
    with pytest.raises(ValueError, match="offsets"):
        upsilon.build(tmp_path)


def test_mc_stat_without_variance():
    ref = np.array([[2.0, 0.0], [2.0, 1.0]])
    shifted = ref + 1.0
    k, beta, profiled = upsilon.profile_detector_mc_stat(
        np.array([7.0, 7.0]), ref, shifted, np.array([[0.0, 0.0], [0.25, 0.0]])
    )
    np.testing.assert_allclose(k, [0, 16])
    assert beta[0] == 1 and beta[1] > 1
    np.testing.assert_equal(profiled[:, 1], shifted[:, 1])
    assert 3 * (1 - 7 / profiled[1].sum()) + 16 * (1 - 1 / beta[1]) == pytest.approx(0)


def test_covariance_propagation(tmp_path):
    h = np.arange(1.0, 17.0).reshape(2, 1, 2, 4)
    cov = np.eye(h.size) + 0.2
    eps = 1.0e-5

    def evaluate(dx):
        return export.ratios(h + dx.reshape(h.shape)).ravel()

    jac = np.column_stack(
        [(evaluate(dx) - evaluate(-dx)) / (2 * eps) for dx in np.eye(h.size) * eps]
    )
    np.testing.assert_allclose(
        export.coefficient_covariance(h, cov), jac @ cov @ jac.T, atol=1e-8
    )
    h.flat[0] = 0
    with pytest.raises(ValueError, match="nonzero"):
        export.coefficient_covariance(h, cov)
    path = tmp_path / "fit.hdf5"
    with h5py.File(path, "w") as f:
        f.create_group("results_asimov")
    with pytest.raises(ValueError, match="observed"):
        export.read_result(path, False)


def test_continuum_assembly(tmp_path):
    base = tmp_path / "base.hdf5"
    continuum = tmp_path / "dy.hdf5"
    destination = tmp_path / "barrel_response.hdf5"
    n = 6
    with h5py.File(base, "w") as src, h5py.File(continuum, "w") as dy:
        _templates(src, upsilon.PROCESSES, np.ones((3, 1)), n)
        src.attrs["map_sha256"] = dy.attrs["map_sha256"] = "toy"
        src["gen_moment_estimates_pb"] = np.zeros((3, 1, 4))
        src.create_group("detector_systematics_pb")
        dy.attrs["dy_phase_space"] = "8-12 GeV"
        dy["dy_gen_mass_edges_GeV"] = [8.0, 12.0]
        for key in ("gen_pt_edges", "gen_absy_edges"):
            dy[key] = src[key][:]
        dy["reference_helicity_pb"] = [[1.0, 0.1, 0.2, 0.3]]
        # A transposition with identical size must not silently reorder truth bins.
        dy["response_per_pb"] = np.zeros((1, n, 4))
        for name, frac in (("DY", 0.75), ("DYFeedIn", 0.25)):
            dy["measured_pb/" + name] = np.full(n, 0.4 * frac)
            dy["sumw2_pb2/" + name] = np.full(n, 0.004 * frac)
            dy.create_group("detector_systematics_pb/" + name)
    with pytest.raises(ValueError, match="continuum response"):
        upsilon.assemble_dy_response(destination, base, continuum)
    assert not destination.exists()
    with h5py.File(continuum, "a") as dy:
        del dy["response_per_pb"]
        dy["response_per_pb"] = np.arange(4 * n).reshape(1, 4, n)
    upsilon.assemble_dy_response(destination, base, continuum)
    with h5py.File(destination) as result:
        assert json.loads(result.attrs["unfolded_states"])[-1] == "DY"
        np.testing.assert_allclose(result["nominal_pb"][3:5, 0], [0.3, 0.1])
        np.testing.assert_allclose(result["sumw2_pb2"][3:5, 0], [0.003, 0.001])
        np.testing.assert_array_equal(
            result["response_per_pb"][3, 0, 1], np.arange(n, 2 * n)
        )
        np.testing.assert_allclose(
            result["reference_helicity_pb"][3, 0], [1.0, 0.1, 0.2, 0.3]
        )
