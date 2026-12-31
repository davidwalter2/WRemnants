"""Check projected shape exports against their fits without loading covariance."""

import argparse
import json

import h5py
import numpy as np

from rabbit import io_tools


def audit(fitfile, shapefile):
    expected = [
        f"Select relIso:{iso},mt:{mt},eta:sum{suffix}"
        for iso in range(2) for mt in range(3)
        for suffix in ("", ",charge:sum")
    ]
    required = ["hist_data_obs", "hist_nobs", "hist_prefit_inclusive", "hist_prefit",
                "hist_postfit_inclusive", "hist_postfit"]
    with h5py.File(fitfile, "r") as f, h5py.File(shapefile, "r") as g:
        original, shapes = io_tools.get_fitresult(f), io_tools.get_fitresult(g)
        p, q = original["parms"].get(), shapes["parms"].get()
        assert p.axes == q.axes
        assert np.array_equal(p.values(), q.values())
        assert np.array_equal(p.variances(), q.variances())
        mappings = shapes["mappings"]
        assert sorted(mappings) == sorted(expected)
        rows, data_arrays = {}, {}
        for key in expected:
            channel = mappings[key]["channels"]["ch0"]
            assert set(required).issubset(channel)
            hists = {name: channel[name].get() for name in required}
            for name, h in hists.items():
                assert np.isfinite(h.values(flow=True)).all(), (key, name)
                if h.variances() is not None:
                    assert np.isfinite(h.variances(flow=True)).all(), (key, name)
                    assert (h.variances(flow=True) >= 0).all(), (key, name)
            assert np.array_equal(hists["hist_data_obs"].values(), hists["hist_nobs"].values())
            data_arrays[key] = hists["hist_data_obs"].values().copy()
            for stage in ("prefit", "postfit"):
                inclusive = hists[f"hist_{stage}_inclusive"]
                per_process = hists[f"hist_{stage}"].project(*inclusive.axes.name)
                assert np.allclose(inclusive.values(), per_process.values(), rtol=1e-12, atol=1e-8), key
                if not key.endswith(",charge:sum"):
                    summed = mappings[key + ",charge:sum"]["channels"]["ch0"][f"hist_{stage}_inclusive"].get()
                    assert np.allclose(summed.values(), inclusive.project("pt").values(), rtol=1e-12, atol=1e-8), key
            rows[key] = {name: float(h.values().sum()) for name, h in hists.items()}
        return {"fit": fitfile, "shapes": shapefile, "parameters_identical": True,
                "mapping_count": len(expected), "all_required_histograms_finite": True,
                "per_process_sums_match_inclusive": True, "charge_projections_match": True,
                "mapping_yields": rows}, data_arrays


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--with-fit", required=True)
    parser.add_argument("--with-shapes", required=True)
    parser.add_argument("--without-fit", required=True)
    parser.add_argument("--without-shapes", required=True)
    args = parser.parse_args()
    with_result, with_data = audit(args.with_fit, args.with_shapes)
    without_result, without_data = audit(args.without_fit, args.without_shapes)
    assert with_data.keys() == without_data.keys()
    assert all(np.array_equal(with_data[k], without_data[k]) for k in with_data)
    print(json.dumps({"with_DY2to10": with_result, "without_DY2to10": without_result,
                      "data_identical_between_samples": True}, indent=2))


if __name__ == "__main__":
    main()
