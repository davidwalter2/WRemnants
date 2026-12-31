"""Diagnose low-mass DY scale impacts in the post-veto inflated-MC fits.

Run on a compute node in the study's WRemnants environment. Read hlogk in
blocks and keep only the 198 DY columns. The ABCD control counts here use
the already-symmetrized Rabbit inputs. They are a diagnostic and do not
replace a check of the raw histograms before smoothing.

The SR fit uses Fisher information F = J.T D J + P, P the diagonal prior
precision and D the inverse of the expected event count plus BB-lite variance.
The mass covariance row c is available from Rabbit's global impacts for unit
priors and from the mass variance for the unconstrained mass. For a constrained
DY nuisance j, (F c)_j = 0 implies c_j = -sum_b (J c)_b D_b J_bj. We split
J_bj by process, retaining the profiled mass sensitivity and all correlations.
This is an exact signed decomposition at the SR best fit. It is not a refit
with templates removed. ABCD uses observed curvature, so we quote its saved
impacts directly and use its input tensors for the control-region check.
"""
import argparse
import csv
import json
from pathlib import Path

import h5py
import hdf5plugin  # noqa: F401
import numpy as np
from rabbit import io_tools
from wums import ioutils

POI = "massShiftW100MeV"
GROUP = "QCDscaleZmumuLowMassMiNNLO"
SHAPE = (48, 32, 2)
N = int(np.prod(SHAPE))
REGIONS = ("iso_low", "iso_mid", "SR", "anti_low", "anti_mid", "anti_high")
CONTROLS = [0, 1, 3, 4, 5]
PROCS = ["Fake", "PhotonInduced", "Quarkonia", "TopVV", "W", "Z"]


def small(f, key):
    return f[key][...].reshape(f[key].attrs["original_shape"])


def locate(flat):
    i, j, q = np.unravel_index(int(flat), SHAPE)
    return dict(eta_lo=round(float(i) / 10 - 2.4, 1), pt_lo_GeV=int(26 + j), charge=int(2*q-1))


def read_fit(base, region, systs, indices):
    with h5py.File(base / "fits" / f"post_{region}_inflated/fitresults.hdf5") as f:
        res, meta = io_tools.get_fitresult(f, meta=True)
        opts = meta["meta_info"]["args"]
        imp, labels = io_tools.read_impacts_poi(res, POI, impact_type="global", add_total=False)
        grouped, groups = io_tools.read_impacts_poi(res, POI, grouped=True, impact_type="global", add_total=False)
        assert np.array_equal(labels[-len(systs):], systs)
        values = imp[-len(systs):][indices] * 100.0
        np.testing.assert_allclose(np.linalg.norm(values), grouped[list(groups).index(GROUP)] * 100)
        if region == "abcd":
            return values, None
        assert opts["covMode"] == "fisher" and opts["mcStatDebias"] == "none"
        assert not any(opts[k] for k in ("chisqFit", "covarianceFit", "noBinByBinStat",
                                         "binByBinStatDynamic", "minBBKstat", "paramModel"))
        assert opts["binByBinStatMode"] == "lite" and opts["binByBinStatType"] == "automatic"
        parms = res["parms"].get()
        assert np.array_equal(labels, systs) and np.array_equal(parms.axes["parms"], systs)
        c = imp.copy()
        c[0] = parms.variances()[0]
        return values, np.column_stack((parms.values(), c))


def constraints(base, region, names):
    tag = f"post_{region}_inflated"
    with h5py.File(base / "fits" / tag / "fitresults.hdf5") as f:
        result = io_tools.get_fitresult(f)
        labels, pulls, errors = io_tools.get_pulls_and_constraints(result)
        index = {name: i for i, name in enumerate(labels)}
        order = [index[name] for name in names]
        return pulls[order], errors[order]


def read_input(base, region):
    axis = "eta_pt_charge" + ("_relIso_mt" if region == "abcd" else "")
    path = base / "inputs" / f"WMass_{axis}_post_{region}_inflated/WMass.hdf5"
    with h5py.File(path) as f:
        meta = ioutils.pickle_load_h5py(f["meta"])
        assert meta["symmetric_tensor"] and meta["systematic_type"] == "log_normal"
        axes = meta["channel_info"]["ch0"]["axes"]
        assert "_".join(a.name for a in axes) == axis
        np.testing.assert_allclose(axes[0].edges, np.arange(-24, 25)/10, atol=1e-12)
        np.testing.assert_allclose(axes[1].edges, np.arange(26, 59))
        np.testing.assert_allclose(axes[2].centers, [-1, 1])
        if region == "abcd":
            np.testing.assert_allclose(axes[3].edges, [0, 0.15, np.inf])
            np.testing.assert_allclose(axes[4].edges, [0, 20, 40, np.inf])
        assert list(f["hprocs"].asstr()[...]) == PROCS
        systs = f["hsysts"].asstr()[...]
        prior = f["hconstraintweights"][...]
        assert systs[0] == POI and prior[0] == 0 and np.all(prior[1:] == 1)
        group_id = list(f["hsystgroups"].asstr()[...]).index(GROUP)
        indices = np.sort(f["hsystgroupidxs"][group_id])
        indices = indices[np.argsort(systs[indices])]
        assert len(indices) == 198
        imp, theta_c = read_fit(base, region, systs, indices)
        print(f"Reading {region} hlogk", flush=True)
        data = small(f, "hdata_obs")
        nom = small(f, "hnorm")
        nbin, nproc = nom.shape
        slopes = np.empty((nbin, 2, len(indices)))
        products = np.empty((nbin, nproc, 2)) if region == "sr" else None
        ds = f["hlogk"]
        assert list(ds.attrs["original_shape"]) == [nbin, nproc, len(systs)]
        stride = nproc * len(systs)
        for lo in range(0, nbin, 192):
            hi = min(lo + 192, nbin)
            block = ds[lo*stride:hi*stride].reshape(hi-lo, nproc, -1)
            dy = np.take(block, indices, axis=2)
            assert np.isfinite(dy).all() and not np.any(dy[:, 1:-1, :])
            slopes[lo:hi] = dy[:, [0, -1], :]
            if region == "sr":
                products[lo:hi] = block @ theta_c

        if region == "abcd":
            assert not np.any(slopes[:, 0])
            return systs[indices], imp, nom.reshape(N, 6, -1), data.reshape(N, 6), slopes[:, 1].reshape(N, 6, -1)

        # See Fitter._mcstat_bb_noise_scales and _gauss_newton_surrogate.
        post = nom * np.exp(products[:, :, 0])
        active = small(f, "hsumw2") > 0
        scale = (active * post).sum(1) / (active * small(f, "hsumw")).sum(1)
        variance = post.sum(1) + scale**2 * small(f, "hsumw2").sum(1)
        response = -100 * (products[:, :, 1] * post).sum(1) / variance
        parts = response[:, None, None] * post[:, [0, -1], None] * slopes
        return systs[indices], imp, nom, data, slopes, parts


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--base", type=Path, default=Path("/ceph/submit/data/user/d/david_w/WMassAnalysis/261216_lowMassVetoFits"))
    parser.add_argument("--outdir", type=Path, required=True)
    args = parser.parse_args()
    args.outdir.mkdir(parents=True, exist_ok=True)
    names, imp, nom, data, slopes, parts = read_input(args.base, "sr")
    names6, imp6, nom6, data6, z6 = read_input(args.base, "abcd")
    assert np.array_equal(names, names6) and np.array_equal(data, data6[:, 2])
    np.testing.assert_allclose(nom[:, 1:], nom6[:, 2, 1:], atol=1e-8)
    z_diff = float(np.max(np.abs(z6[:, 2] - slopes[:, 1])))
    fake, z = parts.sum(axis=0)
    closure = float(np.max(np.abs(imp - fake - z)))
    print(f"max SR Fisher closure error {closure:g} MeV, max SR Z logk difference {z_diff:g}", flush=True)
    np.testing.assert_allclose(imp, fake + z, atol=1e-6)
    residual = data6 - nom6[:, :, 1:].sum(2)
    bad = (residual[:, CONTROLS] <= 0).any(axis=1)
    # Flag the entire pT curve of any nonpositive cell, since smoothing can
    # propagate its effect across a fixed eta and charge slice.
    curve = np.broadcast_to(bad.reshape(SHAPE).any(axis=1, keepdims=True), SHAPE).reshape(N)
    order = np.argsort(-np.abs(imp))
    delta = nom[:, [0, -1], None] * slopes
    sr_pull, sr_error = constraints(args.base, "sr", names)
    abcd_pull, abcd_error = constraints(args.base, "abcd", names)
    total = parts.sum(axis=1)
    by_slice = total.reshape(*SHAPE, len(imp)).sum(axis=1)
    shifted = {}
    changes = {}
    for sign in (1, -1):
        shifted[sign] = residual[:, :, None] - nom6[:, :, -1, None] * np.expm1(sign * z6)
        changes[sign] = (shifted[sign][:, CONTROLS, :] <= 0) != (residual[:, CONTROLS, None] <= 0)
    rows = []
    for j in order:
        k = np.abs(delta[:, 0, j]).argmax()
        rows.append(dict(
            nuisance=names[j], sr_MeV=imp[j], sr_Fake_MeV=fake[j], sr_Z_MeV=z[j], abcd_MeV=imp6[j],
            sr_Fake_bad_curves_MeV=parts[curve, 0, j].sum(),
            sr_Fake_bad_bins_MeV=parts[bad, 0, j].sum(),
            sr_Fake_max_abs_bin_MeV=np.abs(parts[:, 0, j]).max(),
            sr_Z_max_abs_bin_MeV=np.abs(parts[:, 1, j]).max(),
            sr_total_max_abs_bin_MeV=np.abs(total[:, j]).max(),
            sr_total_max_abs_eta_charge_slice_MeV=np.abs(by_slice[:, :, j]).max(),
            sr_pull=sr_pull[j], sr_constraint=sr_error[j],
            abcd_pull=abcd_pull[j], abcd_constraint=abcd_error[j],
            sr_Fake_max_abs_events_per_sigma=np.abs(delta[:, 0, j]).max(),
            sr_Z_max_abs_events_per_sigma=np.abs(delta[:, 1, j]).max(),
            sr_Fake_max_abs_logk=np.abs(slopes[:, 0, j]).max(),
            sr_Z_max_abs_logk=np.abs(slopes[:, 1, j]).max(),
            control_sign_changes_up=int(changes[1][:, :, j].sum()),
            control_sign_changes_down=int(changes[-1][:, :, j].sum()),
            **{"max_Fake_" + field: val for field, val in locate(k).items()},
        ))
    with (args.outdir / "dy_tensor.csv").open("w", newline="") as stream:
        writer = csv.DictWriter(stream, fieldnames=rows[0])
        writer.writeheader()
        writer.writerows(rows)

    cells = []
    for i, cr in np.argwhere(residual[:, CONTROLS] <= 0):
        r = CONTROLS[cr]
        cells.append(dict(**locate(i), region=REGIONS[r], observed=data6[i, r],
                          subtracted=residual[i, r],
                          min_shifted=min(h[i, r, :].min() for h in shifted.values()),
                          max_shifted=max(h[i, r, :].max() for h in shifted.values())))
    summary = dict(
        nuisance_count=len(names), max_closure_error_MeV=closure,
        max_Z_logk_difference_SR_and_ABCD=z_diff,
        sr_group_MeV=np.linalg.norm(imp), abcd_group_MeV=np.linalg.norm(imp6),
        sr_largest_bin_norm_MeV=np.linalg.norm(total, axis=-1).max(),
        sr_Fake_norm_MeV=np.linalg.norm(fake), sr_Z_norm_MeV=np.linalg.norm(z),
        twice_Fake_dot_Z_MeV2=2 * fake @ z,
        sr_Fake_norm_nonpositive_bins_MeV=np.linalg.norm(parts[bad, 0].sum(0)),
        sr_Fake_norm_nonpositive_eta_charge_curves_MeV=np.linalg.norm(parts[curve, 0].sum(0)),
        sr_Fake_norm_remaining_curves_MeV=np.linalg.norm(parts[~curve, 0].sum(0)),
        nonpositive_nominal_control_bins=cells,
        symmetrized_control_sign_changes=sum(int(x.sum()) for x in changes.values()),
        highest_impacts=rows[:6],
    )
    text = json.dumps(summary, indent=2, allow_nan=False)
    print(text)
    (args.outdir / "dy_tensor.json").write_text(text + "\n")


if __name__ == "__main__":
    main()
