"""Test mass-sideband sensitivity and the precision cost of simultaneously unfolding DY.

The fisher stage uses the serialized detector card at its nominal point.
The postfit stage uses the complete observed H covariance in the masked channels.
Both stages write JSON with generator axis order [state, pT, |Y|, component].
"""

import argparse
import json
from pathlib import Path

import h5py
import hdf5plugin  # Registers the filters used to store the Rabbit card
import numpy as np
from scipy.linalg import cho_factor, cho_solve
from diagnose_upsilon_barrel import minimum_angular_density
from export_upsilon_covariance import coefficient_covariance

ROOT = Path(".upsilon_barrel")
MASS_EDGES = np.linspace(8.8, 10.8, 11)


def write_output(outdir, name, info):
    (outdir / name).write_text(json.dumps(info, indent=2, allow_nan=False) + "\n")


def labels(index, shape):
    s, p, y, h = np.unravel_index(index, shape)
    return [("Y1S", "Y2S", "Y3S", "DY")[s], int(p), int(y), ["UL", "0", "1", "2"][h]]


def stats(v):
    v = np.asarray(v)
    return dict(min=float(v.min()), median=float(np.median(v)), max=float(v.max()))


def corrcheck(cov, shape):
    error = np.sqrt(np.diag(cov))
    corr = cov / np.outer(error, error)
    ids = np.arange(len(cov)).reshape(shape)
    dy = ids[-1, 1:].ravel()
    rest = ids[:-1].ravel()
    block = corr[np.ix_(dy, rest)]
    i, j = np.unravel_index(np.abs(block).argmax(), block.shape)
    return dict(
        pair=[labels(dy[i], shape), labels(rest[j], shape)],
        rho=float(block[i, j]),
        median_max_abs_cross_per_DY_POI=float(np.median(np.abs(block).max(axis=1))),
    )


def fit_cov(J, B):
    scales = np.linalg.norm(J, axis=1)
    z = J / scales[:, None]
    jn = z @ B.T
    f = z @ z.T - jn @ cho_solve(cho_factor(np.eye(len(B)) + B @ B.T), jn.T)
    f = (f + f.T) / 2
    return cho_solve(cho_factor(f), np.eye(len(J))) / np.outer(scales, scales)


def fisher(path, outdir):
    with h5py.File(path / "barrel_response.hdf5") as model, h5py.File(
        path / "upsilon_masked.hdf5"
    ) as card:
        nominal = model["nominal_pb"][:]
        names = json.loads(model.attrs["processes"])
        lumi = card["upsilon"].attrs["luminosity_pb_inverse"]
        mu = lumi * nominal.sum(axis=0)
        noise = np.sqrt(mu + lumi**2 * model["sumw2_pb2"][:].sum(axis=0))
        r = model["response_per_pb"][:]
        shape = r.shape[:-1]
        J = lumi * r.reshape(-1, len(mu)) / noise
        # Rows hold the additive average derivative, followed by the asymmetric difference.
        constrained = card["hconstraintweights"][:].astype(bool)
        cnames = card["hsysts"].asstr()[:][constrained].tolist()
        dataset = card["hlogk"]
        layout = tuple(dataset.attrs["original_shape"][1:])
        stride = int(np.prod(layout))
        B = np.zeros((len(cnames), len(mu)))
        for l in range(0, len(mu), 128):
            u = min(l + 128, len(mu))
            tensor = dataset[l * stride : u * stride].reshape(u - l, *layout)
            avg = tensor[:, :, 0, :] if len(layout) == 3 else tensor
            B[:, l:u] = avg.sum(axis=1)[:, constrained].T / noise[l:u]
        B[cnames.index("lumi")] = (
            np.log(card["upsilon"].attrs["luminosity_uncertainty_factor"]) * mu / noise
        )
        ref = card["upsilon/reference_pb"][:]
        mass = np.repeat(
            model["detector_cells"][:, -1].astype(int),
            len(mu) // len(model["detector_cells"]),
        )
        remove = (mass < 2) | (mass >= 9)
        contrib = nominal[names.index("DY")] * lumi
        total = np.bincount(mass, weights=mu)
        dy = np.bincount(mass, weights=contrib)
        cov_full = fit_cov(J, B)
        cov_core = fit_cov(J[:, ~remove], B[:, ~remove])
        dy_outer = float(contrib[remove].sum() / contrib.sum())
        std = lambda x: np.sqrt(np.diag(x)).reshape(shape)
        A_full = std(coefficient_covariance(ref, cov_full))
        A_core = std(coefficient_covariance(ref, cov_core))
        ratio = A_core[-1, 1:] / A_full[-1, 1:]
        info = dict(
            mass_edges_GeV=MASS_EDGES.tolist(),
            mass_expected=total.tolist(),
            mass_DY=dy.tolist(),
            mass_fraction_DY=(dy / total).tolist(),
            outer_selected_DY_fraction=dy_outer,
            sidebands="8.8<=m<9.2 or 10.6<=m<10.8",
            full_nominal_fisher_std=std(cov_full).tolist(),
            core_only_nominal_fisher_std=std(cov_core).tolist(),
            full_nominal_fisher_coefficient_std=A_full.tolist(),
            core_only_nominal_fisher_coefficient_std=A_core.tolist(),
            degradation_core_only_DY_pt_ge_20=[
                stats(x) for x in ratio.transpose(2, 0, 1)
            ],
        )
    write_output(outdir, "exact_sideband_fisher.json", info)


def read(path):
    with h5py.File(path / "barrel_observed.hdf5") as f:
        h = f["helicity_pb"][:]
        cov = f["helicity_covariance_pb2"][:]
        return h, cov, coefficient_covariance(h, cov)


def postfit(path, old, outdir):
    h, cov, acov = read(path)
    prev, old_cov, old_a = read(old)
    shape = h.shape
    if h.shape[0] != 4 or prev.shape != (3, *h.shape[1:]):
        raise ValueError(
            "Different generator dimensions in the three- and four-process fits"
        )
    with h5py.File(path / "barrel_observed.hdf5") as new_file, h5py.File(
        old / "barrel_observed.hdf5"
    ) as old_file:
        for key in ("gen_absy_edges", "gen_pt_edges", "detector_cells", "observed"):
            np.testing.assert_array_equal(new_file[key][:], old_file[key][:])

    def errors(c, s):
        return np.sqrt(np.diag(c)).reshape(s)

    errs = errors(cov, shape)
    aerrs = errors(acov, shape)
    hel_ratio = errs[:3] / errors(old_cov, prev.shape)
    ratio = aerrs[:3] / errors(old_a, prev.shape)
    dy = h[-1, 1:]
    std = aerrs[-1, 1:]
    nres = prev.size
    Cdd = acov[nres:, nres:]
    Cyd = acov[:nres, nres:]
    Cy_cond = acov[:nres, :nres] - Cyd @ cho_solve(cho_factor(Cdd), Cyd.T)
    conditional = aerrs[:3] / errors(Cy_cond, prev.shape)
    with h5py.File(path / "dy_response.hdf5") as src:
        moments = src["reference_all_moments_pb"][:]
    moments[..., :4] = h[-1]
    hids = np.arange(h.size).reshape(h.shape)
    densities = np.zeros(h.shape[1:3])
    nsigma = np.zeros_like(densities)
    for p, y in np.ndindex(densities.shape):
        minval, weights = minimum_angular_density(moments[p, y])
        poly = weights[:4]
        idx = hids[-1, p, y]
        error = np.sqrt(poly @ cov[np.ix_(idx, idx)] @ poly)
        densities[p, y] = minval / abs(h[-1, p, y, 0])
        nsigma[p, y] = minval / error
    info = dict(
        dy_rate_relative_error_pt_ge_20=stats(std[..., 0] / abs(dy[..., 0])),
        dy_A_errors_pt_ge_20=[stats(x) for x in std[..., 1:].transpose(2, 0, 1)],
        cross_resonance_DY_H=corrcheck(cov, shape),
        cross_resonance_DY_A=corrcheck(acov, shape),
        new_over_old_Y_error_ratio_pt_ge_20_by_state_component=[
            [stats(r[..., k]) for k in range(4)] for r in ratio[:, 1:]
        ],
        same_fit_profiled_over_fixed_DY_pt_ge_20_by_state_component=[
            [stats(r[..., k]) for k in range(4)] for r in conditional[:, 1:]
        ],
        same_fit_profiled_over_fixed_DY_Y_coefficient_se=conditional.tolist(),
        DY_min_angular_density_relative_to_abs_HUL=densities.tolist(),
        DY_min_value_over_pointwise_error=nsigma.tolist(),
        new_over_old_Y_coefficient_se=ratio.tolist(),
        new_over_old_Y_helicity_se=hel_ratio.tolist(),
    )
    write_output(outdir, "joint_impact.json", info)


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("mode", choices=["fisher", "postfit"])
    p.add_argument("--fit", type=Path, default=ROOT / "dy_unfolded")
    p.add_argument("--old", type=Path, default=ROOT / "prefire_lumi")
    p.add_argument("--outdir", type=Path, default=Path(".upsilon_dy_joint/diagnostics"))
    args = p.parse_args()
    args.outdir.mkdir(exist_ok=True, parents=True)
    if args.mode == "fisher":
        fisher(args.fit, args.outdir)
    else:
        postfit(args.fit, args.old, args.outdir)
