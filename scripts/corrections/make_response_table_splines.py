"""Build the tabulated muon response (format version 1) from the deployed TFLite spline model.

The deployed model (wremnants-data/data/calibration/muon_response.tflite, from
scripts/corrections/make_response_maps.py, see ResponseMapInterpolator in
wremnants/postprocessing/response_maps_utils.py) stores, per generated charge,
pT node and eta node, the quantiles of q = (q/p)_reco / (q/p)_gen at fixed CDF
values, for the nominal and for a smeared response (relative smearing
sigmarel = 5e-3 of q/p, dsigmasq = sigmarel^2). The CDF is the natural cubic
spline through (quantiles, CDF values); in between the nodes the quantiles are
interpolated bilinearly in (pT, eta). The two model outputs are
  T_mu  = -f'/f
  T_sig = (f_smeared - f) / f / dsigmasq.

The response histograms that the model was built from are not on disk, so the
quantile arrays are read back from the constant tensors of the TFLite file and
the splines are rebuilt exactly (scipy natural cubic spline, the same
construction as wums.fitutils.cubic_spline_interpolate). At every (charge, pT
node, eta node) the table holds, on a uniform q grid,
  F, f, fp   CDF and its first two derivatives (nominal response)
  g          = f T_sig q^2 = q^2 (f_smeared - f) / dsigmasq, so that 1 + Delta g/f
             is the point weight of SmearingUncertaintyHelperParametrized
             (which multiplies T_sig / qop_gen^2 by Delta qop_reco^2)
  Gv         integral of g from the lower end of the grid (trapezoid on a 10x
             finer grid)
The table nodes are the model nodes, so the table differs from the model only
by the interpolation between the nodes (linear in pT of the tabulated values
instead of bilinear in the quantiles, nearest eta bin instead of linear).

With --validate N the reconstruction (with the model's own bilinear
interpolation) and the table are compared with the TFLite model, evaluated
through wrem::SplinesDifferentialWeightsHelper, at N random points.

  python scripts/corrections/make_response_table_splines.py -o OUT.npz --validate 200000
"""

import argparse
import hashlib

import numpy as np
import scipy.integrate
import scipy.interpolate

parser = argparse.ArgumentParser(description=__doc__.split("\n")[0])
parser.add_argument(
    "--tflite",
    default=None,
    help="TFLite spline model (default: common.calib_filepaths['tflite_file'])",
)
parser.add_argument("-o", "--output", required=True, help="output .npz")
parser.add_argument("--qmin", type=float, default=0.5)
parser.add_argument("--qmax", type=float, default=1.5)
parser.add_argument("--qstep", type=float, default=5e-4)
parser.add_argument(
    "--fine", type=int, default=10, help="substeps for the integral of g"
)
parser.add_argument(
    "--validate", type=int, default=0, help="number of random validation points"
)
parser.add_argument(
    "--validateNodes",
    default="none",
    choices=["none", "pt", "eta", "both"],
    help="put the validation points on the pT and/or eta nodes (to separate the interpolation effects)",
)
parser.add_argument("--seed", type=int, default=1)
parser.add_argument(
    "--withFpp",
    action="store_true",
    help="add fpp = f'' as a sixth column (format version 2)",
)
parser.add_argument(
    "--noQsqFactor",
    action="store_true",
    help="g = (f_smeared - f) / dsigmasq without the q^2 factor of the existing helper chain. The "
    "smearing of the model is relative to the reco q/p, so (f_smeared - f) / dsigmasq is already the "
    "derivative with respect to the relative sigma^2 (integral 0, first moment 0); the extra q^2 adds "
    "1 to the integral and 2 to the first moment per unit Delta",
)
args = parser.parse_args()


def read_tflite_constants(path):
    """Quantiles (nominal, smeared), CDF values, pT and eta nodes and dsigmasq from the TFLite constants."""
    import tensorflow as tf

    interp = tf.lite.Interpreter(model_path=path)
    consts = []
    for d in interp.get_tensor_details():
        try:
            consts.append((d["name"], interp.get_tensor(d["index"])))
        except Exception:
            # tensors without constant data
            continue
    quants = [v for _, v in consts if v.ndim == 4 and v.dtype == np.float64]
    if len(quants) != 2:
        raise RuntimeError(f"expected 2 quantile tensors, found {len(quants)}")
    nch, ncdf, npt, neta = quants[0].shape
    cdfvals = [
        v.ravel()
        for _, v in consts
        if v.shape == (1, ncdf) and v.ravel()[0] == 0.0 and v.ravel()[-1] == 1.0
    ]
    pt_nodes = [v[0] for _, v in consts if v.shape == (ncdf, npt)]
    eta_nodes = [v[0] for _, v in consts if v.shape == (ncdf, neta)]
    if len(cdfvals) != 1 or len(pt_nodes) != 1 or len(eta_nodes) != 1:
        raise RuntimeError("could not identify the CDF values or the grid nodes")
    # the smeared response is the wider one: compare the 16-84 % quantile range
    i16 = np.argmin(np.abs(cdfvals[0] - 0.158655))
    i84 = np.argmin(np.abs(cdfvals[0] - 0.841345))
    widths = [np.mean(q[:, i84] - q[:, i16]) for q in quants]
    inom, ism = (0, 1) if widths[0] < widths[1] else (1, 0)
    scalars = [
        float(v.ravel()[0]) for _, v in consts if v.size == 1 and v.dtype == np.float64
    ]
    dsigmasq = 5e-3**2  # sigmarel of scripts/histmakers/w_z_muonresponse.py
    if not any(np.isclose(s, dsigmasq, rtol=1e-12, atol=0.0) for s in scalars):
        raise RuntimeError("dsigmasq = 2.5e-5 not found among the model constants")
    return dict(
        quants=quants[inom],
        quants_smeared=quants[ism],
        cdfvals=cdfvals[0],
        pt_nodes=np.asarray(pt_nodes[0], dtype=np.float64),
        eta_nodes=np.asarray(eta_nodes[0], dtype=np.float64),
        dsigmasq=dsigmasq,
        widths=widths,
    )


def splines(xi, yi):
    if np.any(np.diff(xi) <= 0.0):
        raise RuntimeError("quantiles are not strictly increasing")
    return scipy.interpolate.CubicSpline(xi, yi, bc_type="natural")


def cell_table(qn, qs, cdfvals, dsigmasq, qfine, step, qsq=True, fpp=False):
    """(F, f, fp, g, Gv[, fpp]) on qfine[::step] for one (charge, pT, eta) node."""
    sn = splines(qn, cdfvals)
    ss = splines(qs, cdfvals)
    # the model clips q to the quantile range [0, 2]
    qc = np.clip(qfine, qn[0], qn[-1])
    F = sn(qc)
    f = sn(qc, 1)
    fp = sn(qc, 2)
    g = (ss(np.clip(qfine, qs[0], qs[-1]), 1) - f) / dsigmasq
    if qsq:
        g = qfine**2 * g
    Gv = scipy.integrate.cumulative_trapezoid(g, qfine, initial=0.0)
    cols = [F, f, fp, g, Gv]
    if fpp:
        cols.append(sn(qc, 3))
    return np.stack(cols, axis=-1)[::step]


def bilinear_quantiles(c, gen_pt, gen_eta, gen_charge):
    """Nominal and smeared quantiles with the model's bilinear interpolation in (pT, eta), clamped."""
    pts, etas = c["pt_nodes"], c["eta_nodes"]
    ich = 1 if gen_charge > 0 else 0
    x = np.clip(gen_pt, pts[0], pts[-1])
    y = np.clip(gen_eta, etas[0], etas[-1])
    ip = min(np.searchsorted(pts, x, side="right") - 1, len(pts) - 2)
    ie = min(np.searchsorted(etas, y, side="right") - 1, len(etas) - 2)
    wx = (x - pts[ip]) / (pts[ip + 1] - pts[ip])
    wy = (y - etas[ie]) / (etas[ie + 1] - etas[ie])

    def bilin(qa):
        qq = qa[ich]
        return (
            (1 - wx) * (1 - wy) * qq[:, ip, ie]
            + wx * (1 - wy) * qq[:, ip + 1, ie]
            + (1 - wx) * wy * qq[:, ip, ie + 1]
            + wx * wy * qq[:, ip + 1, ie + 1]
        )

    return bilin(c["quants"]), bilin(c["quants_smeared"])


def model_pair_exact(c, gen_pt, gen_eta, gen_charge, q):
    """T_mu, T_sig of the model with its own interpolation (natural splines rebuilt)."""
    res = np.zeros((len(q), 2))
    for i in range(len(q)):
        qn, qs = bilinear_quantiles(c, gen_pt[i], gen_eta[i], gen_charge[i])
        sn = splines(qn, c["cdfvals"])
        ss = splines(qs, c["cdfvals"])
        f = sn(q[i], 1)
        res[i, 0] = -sn(q[i], 2) / f
        res[i, 1] = (ss(q[i], 1) - f) / f / c["dsigmasq"]
    return res


def sample_q(c, gen_pt, gen_eta, gen_charge, u):
    """q drawn from the model response (linear inverse of the CDF between the quantile knots)."""
    q = np.zeros(len(u))
    for i in range(len(u)):
        qn, _ = bilinear_quantiles(c, gen_pt[i], gen_eta[i], gen_charge[i])
        q[i] = np.interp(u[i], c["cdfvals"], qn)
    return q


def main():
    from wremnants.utilities import common

    tflite = args.tflite or common.calib_filepaths["tflite_file"]
    with open(tflite, "rb") as fh:
        md5 = hashlib.md5(fh.read()).hexdigest()
    print(f"TFLite model {tflite} (md5 {md5})")
    c = read_tflite_constants(tflite)
    nch, ncdf, npt, neta = c["quants"].shape
    print(f"quantiles: {nch} charges x {ncdf} CDF points x {npt} pT x {neta} eta nodes")
    print(f"mean 16-84% widths (nominal, smeared): {sorted(c['widths'])}")

    nq = int(round((args.qmax - args.qmin) / args.qstep)) + 1
    q_grid = np.linspace(args.qmin, args.qmax, nq)
    qfine = np.linspace(args.qmin, args.qmax, (nq - 1) * args.fine + 1)

    deta = np.diff(c["eta_nodes"])
    if not np.allclose(deta, deta[0]):
        raise RuntimeError("eta nodes are not uniform")
    eta_edges = np.concatenate(
        [c["eta_nodes"] - 0.5 * deta[0], [c["eta_nodes"][-1] + 0.5 * deta[0]]]
    )

    table = np.zeros((1, npt, neta, 2, nq, 6 if args.withFpp else 5), dtype=np.float32)
    for ich in range(nch):
        for ipt in range(npt):
            for ieta in range(neta):
                table[0, ipt, ieta, ich] = cell_table(
                    c["quants"][ich, :, ipt, ieta],
                    c["quants_smeared"][ich, :, ipt, ieta],
                    c["cdfvals"],
                    c["dsigmasq"],
                    qfine,
                    args.fine,
                    qsq=not args.noQsqFactor,
                    fpp=args.withFpp,
                )
    F = table[0, ..., 0]
    print(
        f"F at the lower / upper end of the q grid: max {F[..., 0].max():.3g} / min {F[..., -1].min():.6f}"
    )
    print(f"fraction of grid points with f <= 0: {np.mean(table[0, ..., 1] <= 0):.3g}")

    from wremnants.production import response_table

    response_table.write_response_table(
        args.output,
        cls_names=["all"],
        pt_nodes=c["pt_nodes"],
        eta_edges=eta_edges,
        q_grid=q_grid,
        table=table,
        source=np.asarray(
            f"{tflite} md5 {md5}: quantiles read back from the TFLite constants"
            + (", g without the q^2 factor" if args.noQsqFactor else "")
        ),
    )
    print(f"wrote {args.output}")

    if args.validate > 0 and not args.noQsqFactor:
        validate(c, tflite, args.output)


def validate(c, tflite, table_path):
    """Compare the rebuilt splines and the table with the TFLite model at random points."""
    import ROOT

    from wremnants.production import (  # noqa: F401, declares the helpers
        muon_calibration,
        response_table,
    )

    rng = np.random.default_rng(args.seed)
    n = args.validate
    gen_pt = rng.uniform(20.0, 70.0, n)
    gen_eta = rng.uniform(-2.4, 2.4, n)
    if args.validateNodes in ("pt", "both"):
        gen_pt = c["pt_nodes"][np.searchsorted(c["pt_nodes"], gen_pt)]
    if args.validateNodes in ("eta", "both"):
        gen_eta = c["eta_nodes"][np.searchsorted(c["eta_nodes"], gen_eta)]
    gen_charge = rng.choice([-1, 1], n)
    # q drawn from the model response, within the central 99.9 %
    q = sample_q(c, gen_pt, gen_eta, gen_charge, rng.uniform(5e-4, 1.0 - 5e-4, n))
    # reconstructed kinematics that give this q (same eta and charge)
    rec_eta = gen_eta
    rec_pt = gen_pt / q
    rec_charge = gen_charge

    def rv(a, t):
        return ROOT.VecOps.RVec[t](np.asarray(a).tolist())

    cols = (
        rv(rec_pt, "float"),
        rv(rec_eta, "float"),
        rv(rec_charge, "int"),
        rv(gen_pt, "float"),
        rv(gen_eta, "float"),
        rv(gen_charge, "int"),
    )
    qopgen = gen_charge / (gen_pt * np.cosh(gen_eta))
    qoprec = rec_charge / (
        rec_pt.astype(np.float32) * np.cosh(rec_eta.astype(np.float32))
    )
    qf = (qoprec / qopgen).astype(np.float64)

    def to_T(pairs):
        p = np.array([[x.first, x.second] for x in pairs])
        return np.stack([p[:, 0] * qopgen, p[:, 1] * qopgen**2], axis=-1)

    t_tfl = to_T(ROOT.wrem.SplinesDifferentialWeightsHelper(tflite)(*cols))
    table_helper = response_table.make_response_table_helper(table_path)
    t_tab = to_T(table_helper(*cols))
    # the table point weight is 1 + Delta g/f with g/f = T_sig q^2: compare g/f
    gf_tfl = t_tfl[:, 1] * qf**2
    gf_tab = t_tab[:, 1] * qoprec**2 / qopgen**2
    t_exact = model_pair_exact(c, gen_pt, gen_eta, gen_charge, qf)

    def summary(name, a, b):
        d = a - b
        scale = np.std(b)
        print(
            f"{name}: rms(diff)/rms(model) = {np.sqrt(np.mean(d**2)) / scale:.3g}, "
            f"median |diff|/rms(model) = {np.median(np.abs(d)) / scale:.3g}, "
            f"99% |diff|/rms(model) = {np.quantile(np.abs(d), 0.99) / scale:.3g}"
        )

    print(
        f"validation at {n} random points (genPt 20-70, |genEta| < 2.4, q from the model response; "
        f"on the nodes: {args.validateNodes})"
    )
    summary("rebuilt splines vs TFLite, T_mu ", t_exact[:, 0], t_tfl[:, 0])
    summary("rebuilt splines vs TFLite, T_sig", t_exact[:, 1], t_tfl[:, 1])
    summary("table vs TFLite, -fp/f           ", t_tab[:, 0], t_tfl[:, 0])
    summary("table vs TFLite, g/f             ", gf_tab, gf_tfl)
    # tails of the point weights: large |g/f| (poles of the spline density) dominate the noise
    for name, a in (("TFLite", gf_tfl), ("table", gf_tab)):
        print(
            f"|g/f| {name}: 99% {np.quantile(np.abs(a), 0.99):.3g}, 99.9% {np.quantile(np.abs(a), 0.999):.3g}, "
            f"max {np.abs(a).max():.3g}, fraction > 1e4: {np.mean(np.abs(a) > 1e4):.2g}"
        )
    # g/f in bins of the reconstructed pT relative to the generated one, a template-like number
    edges = np.quantile(qf, np.linspace(0.0, 1.0, 21))
    idx = np.clip(np.searchsorted(edges, qf) - 1, 0, 19)
    s_tfl = np.bincount(idx, gf_tfl, 20)
    s_tab = np.bincount(idx, gf_tab, 20)
    print(
        "sum of g/f in 20 quantile bins of q, table - TFLite relative to rms over bins of the TFLite sums: "
        f"{np.sqrt(np.mean((s_tab - s_tfl) ** 2)) / np.sqrt(np.mean(s_tfl**2)):.3g}"
    )


if __name__ == "__main__":
    main()
