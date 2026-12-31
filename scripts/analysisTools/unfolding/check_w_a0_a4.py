"""Signal-only Fisher study of W angular coefficients in muon pT and |eta|.

Run from the repository root in the WRemnants environment. Uses the nominal
pre-FSR W helicity histogram. Integration is uniform within each fine qT and
|Y| bin, with an independent Breit-Wigner mass and Gaussian pT resolution.
The signal region uses true mT > 40 GeV and a fixed mass pole. There is no
detector simulation, FSR or fake estimate. A1 through A3 are fixed except in
the interference stress test. The selected sample size is a reference scale.
Statistical errors scale as 1/sqrt(N).
"""

import argparse

import h5py
import numpy as np
from scipy.special import ndtr
from scipy.stats import qmc

from wums import ioutils


def decay_response(lo, hi, power, seed, resolution):
    # Take positive W rapidity, phi=0 along qT, angles for the charged muon.
    # The shift eta_mu - Y does not depend on Y. Integrate Y analytically
    # after accumulating the distribution of this shift on a fine grid.
    u, v, w, t = qmc.Sobol(4, scramble=True, seed=seed).random_base2(power).T
    q = lo + (hi - lo) * u
    c = 2 * v - 1
    x = np.sqrt(1 - c**2) * np.cos(np.pi * w)
    m = 80.36 + 1.045 * np.tan((2 * t - 1) * np.arctan(15 / 1.045))
    et = np.hypot(m, q)
    pt = 0.5 * np.sqrt((et + q * x) ** 2 - (m * c) ** 2)
    nu = 0.5 * np.sqrt((et - q * x) ** 2 - (m * c) ** 2)
    keep = ((pt + nu) ** 2 - q**2 > 40**2) & (pt >= 20) & (pt < 64)
    pt, m, c, x = (a[keep] for a in (pt, m, c, x))
    deta = np.arcsinh(m * c / (2 * pt))
    # 0.05 GeV and 0.0125 in rapidity, well below the analysis granularity.
    ip = np.floor((pt - 20) * 20).astype(int)
    iy = np.floor((deta + 2) * 80).astype(int)
    assert iy.min() >= 0 and iy.max() < 320
    p = 20 + (np.arange(880) + 0.5) / 20
    smear = np.diff(ndtr((np.arange(26, 59)[:, None] - p) / resolution), axis=0)
    harmonics = (
        1 + c**2, (1 - 3 * c**2) / 2, 2 * c * x, x**2 - (1 - c**2) / 2, x, c
    )
    out = []
    for f in harmonics:
        h = np.bincount(ip * 320 + iy, weights=f, minlength=880 * 320)
        out.append(smear @ h.reshape(880, 320))
    return np.array(out) * (0.75 / 2**power)


def folded_eta(yedges):
    eta = np.linspace(-2.4, 2.4, 49)
    shift = (np.arange(320) + 0.5) / 80 - 2
    threshold = eta[None, :, None] - shift
    cdf = (threshold - yedges[:-1, None, None]) / np.diff(yedges)[:, None, None]
    prob = np.diff(np.clip(cdf, 0, 1), axis=1)
    return prob[:, 24:] + prob[:, 23::-1]


def templates(h, args):
    assert h.axes.name == (
        "massVgen", "absYVgen", "ptVgen", "chargeVgen", "helicity", "muRfact", "muFfact"
    )
    assert list(h.axes["helicity"])[:6] == [-1, 0, 1, 2, 3, 4]
    y, q = (h.axes[k].edges for k in ("absYVgen", "ptVgen"))
    # Weight all components using sigma_UL and the nominal A_i of each
    # generator bin. Array indices 0..5 represent UL, 0, 1, 2, 3, 4.
    xs = h.values()[0, :, :, :, :6, 1, 1].copy()
    # W+ angles in WRemnants are for the neutrino. Antipodal rotation to
    # the muon flips the two vector terms A3 and A4.
    angle_sign = np.ones((2, 6))
    angle_sign[1, 4:] = -1
    eta = folded_eta(y)
    for i, (lo, hi) in enumerate(zip(q, q[1:])):
        if hi > 100:
            break
        decay = decay_response(lo, hi, args.power, args.seed + i, args.resolution)
        response = (decay.reshape(-1, 320) @ eta.transpose(2, 0, 1).reshape(320, -1))
        response = response.reshape(6, 32, len(y) - 1, 24).transpose(2, 0, 1, 3)
        response = response.reshape(len(y) - 1, 6, -1)
        for j, yl in enumerate(y[:-1]):
            weights = xs[j, i]
            basis = angle_sign[:, :, None] * response[j]
            nominal = (weights[:, :, None] * basis).sum(axis=1)
            deriv = basis * weights[:, :1, None]
            yield lo, yl, weights, nominal, deriv, weights[:, 1, None] * basis[:, 1]


def covariance_factor(blocks, scale):
    # The Poisson Fisher matrix equals design @ design.T. Use the SVD to
    # avoid squaring its condition number during inversion.
    design = np.vstack(blocks) * scale
    left, sv, _ = np.linalg.svd(design, full_matrices=False)
    assert sv[-1] > 1e-10 * sv[0]
    return left / sv


def study(rows, charge, edges, args):
    yedges = np.array([0, 0.5, 1.5, 2.5])
    npt = len(edges) - 1
    n = npt * 3
    rates = np.zeros((n, 6))
    nominal = np.zeros((n + 3, 32 * 24))
    deriv = np.zeros((n, 6, 32 * 24))
    longitudinal = np.zeros_like(deriv[:, 1])
    for pt, y, wt, mu, grad, long_grad in rows:
        if pt >= 44 or y >= 2.5:
            # Float independent rates for the qT, |Y| and double overflows.
            idx = n + int(y >= 2.5) + int(pt >= 44 and y >= 2.5)
        else:
            idx = 3 * (np.searchsorted(edges, pt, side="right") - 1)
            idx += np.searchsorted(yedges, y, side="right") - 1
            rates[idx] += wt[charge]
            deriv[idx] += grad[charge]
            longitudinal[idx] += long_grad[charge]
        nominal[idx] += mu[charge]
    total = nominal.sum(axis=0)
    assert total.min() > 0
    scale = np.sqrt(args.events / total.sum() / total)
    band = np.repeat(np.searchsorted([12, 20], edges[:-1], side="right"), 3)
    group = np.eye(3)[band].T
    fractions = group * rates[:, 0]
    fractions /= fractions.sum(axis=1, keepdims=True)
    a0 = rates[:, 1] / rates[:, 0]
    a4 = rates[:, 5] / rates[:, 0]
    print("W" + "-+"[charge], "qT", edges, "A0 by broad band", fractions @ a0)
    print("A4 by qT and |Y|", a4.reshape(-1, 3))
    for mode in ("fixed", "broad", "rescale", "full", "broad+interference"):
        # Float relative rates and absolute A4 shifts in every cell. In the
        # broad model the A0 shift is common within each qT band, across Y.
        a0map = {"fixed": np.zeros((0, n)), "full": np.eye(n)}.get(mode, group)
        # Cross-check the assumed within-band shape with a common fractional
        # variation of A0, expressed in units of the change of the band mean.
        if mode == "rescale":
            d0 = (group @ longitudinal) / (fractions @ a0)[:, None]
        else:
            d0 = a0map @ deriv[:, 1]
        blocks = [nominal, deriv[:, 5], d0]
        if mode.endswith("+interference"):
            blocks.extend(group @ deriv[:, i] for i in (2, 3, 4))
        factor = covariance_factor(blocks, scale)
        err = np.linalg.norm(factor, axis=1)
        e4 = err[n + 3:2 * n + 3].reshape(-1, 3)
        print(mode, "median fractional UL error", np.median(err[:n]),
              "median abs A4 error by |Y|", np.median(e4, axis=0))
        if len(a0map):
            # Include the effect of varying UL weights on the band average.
            jac = np.zeros((3, len(err)))
            jac[:, :n] = fractions * (a0 - (fractions @ a0)[:, None])
            jac[:, 2 * n + 3:2 * n + 3 + len(a0map)] = fractions @ a0map.T
            print("  abs errors on projected A0", np.linalg.norm(jac @ factor, axis=1))
        if mode == "full":
            print("  abs A0 errors by cell", err[2 * n + 3:].reshape(-1, 3))
            print("  abs A4 errors by cell", e4)
            unit = factor / err[:, None]
            ul, c4, c0 = unit[:n], unit[n + 3:2 * n + 3], unit[2 * n + 3:]
            print("  median |rho| within cell (UL-A0, A0-A4, UL-A4)",
                  [round(float(np.median(abs((a * b).sum(axis=1)))), 3)
                   for a, b in [(ul, c0), (c0, c4), (ul, c4)]])

    # Keep all UL rates free and vary the two angular coefficients on a
    # common 3 x 3 subgrid. This isolates sensitivity to the assumed qT shape.
    coarse = np.eye(9)[band * 3 + np.arange(n) % 3].T
    wt = coarse * rates[:, 0]
    wt /= wt.sum(axis=1, keepdims=True)
    core = [nominal, coarse @ deriv[:, 1], coarse @ deriv[:, 5]]
    for label, extra in (
        ("fixed A1-A3", []),
        ("A1-A3 free per pT band", [group @ deriv[:, i] for i in (2, 3, 4)]),
    ):
        factor = covariance_factor(core + extra, scale)
        print("3x3", label, "median fractional UL error",
              np.median(np.linalg.norm(factor[:n], axis=1)))
        for name, a, param in (("A0", a0, n + 3), ("A4", a4, n + 12)):
            jac = np.zeros((9, len(factor)))
            jac[:, :n] = wt * (a - (wt @ a)[:, None])
            jac[:, param:param + 9] = np.eye(9)
            error = np.linalg.norm(jac @ factor, axis=1)
            print("3x3", name, "abs errors", error.reshape(3, 3))


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--input", default="wremnants-data/data/angularCoefficients/w_z_helicity_xsecs.hdf5")
    parser.add_argument("--power", type=int, default=18, help="log2 samples per fine qT bin")
    parser.add_argument("--seed", type=int, default=321)
    parser.add_argument("--events", type=float, default=50e6, help="selected events per charge")
    parser.add_argument("--resolution", type=float, default=0.5, help="Gaussian muon pT width in GeV")
    args = parser.parse_args()
    np.set_printoptions(precision=4, suppress=True)
    with h5py.File(args.input, "r") as f:
        h = ioutils.pickle_load_h5py(f["W"])
    rows = list(templates(h, args))
    for edges in ([0, 12, 20, 44], [0, 6, 12, 20, 28, 44],
                  [0, 3, 6, 10, 12, 16, 20, 28, 44]):
        assert set(edges).issubset(h.axes["ptVgen"].edges)
        assert {0, 0.5, 1.5, 2.5}.issubset(h.axes["absYVgen"].edges)
        for charge in (0, 1):
            study(rows, charge, edges, args)
