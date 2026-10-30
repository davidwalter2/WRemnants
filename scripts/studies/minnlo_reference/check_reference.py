"""Occupancy and positivity of a MiNNLO helicity reference histogram (output of combine.py).

The correction by helicity (CentralCorrByHelicityHelper) weights each event by
sum_h sigma_h^corr P_h(Omega) / sum_h sigma_h^ref P_h(Omega). The denominator is
sigma_UL (1 + cos^2 theta + sum_i A_i P_i(theta, phi)) with the polynomials of csAngularFactors; it has to be
positive at all angles, and sigma_UL > 0. For every (m, |Y|, pT, charge) bin this reports the effective number of
events of sigma_UL, the sign of sigma_UL and the minimum of the angular bracket over a (cos theta, phi) grid.
"""

import argparse
import json

import h5py
import hist
import numpy as np

from wums import ioutils


def angular_min(A, ncos=81, nphi=144):
    """minimum over (cos theta, phi) of 1 + cos^2 + sum_i A_i P_i, for A of shape (..., 8)"""
    c = np.linspace(-1, 1, ncos)[:, None]
    phi = np.linspace(0, 2 * np.pi, nphi, endpoint=False)[None, :]
    s = np.sqrt(1 - c**2)
    P = np.stack(
        [
            0.5 * (1 - 3 * c**2) + 0 * phi,
            2 * s * c * np.cos(phi),
            0.5 * s**2 * np.cos(2 * phi),
            s * np.cos(phi),
            c + 0 * phi,
            s**2 * np.sin(2 * phi),
            2 * s * c * np.sin(phi),
            s * np.sin(phi),
        ],
        axis=-1,
    )  # (ncos, nphi, 8)
    base = (1 + c**2) + 0 * phi
    flat = A.reshape(-1, 8)
    out = np.empty(len(flat))
    for i0 in range(0, len(flat), 2048):
        a = flat[i0 : i0 + 2048]
        f = base[None] + np.einsum("bk,cpk->bcp", a, P)
        out[i0 : i0 + 2048] = f.reshape(len(a), -1).min(axis=1)
    return out.reshape(A.shape[:-1])


def main():
    p = argparse.ArgumentParser()
    p.add_argument("files", nargs="+")
    p.add_argument(
        "--mmin",
        type=float,
        default=10.0,
        help="lower mass edge of the checked region (QCD corrections)",
    )
    p.add_argument("--out", default=None, help="JSON summary")
    a = p.parse_args()
    summary = {}
    for fn in a.files:
        with h5py.File(fn, "r") as f:
            key = [k for k in f.keys() if k != "meta_info"][0]
            r = ioutils.pickle_load_h5py(f[key])
        h = r["output"]["nominal_gen"]
        h = h[{"massVgen": slice(hist.loc(a.mmin), None)}]
        v, var = h.values(), h.variances()  # (m, y, pt, q, helicity)
        ul, ulvar = v[..., 0], var[..., 0]
        neff = np.where(ulvar > 0, ul**2 / np.where(ulvar > 0, ulvar, 1), 0)
        with np.errstate(divide="ignore", invalid="ignore"):
            A = v[..., 1:] / ul[..., None]
        good = ul > 0
        fmin = np.full(ul.shape, np.nan)
        fmin[good] = angular_min(A[good])
        xs = np.where(ul > 0, ul, 0)
        tot = xs.sum()
        flags = {
            "sigma_UL <= 0": ~good,
            "N_eff < 100": good & (neff < 100),
            "N_eff < 1000": good & (neff < 1000),
            "min angular <= 0": good & (fmin <= 0),
            "min angular < 0.05": good & (fmin < 0.05),
        }
        res = dict(bins=int(ul.size), total_neff=float(neff.sum()))
        ax = h.axes
        mc, yc, pc = (
            ax["massVgen"].centers,
            ax["absYVgen"].centers,
            ax["ptVgen"].centers,
        )
        core = (
            ((mc > 60) & (mc < 120))[:, None, None, None]
            & (yc < 2.5)[None, :, None, None]
            & (pc < 100)[None, None, :, None]
        )
        for name, m in flags.items():
            res[name] = dict(
                bins=int(m.sum()),
                xsec_fraction=float(xs[m].sum() / tot),
                core_bins=int((m & core).sum()),
            )
        # where the positivity failures sit
        bad = flags["min angular <= 0"] | flags["sigma_UL <= 0"]
        idx = np.argwhere(bad)
        res["failing_bins"] = [
            dict(
                m=[float(ax["massVgen"].edges[i]), float(ax["massVgen"].edges[i + 1])],
                absY=[
                    float(ax["absYVgen"].edges[j]),
                    float(ax["absYVgen"].edges[j + 1]),
                ],
                pt=[float(ax["ptVgen"].edges[k]), float(ax["ptVgen"].edges[k + 1])],
                neff=float(neff[i, j, k, q]),
                fmin=None if np.isnan(fmin[i, j, k, q]) else float(fmin[i, j, k, q]),
            )
            for i, j, k, q in idx[:200]
        ]
        peak = (ax["massVgen"].centers > 60) & (ax["massVgen"].centers < 120)
        pk = neff[peak][..., 0][neff[peak][..., 0] > 0]
        res["peak_median_rel_stat"] = float(np.median(1 / np.sqrt(pk)))
        summary[fn] = res
        print(
            f"== {fn.split('/')[-1]}: {res['bins']} bins (m > {a.mmin:g}), N_eff total {res['total_neff']:.3g}, "
            f"median stat in 60-120 GeV bins {100 * res['peak_median_rel_stat']:.2f}%"
        )
        for name in flags:
            print(
                f"   {name:20s}: {res[name]['bins']:6d} bins, {100 * res[name]['xsec_fraction']:.4f}% of the cross section, "
                f"{res[name]['core_bins']} in 60<m<120, |Y|<2.5, pT<100"
            )
        print(
            f"   core region: {int(core.sum())} bins, N_eff min {neff[core].min():.3g}, min angular {np.nanmin(fmin[core]):.3f}"
        )
        for b in res["failing_bins"][:12]:
            print(
                f"   failing: m {b['m']}, |Y| {b['absY']}, pT {b['pt']}, N_eff {b['neff']:.1f}, min {b['fmin']}"
            )
    if a.out:
        with open(a.out, "w") as fo:
            json.dump(summary, fo, indent=1)


if __name__ == "__main__":
    main()
