"""Adaptive merging of the bins of a MiNNLO helicity reference where the correction by helicity is ill-defined.

The reference stays on its rectangular (m, |Y|, pT, charge) grid; bins are grouped, and the correction is computed
on the groups (the SCETlib prediction summed over the same groups) and assigned to every bin of a group. A group
passes if sigma_UL > 0, N_eff >= nmin and the angular bracket 1 + cos^2 theta + sum_i A_i P_i stays >= bmin at all
angles. Bins are merged only where needed: first along pT within the same (m, |Y|) row, then also along mass; |Y|
and charge bins are never merged. At each step the worst failing group (sigma_UL <= 0 first, then the smallest
N_eff) is merged with the neighbour that gives a passing group of the smallest N_eff, or else with the neighbour of
the smallest N_eff.
"""

import argparse

import h5py
import hist
import numpy as np

from wums import ioutils

NCOS, NPHI = 61, 96
_c = np.linspace(-1, 1, NCOS)[:, None]
_phi = np.linspace(0, 2 * np.pi, NPHI, endpoint=False)[None, :]
_s = np.sqrt(1 - _c**2)
# angular polynomials of csAngularFactors for A0..A7, flattened over the (cos theta, phi) grid: (8, npoints)
BASIS = np.stack(
    [
        0.5 * (1 - 3 * _c**2) + 0 * _phi,
        2 * _s * _c * np.cos(_phi),
        0.5 * _s**2 * np.cos(2 * _phi),
        _s * np.cos(_phi),
        _c + 0 * _phi,
        _s**2 * np.sin(2 * _phi),
        2 * _s * _c * np.sin(_phi),
        _s * np.sin(_phi),
    ]
).reshape(8, -1)
BASE = ((1 + _c**2) + 0 * _phi).reshape(-1)


def stats(s, var):
    """(sigma_UL, N_eff, minimum of the angular bracket) of summed helicity cross sections s (9,) and UL variance"""
    ul = s[0]
    if ul <= 0:
        return ul, 0.0, -np.inf
    return (
        ul,
        (ul**2 / var if var > 0 else 0.0),
        float((BASE + (s[1:] / ul) @ BASIS).min()),
    )


def merge_slice(vals, ulvar, nmin, bmin):
    nm, npt = vals.shape[:2]
    ncell = nm * npt
    parent = np.arange(ncell)
    ssum = vals.reshape(ncell, -1).astype(float).copy()
    svar = ulvar.reshape(-1).astype(float).copy()
    members = {c: [c] for c in range(ncell)}
    st = {c: stats(ssum[c], svar[c]) for c in range(ncell)}

    def find(c):
        while parent[c] != c:
            parent[c] = parent[parent[c]]
            c = parent[c]
        return c

    def passes(x):
        return x[0] > 0 and x[1] >= nmin and x[2] >= bmin

    def neighbours(root, along):
        out = set()
        steps = (
            ((0, -1), (0, 1)) if along == "pt" else ((0, -1), (0, 1), (-1, 0), (1, 0))
        )
        for c in members[root]:
            i, k = divmod(c, npt)
            for di, dk in steps:
                ii, kk = i + di, k + dk
                if 0 <= ii < nm and 0 <= kk < npt:
                    rr = find(ii * npt + kk)
                    if rr != root:
                        out.add(rr)
        return out

    for along in ["pt", "mass"]:
        stuck = set()
        while True:
            failing = [r for r in st if not passes(st[r]) and r not in stuck]
            if not failing:
                break
            r = min(failing, key=lambda x: (st[x][0] > 0, st[x][1]))
            nb = neighbours(r, along)
            if not nb:
                stuck.add(
                    r
                )  # e.g. a whole pT row in the pT phase: retried in the mass phase
                continue
            trials = []
            for n in nb:
                x = stats(ssum[r] + ssum[n], svar[r] + svar[n])
                trials.append((passes(x), x[1], n))
            ok = [t for t in trials if t[0]]
            n = (
                min(ok, key=lambda t: t[1])[2]
                if ok
                else min(nb, key=lambda m: st[m][1])
            )
            a, b = (r, n) if len(members[r]) >= len(members[n]) else (n, r)
            parent[b] = a
            ssum[a] += ssum[b]
            svar[a] += svar[b]
            members[a] += members.pop(b)
            st.pop(b)
            st[a] = stats(ssum[a], svar[a])
            stuck.discard(a)
    labels = np.array([find(c) for c in range(ncell)]).reshape(nm, npt)
    return labels, st, passes


def main():
    p = argparse.ArgumentParser()
    p.add_argument("file")
    p.add_argument("--mmin", type=float, default=10.0)
    p.add_argument(
        "--nmin",
        type=float,
        default=100.0,
        help="minimum effective number of events per group",
    )
    p.add_argument(
        "--bmin",
        type=float,
        default=0.1,
        help="minimum of the angular bracket per group",
    )
    p.add_argument("--out", default=None, help="npz with the group label of every bin")
    a = p.parse_args()
    with h5py.File(a.file, "r") as f:
        r = ioutils.pickle_load_h5py(f[[k for k in f.keys() if k != "meta_info"][0]])
    h = r["output"]["nominal_gen"][{"massVgen": slice(hist.loc(a.mmin), None)}]
    v, var = h.values(), h.variances()  # (m, y, pt, q, hel)
    nm, ny, npt, nq = v.shape[:4]
    labels = np.zeros((nm, ny, npt, nq), dtype=np.int64)
    ngroups, nfail, offset = 0, 0, 0
    for j in range(ny):
        for q in range(nq):
            lab, st, passes = merge_slice(
                v[:, j, :, q, :], var[:, j, :, q, 0], a.nmin, a.bmin
            )
            _, inv = np.unique(lab, return_inverse=True)
            labels[:, j, :, q] = inv.reshape(lab.shape) + offset
            offset += len(st)
            ngroups += len(st)
            nfail += sum(not passes(x) for x in st.values())
    sizes = np.bincount(labels.ravel())
    merged = sizes[labels] > 1
    ax = h.axes
    ye, pe, me = ax["absYVgen"].edges, ax["ptVgen"].edges, ax["massVgen"].edges
    core = (
        ((me[:-1] >= 60) & (me[1:] <= 120))[:, None, None, None]
        & (ye[1:] <= 2.5)[None, :, None, None]
        & (pe[1:] <= 100)[None, None, :, None]
    )
    print(
        f"{a.file.split('/')[-1]}: {v[..., 0].size} bins -> {ngroups} groups (nmin {a.nmin:g}, bmin {a.bmin:g}); "
        f"failing groups after merging: {nfail}"
    )
    print(
        f"   bins in merged groups: {int(merged.sum())} ({100 * merged.mean():.1f}%); in 60<m<120, |Y|<2.5, pT<100: "
        f"{int((merged & core).sum())} of {int(core.sum())}"
    )
    for lo, hi in [(0, 2.5), (2.5, 3.5), (3.5, 5.0)]:
        sel = (ye[:-1] >= lo) & (ye[1:] <= hi)
        mm = merged[:, sel]
        gsel = np.unique(labels[:, sel])
        print(
            f"   |Y| {lo:g}-{hi:g}: {int(mm.sum())} of {mm.size} bins merged ({100 * mm.mean():.1f}%), "
            f"{len(gsel)} groups, largest group {int(sizes[gsel].max())} bins"
        )
    if a.out:
        np.savez(a.out, labels=labels, mass_edges=me, absY_edges=ye, pt_edges=pe)
        print("   wrote", a.out)


if __name__ == "__main__":
    main()
