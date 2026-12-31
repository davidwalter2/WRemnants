"""Standardize both samples to a common population, using file-level errors."""

import itertools, json
from fit import data, out, lr, np

pt = np.r_[np.arange(1, 10, 0.25), np.arange(10, 25, 0.5), np.arange(25, 82)]
ranges = [1, 3, 5, 8, 12, 20, 30, 50, 81]
pairs = list(itertools.combinations("JYWZ", 2))
neta = 48
nc = (len(pt) - 1) * 2 * neta


# Store q and the stratum for each track in file order.
def read(k):
    files = []
    n = np.zeros(nc)
    for i, x in data(k):
        p, e, c, b, q = x.T
        keep = (p < pt[-1]) & (b > 0) & np.isfinite(q)
        g = (
            (np.searchsorted(pt, p[keep], side="right") - 1) * neta
            + np.clip(np.floor((e[keep] + 2.4) * neta / 4.8), 0, neta - 1).astype(int)
        ) * 2 + (c[keep] > 0)
        n += np.bincount(g, minlength=nc)
        files.append((g.astype("i4"), q[keep]))
    return n, files


def summary(dataset, w, low, high):
    n, files = dataset
    use = w > 0
    if (n[use] @ w[use]) < 1000:
        return None
    # Response CDF in 10 ppm bins. Clip overflow only for storage.
    rows = []
    for g, q in files:
        sel = use[g]
        bins = np.clip(np.floor((q[sel].astype(float) - 0.8) * 1e5), 0, 39999).astype(int)
        rows.append(np.bincount(bins, weights=w[g[sel]], minlength=40000))
    rows = np.asarray(rows)

    def stats(h):
        c = np.cumsum(h)
        l, m, r = np.interp(
            np.array([0.158655254, 0.5, 0.841344746]) * c[-1], c, 0.8 + np.arange(1, 40001) * 1e-5
        )
        return np.array(
            [1e6 * (m - 1), 100 * np.log((r - l) / 2), 100 * (c[14999] + c[-1] - c[24999]) / c[-1]]
        )

    h = rows.sum(axis=0)
    a = stats(h)
    jk = np.stack([stats(h - y) for y in rows])
    return a, (len(rows) - 1) * jk.var(axis=0), int(n @ w) ** 2 / (n @ (w * w))


def predictions(k, weight):
    model = lr.ResponseModel(out / f"{k}.npz")
    idx = np.flatnonzero(weight)
    p = (pt[idx // (2 * neta)] + pt[idx // (2 * neta) + 1]) / 2
    e = model.eta_bin(-2.4 + 4.8 * (idx // 2 % neta + 0.5) / neta)
    result = np.zeros((len(idx), 3))
    ok = np.zeros(len(idx), bool)
    for i, j in np.ndindex(12, 2):
        m = model.cell("pix", i, j)
        sel = (e == i) & (idx % 2 == j) & (p >= m.plo) & (p <= m.phi)
        if not sel.any():
            continue
        ok[sel] = True
        pf = m.pt_functions(p[sel])
        for a, t in enumerate([-1.0, 0.0, 1.0]):
            result[sel, a] = m.Q(np.full(sel.sum(), t), pf, 0)[0]
    return result, ok


def compare(a, b, x, y):
    na, nb = x[0], y[0]
    target = (na * nb) / np.maximum(na + nb, 1) * ((na >= 10) & (nb >= 10))
    za, ia = predictions(a, target)
    zb, ib = predictions(b, target)
    ia &= ib
    rows = []
    for l, h in zip(ranges, ranges[1:]):
        p = pt[np.arange(nc) // (2 * neta)]
        w = target * ((p >= l) & (p < h))
        ax = summary(x, w / np.maximum(na, 1), l, h)
        by = summary(y, w / np.maximum(nb, 1), l, h)
        if ax is None or by is None:
            continue
        diff = ax[0] - by[0]
        err = np.sqrt(ax[1] + by[1])
        wt = w[target > 0] * ia
        pred = None
        if wt.sum() > 0:
            avg = lambda v: np.average(v[ia], weights=wt[ia])
            pred = [
                1e6 * avg(za[:, 1] - zb[:, 1]),
                100
                * np.average(
                    np.log((za[ia, 2] - za[ia, 0]) / (zb[ia, 2] - zb[ia, 0])), weights=wt[ia]
                ),
            ]
        row = dict(
            pair=a + b,
            lo=l,
            hi=h,
            neff=[int(ax[2]), int(by[2])],
            delta=diff.tolist(),
            err=err.tolist(),
            support=wt.sum() / w.sum(),
            pred=pred,
        )
        print(row, flush=True)
        rows.append(row)
    return rows


if __name__ == "__main__":
    inputs = {s: read(s) for s in "JYWZ"}
    rows = sum((compare(a, b, inputs[a], inputs[b]) for a, b in pairs), [])
    (out / "comparison.json").write_text(json.dumps(rows, indent=2))
