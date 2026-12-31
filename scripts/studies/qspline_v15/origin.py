"""Compare quarkonia on matched gen pT, eta, charge with selection and composition controls."""

from fit import np, extra, extension as d
import json

edges = [2.8, 3, 3.1, 3.25, 3.5, 4, 5, 6, 8, 12, 20]
rows = []


def read(k):
    chunks = []
    for i, x in extra(k):
        p = x[:, 0]
        a = x[(x[:, 3] > 0) & (p >= 2.8) & (p < 20) & ((p >= 5) == (part == 1))]
        # generator pT, eta, charge, q, pre-refit pT, pre-refit q, hits,
        # pixel hits, purity, layers, dR, z, PU, transverse q, partner pT
        chunks.append(
            np.column_stack(
                [
                    a[:, [0, 1, 2, 4, 5, 6, 7, 8, 9, 12, 13, 14, 15, 16, 19]],
                    np.full(len(a), i, "f4"),
                ]
            )
        )
    return chunks


def prepare(a, lo, hi):
    x = np.concatenate([v[(v[:, 0] >= lo) & (v[:, 0] < hi)] for v in a])
    p, e, c, q, raw, qr, nh, px, hp, layers, dr, z, pu, qt, partner, idx = x.T
    step = 0.025 if lo < 3.5 else 0.125 if lo < 6 else 0.25
    g = (
        np.floor((p - lo) / step).astype("i4") * 48 + np.clip(((e + 2.4) * 10).astype("i4"), 0, 47)
    ) * 2 + (c > 0)
    return x, g


def variable(x, g, mode):
    p, e, c, q, raw, qr, nh, px, hp, layers, dr, z, pu, qt, partner, idx = x.T
    if mode == "raw":
        q = qr
    if mode == "pt":
        q = qt
    if mode == "threshold":
        g = np.where(raw > 3, g, -1)
    if mode == "partner":
        g = np.where((raw > 3) & (partner > 3.25), g, -1)
    if mode == "clean":
        g = np.where((hp > 0) & (dr < 0.005) & (layers >= 10), g, -1)
    if mode in ("central", "forward"):
        g = np.where((abs(e) < 1.2) == (mode == "central"), g, -1)
    if mode in ("minus", "plus"):
        g = np.where((c > 0) == (mode == "plus"), g, -1)
    if mode in ("pu", "hits", "vertex", "layers", "pixels"):
        v = dict(pu=pu / 5, hits=nh / 2, vertex=(z + 12) / 3, layers=layers, pixels=px)[mode]
        g = 20 * g + np.clip(v.astype("i4"), 0, 19)
    return g + 1, q, idx.astype("i4")


def measure(v, n, target):
    g, q, idx = v
    w = (target / np.maximum(n, 1))[g]
    # File jackknife using a 2 ppm grid, centered on the overall median.
    b = np.clip(np.floor((q.astype(float) - 1) * 1e5).astype(int) + 10000, 0, 19999)
    h = np.bincount(b, weights=w, minlength=20000)
    m = int(np.searchsorted(h.cumsum(), h.sum() * 0.5))
    bins = np.clip(
        np.floor((q.astype(float) - 1) * 5e5).astype(int) - (m - 10000) * 5 + 1500, 0, 2999
    )
    a = np.bincount(idx * 3000 + bins, weights=w, minlength=(int(idx.max()) + 1) * 3000).reshape(
        -1, 3000
    )

    def med(y):
        c = y.cumsum()
        return 2 * (np.interp(0.5 * c[-1], c, np.arange(1, 3001)) - 1500 + (m - 10000) * 5)

    full = a.sum(axis=0)
    jk = np.array([med(full - y) for y in a])
    return med(full), jk.var() * (len(jk) - 1), w.sum() ** 2 / (w @ w)


def point(x, y, mode):
    u, v = variable(*x, mode), variable(*y, mode)
    nc = max(u[0].max(), v[0].max()) + 1
    a, b = [np.bincount(r[0], minlength=nc).astype(float) for r in (u, v)]
    t = a * b / np.maximum(a + b, 1) * ((a >= 10) & (b >= 10))
    t[0] = 0
    if t.sum() < 500:
        return None
    m, s, n = measure(u, a, t)
    r, j, l = measure(v, b, t)
    return [float(z) for z in (m - r, np.sqrt(s + j), m, r, n, l)]


if __name__ == "__main__":
    import sys

    part = int(sys.argv[1])
    A, B = read("J"), read("Y")
    for lo, hi in zip(edges, edges[1:]):
        if part == 0 and lo >= 5 or part == 1 and lo < 5:
            continue
        x, y = prepare(A, lo, hi), prepare(B, lo, hi)
        row = dict(lo=lo, hi=hi)
        for mode in [
            "base",
            "threshold",
            "partner",
            "pu",
            "hits",
            "pixels",
            "layers",
            "vertex",
            "clean",
            "raw",
            "pt",
            "central",
            "forward",
            "minus",
            "plus",
        ]:
            if lo < 3.5 and mode not in ["base", "threshold", "raw", "pt"]:
                continue
            row[mode] = point(x, y, mode)
        row["below3"] = [float(np.mean(u[0][:, 4] < 3)) for u in (x, y)]
        print(lo, {k: round(v[0], 1) for k, v in row.items() if isinstance(v, list)}, flush=True)
        rows.append(row)
        (d / f"origin{part}.json").write_text(json.dumps(rows))
