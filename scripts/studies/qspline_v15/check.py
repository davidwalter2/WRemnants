"""Bernstein convex hull check on all used pT x t polynomial patches."""

import numpy as np, sys
from math import comb
from qspline_lowrank_model import ResponseModel


def basis(n):
    x = np.linspace(0, 1, n + 1)
    return np.linalg.inv(
        np.column_stack([comb(n, i) * x**i * (1 - x) ** (n - i) for i in range(n + 1)])
    )


B, C = basis(3), basis(4)


def spans(knots, l, h):
    if l == h:
        return [(l, h)]
    x = np.unique(np.clip(knots, l, h))
    return zip(x[:-1], x[1:])


def check(m, a, b, l, h, d=0):
    p = np.linspace(a, b, 4)
    bound = (B @ m.tspl(p)).max(axis=0)
    lo, hi = np.clip(bound, 1.5, [m.Tlo, m.Thi]) - m.margin
    l, h = max(l, -lo), min(h, hi)
    if h <= l:
        return np.inf
    q = m.uspl(p) @ m.v[1](np.linspace(l, h, 5)).T
    low = np.min(B @ q @ C.T)
    if low > 1e-9 or d >= 10:
        return low
    return (
        min(
            check(m, x, y, s, t, d + 1)
            for x, y in [(a, (a + b) / 2), ((a + b) / 2, b)]
            for s, t in [(l, (l + h) / 2), ((l + h) / 2, h)]
        )
        if q[1, 2] > 0
        else low
    )


def audit(f):
    model = ResponseModel(f)
    for c in ["pix", "nopix"]:
        vals = []
        for i in range(len(model.eta_edges) - 1):
            for j in range(2):
                m = model.cell(c, i, j)
                assert m is not None
                r = min(
                    check(m, a, b, l, h)
                    for a, b in spans(m.uspl.t, m.plo, m.phi)
                    for l, h in spans(m.v[0].t, -m.Tlo, m.Thi)
                )
                assert np.isfinite(r) and r > 0, (i, j, r)
                vals.append((r, m.plo, m.phi))
        print(f, c, len(vals), np.min(vals, axis=0), np.max(vals, axis=0), flush=True)


if __name__ == "__main__":
    for f in sys.argv[1:]:
        audit(f)
