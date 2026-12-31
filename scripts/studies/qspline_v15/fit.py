"""Fit PR 797 low-rank models with coarser binning for the v15 sample sizes."""

from pathlib import Path
import os, sys
import numpy as np
import qspline_lowrank_model as lr
from check import check, spans, audit

out = Path(os.environ["O"])
samples = ["J", "Y", "W", "Z", "Pi", "K", "combined"]
eta = np.linspace(-2.4, 2.4, 13)
qe = np.linspace(0.5, 1.5, 2001)


extension = out / "extension"
extended = ["combined200", "K150", "Pi150", "Kquality", "Piquality"]
edges = [1, 2, 3, 4, 6, 10, 15, 20, 30, 45, 60, 81, 100, 120, 140, 150, 160, 180, 190, 200, 210]


def quality(x):
    return (x[:, 9] > 0) & (x[:, 12] >= 9) & (x[:, 10] < 0.08) & (np.abs(x[:, 11]) < 0.02)


def extra(k):
    for i, _ in enumerate((extension / f"{k}.txt").read_text().splitlines()):
        yield i, np.load(extension / f"{k}_{i:04}.npy", mmap_mode="r")


def data(k):
    if k in extended:
        if k == "combined200":
            # Shuffled W and Z manifests have the same per-production prefix.
            # Preserve file folds by using the old names for overlapping files.
            for s in "JYWZ":
                files = (out / f"{s}.txt").read_text().splitlines()
                for i, x in data(s):
                    lo = dict(J=1, Y=3, W=5, Z=5)[s]
                    yield i, x[(x[:, 0] >= lo) & (x[:, 0] < 60)]
                if s in "WZ":
                    by_file = {f: i for i, f in enumerate(files)}
                    names = (extension / f"{s}.txt").read_text().splitlines()
                    for i, x in extra(s):
                        yield by_file.get(names[i], i), x
        else:
            for i, x in extra("K" if k.startswith("K") else "Pi"):
                if k.endswith("quality"):
                    x = x[quality(x)]
                yield i, x[:, :5]
        return
    for s in ("JYWZ" if k == "combined" else [k]):
        for i, f in enumerate((out / f"{s}.txt").read_text().splitlines()):
            x = np.load(out / f"{s}_{i:04}.npy", mmap_mode="r")
            if k == "combined" and s != "J":
                x = x[x[:, 0] >= (3 if s == "Y" else 5)]
            yield i, x


def hist(k, lo, hi):
    h = np.zeros((12, 2, 2, hi - lo, len(qe) + 1), dtype="i4")
    for i, x in data(k):
        if i % 5 == 0:
            continue
        p, e, c, b, q = x.T
        ok = (p >= lo) & (p < hi) & np.isfinite(q)
        bins = (
            (np.searchsorted(eta, e[ok]) - 1),
            (c[ok] > 0).astype(int),
            b[ok].astype(int),
            p[ok].astype(int) - lo,
            np.searchsorted(qe, q[ok]),
        )
        np.add.at(h, bins, 1)
    return h


def positive(d, pk, margin):
    m = lr.CellModel(
        d["tknots"], d["V"], pk, d["U"], d["M"], *d["T"], *d["prange"], 4, d["Tcoef"], margin
    )
    return all(
        check(m, a, b, l, h) > 1e-8
        for a, b in spans(pk, m.plo, m.phi)
        for l, h in spans(m.v[0].t, -m.Tlo, m.Thi)
    )


def positive_shape(d):
    """Refit the rank-one shape with positive B-spline control increments."""
    from scipy.interpolate import BSpline
    from scipy.optimize import nnls

    v, u = d["V"][:, 0], d["U"][:, 0]
    if np.median(u) < 0:
        u *= -1
        v *= -1
    if np.any(u <= 0):
        # Reproject the positive scale on the fitted pT domain.
        grid = np.linspace(*d["prange"], 501)
        M = BSpline.design_matrix(grid, d["pk"], 3).toarray()
        if (M @ u).min() <= 0:
            target = M @ u
            lower = 0.25 * np.median(target[target > 0])
            u[:] = lower + nnls(M, np.maximum(target - lower, 0))[0]
    knots = d["tknots"]
    x = np.linspace(knots[0], knots[-1], 401)
    design = BSpline(knots, np.eye(len(v)), 5)
    mat = design(x) - design(0.0)
    # Relative error scaled to the local slope limits leverage of outliers.
    scale = np.maximum(abs(design(x, 1) @ v), abs(design(0.0, 1) @ v) * 0.2)
    step = np.tril(np.ones((len(v), len(v) - 1)), -1)
    X = (mat @ step) / scale[:, None]
    floor = 1.0e-4 * abs(design(0.0, 1) @ v)
    inc = nnls(X, (mat @ v) / scale - X.sum(axis=1) * floor)[0] + floor
    v[:] = step @ inc
    v -= design(0.0) @ v


def fit(k, inclusive=False):
    global qe
    if k in extended:
        qe = np.linspace(0.0, 2.25, 4501)
    dest = extension if k in extended else out
    lo, hi, step = dict(
        combined200=(1, 210, 15),
        K150=(1, 150, 18),
        Pi150=(1, 150, 18),
        Kquality=(1, 150, 18),
        Piquality=(1, 150, 18),
        J=(1, 24, 5),
        Y=(3, 33, 5),
        W=(4, 81, 12),
        Z=(4, 81, 12),
        Pi=(1, 100, 12),
        K=(1, 100, 12),
        combined=(1, 81, 8),
    )[k]
    pe = np.arange(lo, hi + 1, dtype=float)
    h = hist(k, lo, hi)
    print(k, "training counts", h.sum(axis=(0, 1, 3, 4)), flush=True)
    sys.argv = [
        "fit",
        "build",
        "--hist",
        "in_memory",
        "--out",
        str(out / f'{k}{os.getenv("SUFFIX","")}.npz'),
        "--alsMaxIter",
        "75",
        "--ridge",
        "0.0003",
        "--alsTol",
        "0.000001",
    ]
    args = lr.parse_args()
    args.ptLog = False
    if k == "combined200":
        args.alsMaxIter = 20
    z = dict(
        eta_edges=eta,
        pt_edges=pe,
        variants=["indep"],
        kappa_max=4.0,
        junction_margin=0.5,
        counts=h.sum(axis=-1),
        test_edges=edges if k in extended else edges[:13],
    )
    if k == "combined200":
        # Share the sparse high-pT observations at fixed |eta|. Store
        # unpooled counts for diagnostics. Never duplicate validation tracks.
        for band in range(6):
            ix = [band, 11 - band]
            h[ix, :, :, 100:] = h[ix, :, :, 100:].sum(axis=(0, 1))
    # Bound the fraction fit in sparse bins with a weak prior from the cell average.
    from scipy.special import logit
    from scipy.interpolate import BSpline

    fk = lr.PtBasis(lo, hi, step * 2, False).knots
    z["frac_pknots"] = fk
    B = BSpline.design_matrix(pe[:-1] + 0.5, fk, 3).toarray()
    frac = []
    for x in h.reshape(24, 2, hi - lo, -1):
        n = x.sum(axis=(0, 2))
        y = x[0].sum(axis=1)
        prior = (y.sum() + 1) / (n.sum() + 2)
        frac.append(logit((B.T @ y + 500 * prior) / (B.T @ n + 500)))
    z["frac_coef"] = np.reshape(frac, (12, 2, -1))
    if inclusive:
        assert k == "combined200"
        h[:, :, 1] += h[:, :, 0]
    for pix, c, r in [(1, "pix", 2 if k == "combined200" else 3), (0, "nopix", 1)]:
        if inclusive and not pix:
            # The existing reader expects both slots. They describe the same
            # pooled fit, with no interpretation as a pixel posterior.
            for key in list(z):
                if "pix" in key:
                    z[key.replace("pix", "nopix")] = z[key]
            z["frac_coef"][:] = -100
            z["inclusive"] = True
            break
        spacing = step if pix else (50 if k == "combined200" else hi - lo)
        margin = 0.5 if pix else 0.25
        if k == "combined200" and not pix:
            margin = 0.6
        if k in extended and k != "combined200":
            margin = 0.25 if pix else 0.5
        if not pix and k in ("K", "Pi"):
            margin = 0.625
        pk = lr.PtBasis(lo, hi, spacing, False).knots
        z[c + "_pknots"] = pk
        z[c + "_junction_margin"] = margin
        z["ranks_" + c + "_indep"] = [r]
        key = c + "_indep_r" + str(r) + "_"
        cells = {}
        args.nmin = 15 if pix else 5
        args.binMinNeff = 100 if pix else 35
        args.binMinT = 0.625 if k == "Pi" and not pix else 1.0
        if k in extended:
            args.binMinNeff = 60 if pix else 25
            args.binMinT = 0.875 if pix else 0.625
            args.nmin = 8 if pix else 4
        for i, j in np.ndindex(12, 2):
            # Rare pixel-less tracks share a shape in |eta| bands over charges.
            band = min(i, 11 - i) // 2
            group = (i, j) if pix else band
            if group not in cells:
                a = (
                    h[i, j, 1]
                    if pix
                    else h[[2 * band, 2 * band + 1, 10 - 2 * band, 11 - 2 * band], :, 0].sum(
                        axis=(0, 1)
                    )
                )
                prep = lr.Prep(
                    a[:, 1:-1], a[:, 1:-1], a[:, [0, -1]], pe, qe, args, 16 if pix else 64, spacing
                )
                assert prep.ok, (k, c, group, a.sum())
                assert sum(s["med"] is not None for s in prep.sources) >= 2
                for rank in range(r, 0, -1):
                    d = lr.fit_group([prep], [1], [rank], False, args, spacing)[rank]["cells"][0]
                    # The C++ junction clamp requires an upper bound >= 1.5.
                    # Join before the last fitted knot even for the short gun tail.
                    assert min(d["T"]) >= 1.5 - margin
                    d["T"] = np.maximum(d["T"], 1.5)
                    if rank == 1 and not positive(d, pk, margin):
                        print("constrained shape", k, c, group, flush=True)
                        d["pk"] = pk
                        positive_shape(d)
                    if positive(d, pk, margin):
                        break
                else:
                    raise ValueError((k, c, group, "monotonicity"))
                d["rank"] = rank
                d["nt"] = len(d["tknots"])
                d["ok"] = True
                cells[group] = d
            cells[i, j] = cells[group]
        nt = max(d["nt"] for d in cells.values())
        for field in [
            "V",
            "U",
            "T",
            "Tcoef",
            "M",
            "prange",
            "tknots",
            "ok",
            "nt",
            "nA",
            "rank",
            "chi2",
            "ndata",
        ]:
            rows = []
            for ij in np.ndindex(12, 2):
                v = np.asarray(cells[ij][field])
                if field in ["V", "U"]:
                    v = np.pad(v, ((0, nt - len(v) if field == "V" else 0), (0, r - v.shape[1])))
                if field == "tknots":
                    v = np.pad(v, (0, nt - len(v)))
                rows.append(v)
            z[key + field] = np.asarray(rows).reshape(12, 2, *rows[0].shape)
        print(c, "ranks", np.unique(z[key + "rank"], return_counts=True), flush=True)
    name = "inclusive200" if inclusive else k
    f = dest / f'{name}{os.getenv("SUFFIX","")}.npz'
    np.savez_compressed(f, **z)
    audit(f)
    validate(k, f, lo, hi)


def validate(k, f, lo, hi):
    model = lr.ResponseModel(f)
    stats = []
    tables = {}
    ts = np.array([-2.0, -1.0, 0.0, 1.0, 2.0])
    for a, j, y in np.ndindex(12, 2, 2):
        m = model.cell("pix" if y else "nopix", a, j)
        grid = np.linspace(m.plo, m.phi, 1 + int(np.ceil(200 * (m.phi - m.plo))))
        pf = m.pt_functions(grid)
        tables[a, j, y] = (grid, [m.Q(np.full(len(grid), t), pf, 0)[0] for t in ts])
    for i, x in data(k):
        if i % 5:
            continue
        p, e, c, b, q = x.T
        mask = (p >= lo) & (p < hi) & np.isfinite(q)
        p, e, c, b, q = x[mask].T
        ie = model.eta_bin(e)
        ic = (c > 0).astype(int)
        buf = np.empty_like(p)
        for a, j, y in np.ndindex(12, 2, 2):
            sel = (ie == a) & (ic == j) & (b == y)
            if not sel.any():
                continue
            grid, levels = tables[a, j, y]
            buf[sel] = sum(q[sel] > np.interp(p[sel], grid, level) for level in levels)
        stats.append(
            np.histogramdd(
                (p, b, buf),
                bins=(
                    edges if k in extended else edges[:13],
                    [-0.5, 0.5, 1.5],
                    np.arange(7) - 0.5,
                ),
            )[0]
        )
    np.save(f.with_suffix(".test.npy"), np.sum(stats, axis=0))
    print("held out", np.sum(stats, axis=(0, 1)), flush=True)


if __name__ == "__main__":
    fit((extended if "--extend" in sys.argv else samples)[int(os.environ["SLURM_ARRAY_TASK_ID"])])
