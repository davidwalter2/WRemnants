"""Binned WRemnants closure and paired tests for nested selections.

Rows in each count array are Bx, Ax, B, A, D, C. In the dxy test the
displaced bands are ordered far, near, target so the same WRemnants
selectors (including the order-sensitive extrapolation) apply.
"""

import csv
import json
from pathlib import Path

import hist
import numpy as np
from scipy.optimize import brentq
from scipy.stats import chi2

from wremnants.postprocessing import histselections as sel

PT = np.array([26, 28, 30, 33, 40, 56])
NAMES = ["Bx", "Ax", "B", "A", "D", "C"]
METHODS = {
    "simple": sel.FakeSelectorSimpleABCD,
    "extended1D": sel.FakeSelector1DExtendedABCD,
}


def save(path, data):
    with path.open("w", newline="") as f:
        writer = csv.DictWriter(f, fieldnames=data[0])
        writer.writeheader()
        writer.writerows(data)


def framework(n, mode, smooth=False):
    # The mt axis here encodes the three ordered regions, not physical
    # dxy edges. Reversing dxy is essential for the extended extrapolation.
    h = hist.Hist(
        hist.axis.Regular(
            n.shape[1], -2.4 if smooth else 0, 2.4, name="eta", flow=False
        ),
        hist.axis.Variable(np.arange(26, 57) if smooth else PT, name="pt", flow=False),
        *([hist.axis.Regular(2, -2, 2, name="charge", flow=False)] if smooth else []),
        hist.axis.Variable([0, 20, 40, np.inf], name="mt", flow=False),
        hist.axis.Variable([0, 0.15, np.inf], name="relIso", flow=False),
        storage=hist.storage.Weight(),
    )
    h.values()[...] = np.moveaxis(n, 0, -1).reshape(h.shape)
    h.variances()[...] = h.values()
    selector = METHODS[mode](
        h,
        ABCDmode=mode,
        smoothing_mode="full" if smooth else "binned",
        smoothing_order_spectrum=3,
        smoothing_polynomial_spectrum="chebyshev",
        rebin_smoothing_axis=None,
        global_scalefactor=1.0,
    )
    # The full log-spectrum smoothing gives zero weight to empty cells.
    with np.errstate(divide="ignore", invalid="ignore"):
        out = selector.get_hist(h, is_nominal=True)
    return out.values(), out.variances()


def smooth_errors(n, mode, repetitions=500):
    """Poisson-resample all disjoint cells and refit each spectrum.

    Independent eta slices make it safe to stack replicas on this axis.
    """
    rng = np.random.default_rng(261221)
    ratios = []
    for _ in range(repetitions // 10):
        samples = rng.poisson(n[:, None], size=(6, 10, *n.shape[1:]))
        merged = samples.reshape(6, -1, *n.shape[2:])
        pred, _ = framework(merged, mode, True)
        ratios.extend(samples[4].sum(axis=(1, 2, 3)) / pred.reshape(10, -1).sum(axis=1))
    assert np.all(np.isfinite(ratios))
    return np.std(ratios, ddof=1)


def profile(n, mode):
    """Poisson deviance for a common log(truth/prediction) across cells.

    For one constraint c.log(mu)=log(k), fitted means are n-lambda*c.
    Profile each cell by monotone bisection, then solve sum(lambda)=0.
    """
    bx, ax, b, a, d, c = n.reshape(6, -1)
    if mode == "simple":
        obs = np.array([b + bx, a + ax, d, c])
        powers = np.array([-1.0, 1.0, 1.0, -1.0])[:, None]
    else:
        obs = n.reshape(6, -1)
        powers = np.array([1.0, -1.0, -2.0, 2.0, 1.0, -1.0])[:, None]
    assert np.min(obs) > 0
    low = np.max(np.where(powers < 0, obs / powers, -np.inf), axis=0)
    high = np.min(np.where(powers > 0, obs / powers, np.inf), axis=0)

    def solve(logk):
        l, r = low, high
        for _ in range(48):
            lam = (l + r) * 0.5
            mu = obs - lam * powers
            pos = (powers * np.log(mu)).sum(axis=0) > logk
            l, r = np.where(pos, lam, l), np.where(pos, r, lam)
        return lam, mu

    def dev(logk):
        lam, mu = solve(logk)
        return 2 * np.sum(mu - obs + obs * np.log(obs / mu))

    best = brentq(lambda x: solve(x)[0].sum(), -6, 6)
    shape = dev(best)
    ndf = obs.shape[1] - 1
    return dict(
        profileK=np.exp(best),
        dev_unscaled=dev(0.0),
        dof=ndf + 1,
        p_unscaled=chi2.sf(dev(0.0), ndf + 1),
        dev_shape=shape,
        dof_shape=ndf,
        p_shape=chi2.sf(shape, ndf),
    )


def evaluate(n, mode):
    bx, ax, b, a, d, c = n
    assert (
        np.all(n > 0)
        if mode == "extended1D"
        else np.all(np.array([b + bx, a + ax, c, d]) > 1)
    )
    p, v = framework(n, mode)
    # Gradients for the covariance of the before/after comparison.
    # Check central values and statistical errors against the selectors.
    if mode == "simple":
        manual = c * (b + bx) / (a + ax)
        g = np.array([1 / (b + bx), -1 / (a + ax)] * 2 + [0 * d, 1 / c])
        # Factorial moments remove the leading finite-count ratio bias.
        finite = c * (b + bx) / (a + ax + 1)
    else:
        manual = c * (b / a) ** 2 * (ax / bx)
        g = np.array([-1 / bx, 1 / ax, 2 / b, -2 / a, 0 * d, 1 / c])
        finite = c * b * (b - 1) * ax / ((a + 1) * (a + 2) * (bx + 1))
    np.testing.assert_allclose(p, manual)
    np.testing.assert_allclose(v, (n * (g * p) ** 2).sum(axis=0))
    k = d.sum() / p.sum()
    grad = -k * g * p / p.sum()
    grad[4] = 1 / p.sum()
    err = np.sqrt((n * grad**2).sum())
    test = profile(n, mode)
    for name, axis in [("pt", 2), ("eta", 1)]:
        # Improvement when an independent normalisation is allowed per
        # projected band (the other variable stays fully differential).
        grouped = sum(
            profile(np.take(n, i, axis=axis), mode)["dev_shape"]
            for i in range(n.shape[axis])
        )
        improvement = test["dev_shape"] - grouped
        test["dev_" + name] = improvement
        test["p_" + name] = chi2.sf(improvement, n.shape[axis] - 1)
    out = dict(
        K=k,
        err=err,
        bias_pct=100 * (1 / k - 1),
        bias_err_pct=100 * err / k**2,
        pred=p.sum(),
        pred_err=np.sqrt(v.sum()),
        finiteK=d.sum() / finite.sum(),
        min_cell=int(n.min()),
        **{label: int(x.sum()) for label, x in zip(NAMES, n)},
        **test,
    )
    return out, grad, p, v


def get_counts(index, mask, shape):
    return (
        np.bincount(index[mask], minlength=np.prod(shape)).reshape(shape).astype(float)
    )


def measure(path, outdir):
    path = Path(path)
    outdir = Path(outdir)
    data = dict(np.load(path))
    meta = json.loads(path.with_suffix(".json").read_text())
    assert meta["onia"] == [443, 100443, 553, 100553, 200553]
    nev = len(data["pt"])
    dx, mt, iso, eta, pt = [data[key] for key in ("dxy", "mt", "iso", "eta", "pt")]
    fails = (iso >= 0.15).astype(np.int32)
    ip = np.searchsorted(PT, pt, side="right") - 1
    ie = (np.abs(eta.astype(float)) * 10).astype(np.int32)
    assert np.all((ie >= 0) & (ie < 24) & (ip >= 0) & (ip < 5))
    mreg = 2 * np.searchsorted([20, 40], mt, side="right") + fails
    mindex = (mreg * 24 + ie) * 5 + ip
    high = mt >= 40
    pairs = data["pairs"]
    prompt = data["prompt"] > 0
    veto = data["reco"] > 0
    dy = (pairs & 96) != 0
    onia = (pairs & 31) != 0
    bottom = (pairs >> 24) != 0
    gen_clean = ~prompt & ~onia & ~dy
    final = gen_clean & ~veto
    stages = {
        "raw": np.ones(nev, dtype=bool),
        "promptVeto": ~prompt,
        "pairOnly": ~dy & ~onia,
        "clean": gen_clean,
        "recoOnly": ~veto,
        "current": ~veto & ~prompt,
        "currentNoDY": ~veto & ~prompt & ~dy,
        "final": final,
        "keepB": ~veto & ~prompt & ~dy & (~onia | bottom),
        "legDR": ~veto & ~prompt & ((pairs >> 8) & 127 == 0),
        "legIdx": ~veto & ~prompt & ((pairs >> 16) & 127 == 0),
    }
    signal = dx < 0.05
    sources = []
    for name, flag in {
        "all": stages["raw"],
        "prompt match": prompt,
        "DY-like": dy,
        "DY-like surviving prompt veto": dy & ~prompt,
        "J/psi": (pairs & 1) != 0,
        "psi(2S)": (pairs & 2) != 0,
        "Upsilon(1S)": (pairs & 4) != 0,
        "Upsilon(2S)": (pairs & 8) != 0,
        "Upsilon(3S)": (pairs & 16) != 0,
        "onia union": onia,
        "onia with b ancestor": onia & bottom,
        "all excluded after prompt veto": ~prompt & (dy | onia),
        "remaining": gen_clean,
    }.items():
        for reco in (False, True):
            mask = flag & signal
            if reco:
                mask &= ~veto
            counts = np.bincount(mreg[mask], minlength=6)
            sources.append(
                dict(source=name, reco_veto=reco, **dict(zip(NAMES, counts)))
            )
    save(outdir / "sources.csv", sources)

    rows, cells, projections, shifts, smoothed = [], [], [], [], []
    stats = {}

    def process(stage, axis, n, modes=METHODS):
        for mode in modes:
            meas, grad, p, v = evaluate(n, mode)
            info = dict(stage=stage, axis=axis, neta=n.shape[1], method=mode)
            key = (stage, axis, n.shape[1], mode)
            stats[key] = (meas, grad, n)
            rows.append({**info, **meas})
            for i in range(n.shape[1]):
                for j in range(5):
                    cells.append(
                        dict(
                            **info,
                            eta_bin=i,
                            pt_lo=PT[j],
                            pt_hi=PT[j + 1],
                            **dict(zip(NAMES, n[:, i, j].astype(int))),
                            prediction=p[i, j],
                            prediction_sd=np.sqrt(v[i, j]),
                        )
                    )
            for var, dim in (("pt", 0), ("eta", 1)):
                ds = n[4].sum(axis=dim)
                ps = p.sum(axis=dim)
                vs = v.sum(axis=dim)
                for j, (d0, p0, v0) in enumerate(zip(ds, ps, vs)):
                    projections.append(
                        dict(
                            **info,
                            project=var,
                            bin=j,
                            D=int(d0),
                            pred=p0,
                            K=d0 / p0,
                            err=d0 / p0 * np.sqrt(1 / d0 + v0 / p0**2),
                        )
                    )

    # Uniform 0.1-wide |eta| bins, and the same events in two broad bins.
    for stage, good in stages.items():
        take = good & signal
        n = get_counts(mindex, take, (6, 24, 5))
        if stage == "promptVeto" and meta["events"] == 260892222:
            np.testing.assert_equal(
                n.sum(axis=(1, 2)), [510988, 421905, 427855, 366905, 326093, 339354]
            )
        process(stage, "mt", n)
        if stage in ("raw", "promptVeto", "clean", "current", "final"):
            process(stage, "mt", n.reshape(6, 2, 12, 5).sum(axis=2))
            if stage == "final":
                process(stage, "mt", n.reshape(6, 3, 8, 5).sum(axis=2))
            fine = hist.Hist(
                hist.axis.Regular(48, -2.4, 2.4, flow=False),
                hist.axis.Regular(30, 26, 56, flow=False),
                hist.axis.Regular(2, -2, 2, flow=False),
                hist.axis.Integer(0, 6, flow=False),
            )
            fine.fill(eta[take], pt[take], data["q"][take], mreg[take])
            nf = np.moveaxis(fine.values(), -1, 0)
            np.testing.assert_equal(nf.sum(axis=(1, 2, 3)), n.sum(axis=(1, 2)))
            for mode in METHODS:
                smooth, _ = framework(nf, mode, True)
                assert np.all(np.isfinite(smooth)) and np.all(smooth > 0)
                err = smooth_errors(nf, mode) if stage == "final" else ""
                smoothed.append(
                    dict(
                        stage=stage,
                        method=mode,
                        D=int(nf[4].sum()),
                        pred=smooth.sum(),
                        K=nf[4].sum() / smooth.sum(),
                        err=err,
                        zero_control_cells=int(np.sum(nf[[0, 1, 2, 3, 5]] == 0)),
                    )
                )

    # Thresholds in micrometres. The primary sidebands are 0.05–0.10
    # and 0.10–0.15 cm. The other settings test edge dependence.
    for cut, mid, end in [
        (500, 1000, 1500),
        (500, 750, 1000),
        (500, 750, 1500),
        (500, 1000, 2000),
        (500, 1000, 3000),
        (500, 650, 800),
        (50, 100, 150),
        (100, 200, 300),
        (150, 300, 450),
        (200, 400, 600),
        (300, 600, 900),
        (400, 800, 1200),
    ]:
        edge = np.array([cut, mid, end], np.float32) / 10000
        reg = 2 * (2 - np.searchsorted(edge, dx, side="right")) + fails
        index = (reg * 2 + ie // 12) * 5 + ip
        tag = f"dxy_{cut}_{mid}_{end}"
        for stage in (
            ("raw", "promptVeto", "clean", "current", "final")
            if cut == 500 and mid == 1000 and end == 1500
            else ("final",)
        ):
            mask = stages[stage] & high & (dx < edge[2])
            n = get_counts(index, mask, (6, 2, 5))
            process(stage, tag, n)
            if cut == 500:
                np.testing.assert_equal(n[4:], stats[stage, "mt", 2, "simple"][2][4:])
            else:
                mt_n = get_counts(mindex, stages[stage] & (dx < edge[0]), (6, 24, 5))
                mt_n = mt_n.reshape(6, 2, 12, 5).sum(axis=2)
                np.testing.assert_equal(n[4:], mt_n[4:])
                process(stage, f"mt_{cut}", mt_n)
    # Test finer binning and a PV-based variant inside the BS skim.
    for key, tag in (("dxy", "dxy_500_1000_1500"), ("pvDxy", "pv_500_1000_1500")):
        x = data[key]
        reg = 2 * (2 - np.searchsorted([0.05, 0.10, 0.15], x, side="right")) + fails
        mask = final & high & (x < 0.15)
        fine = get_counts((reg * 24 + ie) * 5 + ip, mask, (6, 24, 5))
        if key == "dxy":
            np.testing.assert_equal(fine[4:], stats["final", "mt", 24, "simple"][2][4:])
            process("final", tag, fine, ["simple"])
            process("final", tag, fine.reshape(6, 3, 8, 5).sum(axis=2))
        else:
            process("final", tag, fine.reshape(6, 2, 12, 5).sum(axis=2))
    # Differences use the common Poisson events, including those in D.
    for (stage, axis, neta, mode), (result, g, n) in stats.items():
        for before, after in [
            ("raw", "clean"),
            ("raw", "pairOnly"),
            ("raw", "final"),
            ("promptVeto", "clean"),
            ("current", "final"),
            ("currentNoDY", "final"),
            ("clean", "final"),
            ("recoOnly", "final"),
            ("current", "currentNoDY"),
        ]:
            if stage != after or (before, axis, neta, mode) not in stats:
                continue
            a, ga, na = stats[before, axis, neta, mode]
            assert np.all(na >= n) and not np.any(stages[after] & ~stages[before])
            sd = np.sqrt(np.sum(n * (g - ga) ** 2 + (na - n) * ga**2))
            shifts.append(
                dict(
                    before=before,
                    after=after,
                    axis=axis,
                    neta=neta,
                    method=mode,
                    delta_K=result["K"] - a["K"],
                    sd=sd,
                )
            )
    save(outdir / "closure.csv", rows)
    save(outdir / "cells.csv", cells)
    save(outdir / "projections.csv", projections)
    save(outdir / "paired.csv", shifts)
    save(outdir / "smoothed.csv", smoothed)
    return rows, projections, shifts, smoothed, sources, meta
