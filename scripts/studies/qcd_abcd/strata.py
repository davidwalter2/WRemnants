"""Simple ABCD closure in bins of q, signed eta, muon pT and reconstructed W kinematics."""

from pathlib import Path
import json
import hist
import numpy as np
import pandas as pd
from scipy.stats import fisher_exact, chi2
from wremnants.postprocessing.histselections import FakeSelectorSimpleABCD
from .measure import PT

W = {"ptW": [0, 10, 20, 30, np.inf], "mt": [40, 45, 50, 60, np.inf]}
FINE = {"ptW": [*range(0, 81, 2), np.inf], "mt": [*range(40, 95, 5), 100, 120, np.inf]}
ETA = np.array([-2.4, -1.2, 0.0, 1.2, 2.4])
NTOYS = 50000


def divide(x, y):
    return np.divide(x, y, where=y != 0, out=np.full_like(x, np.nan, dtype=float))


def selection(data, sample="signal", tag=None, dxy_max=0.15):
    take = (
        (data["prompt"] == 0)
        & (data["reco"] == 0)
        & ((data["pairs"] & 127) == 0)
        & (data["dxy"] < dxy_max)
    )
    if tag is not None:
        take &= tag
    if sample == "signal":
        take &= data["mt"] >= 40
    elif sample == "low":
        take &= data["mt"] < 40
    return take


def tabulate(
    data,
    var,
    w_edges,
    fine=False,
    sample="signal",
    tag=None,
    *,
    eta_edges=ETA,
    pt_edges=PT,
    split_charge=True,
    control_tag=None,
    dxy_max=0.15,
):
    take = selection(data, sample, tag, dxy_max)
    # WRemnants pass axes put the target at 1 and the control region at 0.
    if control_tag is None:
        sideband, values = "dxy", data["dxy"]
        xb = [0, 0.05, dxy_max]
        control, target = 1, 0
    else:
        sideband, values = "passUntagged", ~np.asarray(control_tag, dtype=bool)
        xb = [-0.5, 0.5, 1.5]
        control, target = 0, 1
    eta = np.linspace(-2.4, 2.4, 49) if fine else np.asarray(eta_edges)
    pt = np.arange(26, 57) if fine else np.asarray(pt_edges)
    axes = [
        hist.axis.Variable(edges, name=name, flow=False)
        for name, edges in [
            ("charge", [-2, 0, 2] if split_charge else [-2, 2]),
            ("eta", eta),
            ("pt", pt),
            (var, w_edges),
            (sideband, xb),
            ("relIso", [0, 0.15, np.inf]),
        ]
    ]
    h = hist.Hist(*axes, storage=hist.storage.Weight())
    h.fill(
        *(data[key][take] for key in ("q", "eta", "pt", var)),
        values[take],
        data["iso"][take],
    )
    x = h.values()
    assert x.sum() == take.sum()
    a, b, c, d = (
        x[..., i, j].astype(np.int64) for i in (control, target) for j in (1, 0)
    )
    p = divide(b * c, a)
    if sample == "signal" and tag is None and sideband == "dxy" and dxy_max == 0.15:
        assert [i.sum() for i in (a, b, c, d)] == [7673, 7048, 316243, 297381]
    if not fine:
        # Keep all four spectator axes, even when mt has a single bin.
        selector = FakeSelectorSimpleABCD(
            h,
            name_x=sideband,
            name_y="relIso",
            abcdExplicitAxisEdges={sideband: xb} if control_tag is None else {},
            smoothing_mode="binned",
            rebin_smoothing_axis=None,
            fakerate_axes=["charge", "eta", "pt", var],
        )
        result = selector.get_hist(h, is_nominal=True)
        # The public selector guards tiny denominators. Require agreement
        # everywhere it is used, and do not substitute a value for empty bins.
        np.testing.assert_allclose(result.values()[a > 1], p[a > 1])
        if sample == "signal":
            assert a.min() > 1 and b.min() > 0
    indexes = np.indices(a.shape)
    edges = np.asarray(w_edges)
    qi, ei, pi, wi = indexes
    df = pd.DataFrame(
        {
            k: v.ravel()
            for k, v in dict(
                q=qi * 2 - 1 if split_charge else np.zeros_like(qi),
                eta_lo=eta[ei],
                eta_hi=eta[ei + 1],
                pt_lo=pt[pi],
                pt_hi=pt[pi + 1],
                w_bin=wi,
                w_lo=edges[wi],
                w_hi=edges[wi + 1],
                A=a,
                B=b,
                C=c,
                D=d,
                pred=p,
            ).items()
        }
    )
    df["axis"] = var
    df["sample"] = sample
    df["region"] = np.where(np.abs(df.eta_hi + df.eta_lo) < 2.4, "central", "forward")
    a, b, c, d = [df[k].to_numpy(float) for k in "ABCD"]
    n = a + b + c + d
    # Fixed-margin conditional null: isolated displaced count B is
    # hypergeometric given total, isolated total and displaced total.
    exp = divide((a + b) * (b + d), n)
    v = divide((a + b) * (c + d) * (a + c) * (b + d), n * n * (n - 1))
    df["pull"] = divide(b - exp, np.sqrt(v))  # positive means overprediction
    df["pred_over_truth"] = divide(b * c, a * d)
    df["K"] = divide(a * d, b * c)
    df["control_total"] = a + b
    if not fine:
        assert np.min(np.stack([a, b, c, d])) > 0
        df["var_pred"] = df.pred**2 * (1 / a + 1 / b + 1 / c)
        df["ratio_se"] = df.pred_over_truth * np.sqrt(1 / a + 1 / b + 1 / c + 1 / d)
        df["p_exact"] = [
            fisher_exact([[ai, bi], [ci, di]])[1] for ai, bi, ci, di in zip(a, b, c, d)
        ]
        # Diagnostic only, not the primary estimator.
        df["finite_pred"] = c * b / (a + 1)
    return df


def summarize(t):
    d = t.D.sum()
    p = t.pred.sum()
    r = p / d
    return dict(
        cells=len(t),
        A=int(t.A.sum()),
        B=int(t.B.sum()),
        C=int(t.C.sum()),
        D=int(d),
        pred=p,
        K=d / p,
        bias=100 * (r - 1),
        err=100 * r * np.sqrt(1 / d + t.var_pred.sum() / p**2),
        finite_bias=100 * (t.finite_pred.sum() / d - 1),
        min_A=int(t.A.min()),
        min_B=int(t.B.min()),
        X2=(t.pull**2).sum(),
        n_exact_p05=(t.p_exact < 0.05).sum(),
    )


def calibrate(t, rng, ntoys):
    """Test the union of all cells and each W slice under independence.

    Conditioning on each table's margins eliminates all nuisance rates.
    Draws preserve integer counts, including zero-count cells.
    """
    scores = []
    whole = np.zeros(ntoys)
    for w, group in t.groupby("w_bin"):
        g = group[group.pull.notna()]
        a, b, c, d = (g[k].to_numpy(np.int64) for k in "ABCD")
        n = (a + b + c + d).astype(float)
        exp = (a + b) * (b + d) / n
        v = (a + b) * (c + d) * (a + c) * (b + d) / (n * n * (n - 1))
        null = np.empty(ntoys)
        for start in range(0, ntoys, 256):
            stop = min(start + 256, ntoys)
            draws = rng.hypergeometric(b + d, a + c, a + b, size=(stop - start, len(a)))
            null[start:stop] = np.sum((draws - exp) ** 2 / v, axis=1)
        scores.append(test_row(group, w, null))
        whole += null
    scores.append(test_row(t, -1, whole))
    return scores


def test_row(t, w, null):
    val = (t.pull**2).sum()

    def signed_score(g):
        a, b, c, d = (g[k].to_numpy(float) for k in "ABCD")
        n = a + b + c + d
        u = divide(b * c - a * d, n)
        v = divide((a + b) * (c + d) * (a + c) * (b + d), n * n * (n - 1))
        return np.nansum(u) / np.sqrt(np.nansum(v)) if np.nansum(v) > 0 else np.nan

    return dict(
        w_bin=w,
        cells=len(t),
        informative=int(t.pull.notna().sum()),
        X2=val,
        Z_central=signed_score(t[t.region == "central"]),
        Z_forward=signed_score(t[t.region == "forward"]),
        toys=len(null),
        n_ge=int((null >= val).sum()),
        p_cond=(1 + (null >= val).sum()) / (len(null) + 1),
        D=int(t.D.sum()),
        D_without_A=int(t.D[t.A == 0].sum()),
        D_without_both=int(t.D[(t.A == 0) | (t.B == 0)].sum()),
        D_usable=int(t.D[(t.A >= 2) & (t.B >= 1)].sum()),
        D_min10=int(t.D[(t.A >= 10) & (t.B >= 10)].sum()),
    )


def w_dependence(t):
    """Profile the four Poisson means at fixed log K in each 2x2 table.

    Compare one free offset per q/eta/pt bin to the same offsets plus
    common W-bin shifts. The four fitted means have the observed margins.
    """
    n = t[list("ABCD")].to_numpy(float)
    sign = np.array([1.0, -1.0, -1.0, 1.0])
    low = -np.minimum(n[:, 1], n[:, 2])
    high = np.minimum(n[:, 0], n[:, 3])
    base = pd.get_dummies(
        t.groupby(["q", "eta_lo", "pt_lo"]).ngroup(), dtype=float
    ).to_numpy()
    delta = pd.get_dummies(t.w_bin, drop_first=True, dtype=float).to_numpy()

    def fit(design):
        beta = np.zeros(design.shape[1])
        for _ in range(30):
            target = design @ beta
            l, r = low, high
            for _ in range(48):
                shift = (l + r) * 0.5
                mu = n - shift[:, None] * sign
                pos = np.log(mu) @ sign > target
                l, r = np.where(pos, shift, l), np.where(pos, r, shift)
            weight = 1 / (1 / mu).sum(axis=1)
            info = design.T @ (weight[:, None] * design)
            step = np.linalg.solve(info, design.T @ shift)
            if np.max(np.abs(step)) < 1e-9:
                dev = 2 * np.sum(mu - n + n * np.log(n / mu))
                return dev, beta, np.linalg.inv(info)
            beta += step
        raise RuntimeError("W dependence profile did not converge")

    dev0, _, _ = fit(base)
    dev1, coeff, cov = fit(np.column_stack([base, delta]))
    m = delta.shape[1]
    assert 0 <= dev1 <= dev0
    a = base.shape[1]
    return dict(
        dev_mu=dev0,
        ndf_mu=len(t) - a,
        dev_muW=dev1,
        ndf_muW=len(t) - a - m,
        improvement=dev0 - dev1,
        ndf=m,
        p=chi2.sf(dev0 - dev1, m),
        relative_K=[1.0, *np.exp(coeff[a:])],
        se_log_K=[0.0, *np.sqrt(np.diag(cov)[a:])],
    )


def measure_w(path, out):
    meta = json.loads(Path(path).with_suffix(".json").read_text())
    assert meta["events"] == 260892222 and meta["onia"] == [
        443,
        100443,
        553,
        100553,
        200553,
    ]
    data = dict(np.load(path))
    rng = np.random.default_rng(261221)
    result = []
    tests = []
    tables = {}
    for var, edges in W.items():
        tables[var] = tabulate(data, var, edges)
        fine = tabulate(data, var, FINE[var], fine=True)
        for tag, t, draws in [("primary", tables[var], NTOYS), ("native", fine, 2000)]:
            tests.extend(
                dict(axis=var, grid=tag, **row) for row in calibrate(t, rng, draws)
            )
        fine.to_csv(out / f"native_{var}.csv.gz", index=False, float_format="%.8g")
    tables["none"] = tabulate(data, "mt", [40, np.inf])
    tables["none"]["axis"] = "none"
    tests.extend(
        dict(axis="none", grid="primary", **row)
        for row in calibrate(tables["none"], rng, NTOYS)
    )
    # Verify all four yields in each 3D bin, not only the overall event count.
    for var in W:

        def counts(f):
            return f.groupby(["q", "eta_lo", "pt_lo"])[list("ABCD")].sum()

        pd.testing.assert_frame_equal(counts(tables[var]), counts(tables["none"]))
    low = tabulate(data, "mt", [0, 20, 40], sample="low")
    inclusive = tabulate(data, "ptW", W["ptW"], sample="inclusive")
    for t in [*tables.values(), low, inclusive]:
        for w, g in [(-1, t), *t.groupby("w_bin")]:
            for region, h in [("all", g), *g.groupby("region")]:
                for q, k in [(0, h), *h.groupby("q")]:
                    result.append(
                        dict(
                            axis=t.axis.iloc[0],
                            sample=t["sample"].iloc[0],
                            w_bin=w,
                            region=region,
                            q=q,
                            **summarize(k),
                        )
                    )
    combined = pd.concat([*tables.values(), low, inclusive], ignore_index=True)
    combined.to_csv(out / "cells.csv", index=False, float_format="%.9g")
    summary = pd.DataFrame(result)
    summary.to_csv(out / "summary.csv", index=False, float_format="%.9g")
    tests = pd.DataFrame(tests)
    tests.to_csv(out / "tests.csv", index=False, float_format="%.9g")
    trends = {var: w_dependence(tables[var]) for var in W}
    (out / "trends.json").write_text(json.dumps(trends, indent=2))
    return tables, summary, tests, meta, trends
