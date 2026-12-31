"""Independent validation of the isolation, displacement and track kink model."""

from pathlib import Path
import json
import numpy as np
import pandas as pd
from scipy.stats import chi2

from .strata import ETA, PT, selection
from .local import framework, region_masks
from .parent import index
from .report import plot_writer
from .differential import STYLE
from .web import table, figure

REGIONS = ("A0", "B0", "C0", "D0", "A1", "B1", "C1", "D1")
CUTS = (0.05, 0.02)
NAMES = ("heavy", "meson", "unmatched", "rest")
SEED = 261221


# Final axes: muon bin, parity, low/high mT, component, region (A0...D1).
def collect(path, out):
    path = Path(path)
    meta = json.loads(path.with_suffix(".json").read_text())
    with np.load(path) as data:
        keep = selection(data, sample="inclusive") & (data["medium"] == 1)
        v = {
            k: data[k][keep]
            for k in (
                "eta",
                "pt",
                "q",
                "fold",
                "mt",
                "bHadron",
                "cHadron",
                "mother",
                "iso",
                "dxy",
                "trkKink",
            )
        }
    cell = index(v["eta"], v["pt"], v["q"], ETA, PT, True)
    mode = np.select(
        [
            np.isin(v["mother"], [211, 321]),
            (v["bHadron"] > 0) | (v["cHadron"] > 0),
            v["mother"] == 0,
        ],
        [1, 0, 2],
        default=3,
    )
    outdata = {}
    frames = []
    by_origin = []
    origin_masks = dict(
        b=(mode == 0) & (v["bHadron"] > 0),
        c=(mode == 0) & (v["bHadron"] == 0),
        meson=mode == 1,
        unmatched=mode == 2,
        rest=mode == 3,
    )
    np.testing.assert_equal(sum(mask.astype(int) for mask in origin_masks.values()), 1)
    for cut in CUTS:
        reg = (v["trkKink"] > 20) * 4 + (v["dxy"] < cut) * 2 + (v["iso"] < 0.15)
        for origin, mask in origin_masks.items():
            m = mask & (v["mt"] >= 40)
            bins = np.bincount(cell[m] * 8 + reg[m], minlength=40 * 8).reshape(40, 8)
            by_origin.append(
                pd.DataFrame(
                    dict(
                        cut_cm=cut,
                        origin=origin,
                        cell=np.arange(40),
                        **{name: bins[:, i] for i, name in enumerate(REGIONS)},
                    )
                )
            )
        shape = (40, 2, 2, 4, 8)
        g = np.ravel_multi_index(
            (cell, v["fold"], (v["mt"] >= 40).astype(int), mode, reg), shape
        )
        n = np.bincount(g, minlength=np.prod(shape)).reshape(shape)
        assert n[:, :, 1].sum() == 628345
        assert n[:, :, 1, 1].sum() == 48518
        check = n[:, :, 1].sum(axis=(0, 1, 2))
        np.testing.assert_equal(
            check[:4] + check[4:],
            (
                [7673, 7048, 316243, 297381]
                if cut == 0.05
                else [43104, 38087, 280812, 266342]
            ),
        )
        print(cut, check, flush=True)
        outdata[cut] = n.astype(float)
        b, fold, high, s = np.indices(shape[:-1]).reshape(4, -1)
        ie = b // 5 % 4
        ip = b % 5
        desc = pd.DataFrame(
            dict(
                cut_cm=cut,
                cell=b,
                charge=2 * (b // 20) - 1,
                eta_lo=ETA[ie],
                eta_hi=ETA[ie + 1],
                pt_lo=PT[ip],
                pt_hi=PT[ip + 1],
                odd=fold,
                high_mt=high,
                origin=np.array(NAMES)[s],
            )
        )
        frames.append(
            pd.concat([desc, pd.DataFrame(n.reshape(-1, 8), columns=REGIONS)], axis=1)
        )
    pd.concat(frames, ignore_index=True).to_csv(out / "counts.csv", index=False)
    pd.concat(by_origin, ignore_index=True).to_csv(out / "origins.csv", index=False)
    return outdata, meta


def grouped(n, method):
    # Never drop candidates from the default fit. Only training uses labels.
    a, b, c, d = np.moveaxis(n, -2, 0)
    if method == "resolved":
        return np.stack([a, b], axis=-2)
    if method == "light":
        return np.stack([a, b + c + d], axis=-2)
    return np.stack([a + c + d, b], axis=-2)


def templates(train, method="main", smooth=0.5):
    """Each component receives one common small-dxy and isolation tilt in the fit."""
    t = train + smooth
    if method == "unit":
        t[..., 0, 3] = t[..., 0, 1] * t[..., 0, 2] / t[..., 0, 0]
    if method != "bothK":
        t[..., 1, 3] = t[..., 1, 7] * t[..., 1, 2] / t[..., 1, 6]
    return t / (t[..., 2:3] + t[..., 6:7])


def profile(t, n, seven):
    """Closed-form Poisson profile over normalization and two shared log tilts.

    For fixed light fraction in C, each A,B,C,D pair has fixed kink
    proportions. With six controls all three pair totals are free. With
    seven, fit the observed 2x2 margins using only D1 in the D corner.
    n contains only controls, with zeros in all hidden regions.
    """
    a, b, c = np.moveaxis(n[..., :3] + n[..., 4:7], -1, 0)
    ga, gb, gc = np.moveaxis(t[..., :3] + t[..., 4:7], -1, 0)
    if seven:
        # Fit m_A(x) with m_A m_D1 = r m_B m_C, keeping margins fixed.
        r = ga * t[..., 7] / (gb * gc)
        u, v = a + b, a + c
        linear = n[..., 7] - a + r * (u + v)
        root = np.sqrt(linear**2 + 4 * (1 - r) * r * u * v)
        x = np.where(
            linear >= 0,
            2 * r * u * v / np.where(linear >= 0, root + linear, 1.0),
            (root - linear) / (2 * np.where(linear < 0, 1 - r, 1.0)),
        )
        a, b, c = x, u - x, v - x
    sa, sb, sc = a / ga, b / gb, c / gc
    return np.stack([sa, sb, sc, sb * sc / sa], axis=-1)


def fit(training, obs, seven, method="main", smooth=0.5, diagnostics=False):
    """Predict the two D regions using *only* six or seven observed controls."""
    idx = [0, 1, 2, 4, 5, 6] + ([7] if seven else [])
    assert obs.shape[-1] == len(idx)
    n = np.zeros((*obs.shape[:-1], 8))
    n[..., idx] = obs
    t = templates(training, method, smooth)
    h, l = t[..., 0, :], t[..., 1, :]
    diff = l - h
    keep = np.ones(8)
    keep[3] = 0
    if not seven:
        keep[7] = 0

    def solve(f):
        z = h + f[..., None] * diff
        scale = profile(z, n, seven)
        scale = np.concatenate([scale, scale], axis=-1)
        return z, scale

    def grad(f):
        z, scale = solve(f)
        return np.sum(diff * (n / z - keep * scale), axis=-1)

    lo = np.zeros(n.shape[:-1])
    hi = np.ones_like(lo)
    # Check the resulting maximum independently on a grid for every data fit.
    for _ in range(34):
        f = (lo + hi) * 0.5
        pos = grad(f) > 0
        lo, hi = np.where(pos, f, lo), np.where(pos, hi, f)
    f = (lo + hi) * 0.5
    f = np.where(lo == 0, 0.0, np.where(hi == 1, 1.0, f))
    z, scale = solve(f)
    mu = z * scale
    assert np.isfinite(mu).all() and np.min(mu) > 0
    if diagnostics:

        def dev(p):
            return 2 * np.sum(
                keep * (p - n) + n * np.log(np.where(n > 0, n, 1.0) / p), axis=-1
            )

        stat = dev(mu)
        for x in np.linspace(0, 1, 101):
            zz, ss = solve(np.full_like(f, x))
            assert np.all(dev(zz * ss) + 1.0e-6 >= stat)
        return (
            mu,
            f,
            stat,
            np.stack(
                [(1 - f[..., None]) * h * scale, f[..., None] * l * scale], axis=-2
            ),
        )
    return mu


def run(args, outdir):
    out = Path(outdir)
    cubes, meta = collect(args.infile, out)
    frames = study(cubes, out)
    frames["resampling"] = resample(cubes, out)
    meta.update(seed=SEED, n_resamples=1000)
    save, meta = plot_writer(args, out, meta)
    draw(args, frames, save)
    report(out, frames, meta)


def split(x, method):
    """x has shape (..., parity, mT, source, region)."""
    val = x[..., 1, :, :]
    if method == "inclusive":
        val = x.sum(axis=-3)
        train = val[..., ::-1, :, :]
    elif method == "low":
        train = x[..., 0, :, :].sum(axis=-3, keepdims=True)
        val = val.sum(axis=-3, keepdims=True)
    elif method == "matched":
        train = val[..., ::-1, :, :]
    else:
        train = x.sum(axis=-3)[..., ::-1, :, :]
    return train, val


def evaluate(x, method, seven, diagnostics=False):
    train, val = split(x, method)
    obs = val.sum(axis=-2)
    if method in ("simple", "corrected"):
        # D0 uses the low-kink plane. The full target uses the merged table.
        if not seven:
            obs = obs[..., :4] + obs[..., 4:]
        if method == "simple":
            obs = obs.sum(axis=-2, keepdims=True)
        pred = obs[..., 1] * obs[..., 2] / obs[..., 0]
        if method == "corrected":
            teach = train.sum(axis=-2)
            if not seven:
                teach = teach[..., :4] + teach[..., 4:]
            pred *= teach[..., 0] * teach[..., 3] / (teach[..., 1] * teach[..., 2])
        return pred.sum(axis=-1)
    if method in ("oracle", "oracleK"):
        if method == "oracle":
            val = val.sum(axis=-3, keepdims=True)
        h, l = np.moveaxis(val, -2, 0)
        p = h[..., 1] * h[..., 2] / h[..., 0]
        if method == "oracleK":
            a, b, c, d = np.moveaxis(train[..., 0, :4], -1, 0)
            p *= a * d / (b * c)
        return (p + l[..., 7] * l[..., 2] / l[..., 6]).sum(axis=-1)
    idx = [0, 1, 2, 4, 5, 6] + ([7] if seven else [])
    # No observed D values reach the profiled likelihood or initialization.
    fitted = fit(
        train,
        obs[..., idx],
        seven,
        method,
        0.1 if method == "smooth" else 0.5,
        diagnostics,
    )
    if diagnostics:
        return fitted
    return fitted.sum(axis=-2)[..., [3, 7]]


def perturb(n):
    """Symmetric derivatives with respect to every independent Poisson count."""
    basis = np.eye(64).reshape(64, 1, 2, 2, 2, 8)
    step = 0.001
    return np.concatenate([n[None], n + step * basis, n - step * basis]), step


def summarize(pred, truth, n, step, info, summary, cells):
    """Joint propagation including signals used in the other fold's calibration."""
    grad = lambda x: (x[1:65] - x[65:]) / (2 * step)
    dp, dt = grad(pred), grad(truth)
    wt = n.reshape(40, -1).T

    def variance(r):
        return np.sum(wt * (dp - r * dt) ** 2, axis=0)

    p = pred[0]
    t = truth[0]
    ratio = p / t
    sigma = np.sqrt(variance(ratio)) / t
    # The null contrast P-D uses its own variance. The cells are disjoint.
    pull = (p - t) / np.sqrt(variance(1.0))
    for group, sel in region_masks(40).items():
        d = t[sel].sum()
        r = p[sel].sum() / d
        stat = np.sum(pull[sel] ** 2)
        summary.append(
            dict(
                **info,
                region=group,
                pred=p[sel].sum(),
                truth=int(d),
                bias=100 * (r - 1),
                err=100 * np.sqrt(variance(r)[sel].sum()) / d,
                chi2=stat,
                dof=int(sel.sum()),
                pvalue=chi2.sf(stat, sel.sum()),
            )
        )
    cells.append(
        pd.DataFrame(
            dict(
                **info,
                cell=np.arange(40),
                truth=t.astype(int),
                pred=p,
                bias=100 * (ratio - 1),
                err=100 * sigma,
                pull=pull,
            )
        )
    )


def verify_fit(train, val, fitinfo, seven, method, cut, records):
    mu, f, stat, comp = fitinfo
    controls = val.sum(axis=-2).copy()
    controls[..., 3] = 0
    if not seven:
        controls[..., 7] = 0
    m = mu.copy()
    m[..., 3] = 0
    if not seven:
        m[..., 7] = 0
    for region in [[0, 1, 4, 5], [0, 2, 4, 6], list(range(8))]:
        np.testing.assert_allclose(
            m[..., region].sum(axis=-1), controls[..., region].sum(axis=-1), rtol=1e-9
        )
    # Ensure both component ABCD equations hold on the latent fitted counts.
    h, l = np.moveaxis(comp, -2, 0)
    a, b, c, d = np.moveaxis(
        templates(train, method, 0.1 if method == "smooth" else 0.5)[..., 0, :4], -1, 0
    )
    np.testing.assert_allclose(
        h[..., 0] * h[..., 3],
        a * d / (b * c) * h[..., 1] * h[..., 2],
        rtol=1.0e-9,
        atol=1.0e-7,
    )
    if method != "bothK":
        np.testing.assert_allclose(
            l[..., 3] * l[..., 6], l[..., 2] * l[..., 7], rtol=1.0e-9, atol=1.0e-7
        )
    for fold in range(mu.shape[1]):
        cols = {}
        for j, k in enumerate(REGIONS):
            cols["obs_" + k] = val[:, fold, :, j].sum(axis=-1).astype(int)
            cols["fit_" + k] = mu[:, fold, j]
            cols["light_" + k] = l[:, fold, j]
        records.append(
            pd.DataFrame(
                dict(
                    cut_cm=cut,
                    controls=7 if seven else 6,
                    method=method,
                    cell=np.arange(40),
                    test_fold=fold if method != "low" else -1,
                    light_in_C=f[:, fold],
                    boundary=(f[:, fold] == 0) | (f[:, fold] == 1),
                    deviance=stat[:, fold],
                    **cols,
                )
            )
        )


def study(cubes, out):
    rows, cells, records, tables = [], [], [], []
    for cut, full in cubes.items():
        n = grouped(full, "main")
        raw = n[:, :, 1].sum(axis=(1, 2))
        truth = n[:, :, 1].sum(axis=1)
        tables.extend(
            [
                raw[:, :4],
                raw[:, :4] + raw[:, 4:],
                truth[:, 0, :4],
                truth[:, 1, [6, 7, 2, 3]],
            ]
        )
        for method in (
            "simple",
            "corrected",
            "oracle",
            "oracleK",
            "main",
            "unit",
            "bothK",
            "matched",
            "low",
            "resolved",
            "light",
            "smooth",
            "inclusive",
        ):
            print(cut, method, flush=True)
            n = grouped(full, method)
            x, step = perturb(n)
            t = split(x, method)[1].sum(axis=(2, 3))
            for seven in (True, False):
                if not seven and method in ("oracle", "oracleK"):
                    continue
                pred = evaluate(x, method, seven)
                info = dict(cut_cm=cut, method=method, controls=7 if seven else 6)
                if pred.ndim == 3:
                    fitted = evaluate(n, method, seven, True)
                    verify_fit(*split(n, method), fitted, seven, method, cut, records)
                    if method == "main":
                        # Keep each direction for a strictly one-way check.
                        for parity in (0, 1):
                            fmethod = f"test{parity}"
                            v = x[:, :, :, 1].sum(axis=3)
                            train = x.sum(axis=-3)[:, :, 1 - parity]
                            idx = [0, 1, 2, 4, 5, 6] + ([7] if seven else [])
                            target = [3] if seven else [3, 7]
                            pa = fit(train, v[:, :, parity, :][..., idx], seven)
                            np.testing.assert_allclose(pa[0], fitted[0][:, parity])
                            summarize(
                                pa[..., target].sum(axis=-1),
                                v[:, :, parity, :][..., target].sum(axis=-1),
                                n,
                                step,
                                dict(
                                    **{**info, "method": fmethod},
                                    target="D0" if seven else "sum",
                                ),
                                rows,
                                cells,
                            )
                    if not seven:
                        for j, label in enumerate(["D0", "D1"]):
                            summarize(
                                pred[:, :, j],
                                t[:, :, 3 + j * 4],
                                n,
                                step,
                                dict(**info, target=label),
                                rows,
                                cells,
                            )
                    pred = pred[:, :, 0] if seven else pred.sum(axis=-1)
                target = "D0" if seven else "sum"
                summarize(
                    pred,
                    t[:, :, 3] if seven else t[:, :, 3] + t[:, :, 7],
                    n,
                    step,
                    dict(**info, target=target),
                    rows,
                    cells,
                )
    framework(tables)
    frames = dict(
        summary=pd.DataFrame(rows),
        cells=pd.concat(cells, ignore_index=True),
        fits=pd.concat(records, ignore_index=True),
    )
    for k, z in frames.items():
        z.to_csv(out / (k + ".csv"), index=False, float_format="%.11g")
    return frames


def resample(cubes, out):
    """Bootstrap disjoint low/high × parity × source × kinematic × ABCD counts.

    Draw each count once per replica and reuse it in the opposite training
    fold. Compare to single-component corrected ABCD with the same draws.
    """
    rng = np.random.default_rng(SEED)
    rows = []
    for cut, full in cubes.items():
        print("Poisson resampling", cut, flush=True)
        n = grouped(full, "main")
        draws = [n[None]]
        for _ in range(20):
            draws.append(rng.poisson(n, size=(50, *n.shape)).astype(float))
        for seven in [False, True]:
            outrows = []
            for x in draws:
                y = x[:, :, :, 1].sum(axis=(2, 3))
                p = evaluate(x, "main", seven)
                truth = y[:, :, 3] if seven else y[:, :, 3] + y[:, :, 7]
                p = p[:, :, 0] if seven else p.sum(axis=-1)
                ref = evaluate(x, "corrected", seven)
                outrows.append(np.stack([p, ref, truth], axis=2))
            vals = np.concatenate(outrows)
            for area, mask in region_masks(40).items():
                p, ref, t = vals[:, mask].sum(axis=1).T
                bias = 100 * (p / t - 1)
                diff = 100 * (p - ref) / t
                rows.append(
                    dict(
                        cut_cm=cut,
                        controls=7 if seven else 6,
                        region=area,
                        bias=bias[0],
                        bootstrap_se=bias[1:].std(ddof=1),
                        bootstrap_shift=bias[1:].mean() - bias[0],
                        delta=diff[0],
                        delta_se=diff[1:].std(ddof=1),
                    )
                )
    frame = pd.DataFrame(rows)
    frame.to_csv(out / "resampling.csv", index=False, float_format="%.11g")
    return frame


def draw(args, frames, save):
    import matplotlib.pyplot as plt
    from .parent import pair

    rows = frames["summary"].set_index(
        ["cut_cm", "method", "controls", "target", "region"]
    )
    fig, axes = pair(args, top=0.8, bottom=0.15, left=0.186, space=0.14)
    axes[1].set_title(
        r"QCD   /   $m_\mathrm{T}\geq40$ GeV    (13 TeV)",
        loc="right",
        fontsize=16,
        pad=10,
    )
    keys = [
        ("simple", 6, "sum", "Simple ABCD"),
        ("unit", 6, "sum", "Two sources, K = 1"),
        ("corrected", 6, "sum", "Corrected ABCD"),
        ("main", 6, "sum", "Two sources"),
        ("low", 6, "sum", "Low to high"),
        ("matched", 6, "sum", "High to high"),
    ]
    y = np.arange(len(keys))[::-1]
    for j, (ax, cut) in enumerate(zip(axes, CUTS)):
        ax.grid(axis="x", alpha=0.2)
        ax.axvline(0, color="k", lw=1)
        ax.axhline(1.5, color=".5", lw=1, ls="--")
        for region, lab, color, marker, dy in [
            ("all", "All η", "black", "o", 0.0),
            ("central", r"$|\eta^\mu|<1.2$", "tab:blue", "s", 0.20),
            ("forward", r"$1.2\leq |\eta^\mu|<2.4$", "tab:red", "^", -0.20),
        ]:
            z = [rows.loc[cut, m, n, t, region] for m, n, t, label in keys]
            ax.errorbar(
                [r.bias for r in z],
                y + dy,
                xerr=[r.err for r in z],
                color=color,
                fmt=marker,
                ms=7,
                capsize=3,
                lw=1.6,
                label=lab,
            )
        ax.text(
            0.97,
            0.96,
            rf"$|d_{{xy}}^{{\mathrm{{BS}}}}| < {cut:.3f}$ cm",
            transform=ax.transAxes,
            ha="right",
            va="top",
            fontsize=17,
        )
        ax.set_xlim(-31, 30)
        ax.set_ylim(-0.6, len(keys) + 0.05)
        ax.set_yticks(y, [k[3] if not j else "" for k in keys])
        ax.yaxis.set_minor_locator(plt.NullLocator())
        ax.tick_params(axis="y", length=0, pad=8, labelsize=15)
        ax.tick_params(axis="x", labelsize=15)
        ax.set_xlabel("Prediction / truth − 1   (%)", fontsize=18)
    fig.legend(
        *axes[0].get_legend_handles_labels(),
        frameon=False,
        loc="upper center",
        ncols=3,
        fontsize=16,
    )
    save(fig, "estimates")

    fig, axes = pair(args, top=0.80, bottom=0.2, left=0.10, space=0.18)
    axes[1].set_title(
        r"QCD   /   $m_\mathrm{T}\geq40$ GeV    (13 TeV)",
        loc="right",
        fontsize=16,
        pad=10,
    )
    f = frames["cells"]
    g = f[(f.controls == 6) & (f.target == "sum") & (f.method == "main")]
    for ax, cut in zip(axes, CUTS):
        z = g[g.cut_cm == cut].sort_values("cell")
        x = np.arange(40)
        ax.axhspan(-2, 2, color=".94")
        ax.axhline(0, color="black", lw=1)
        for i in [5, 10, 15, 20, 25, 30, 35]:
            ax.axvline(
                i - 0.5, lw=1.4 if i == 20 else 0.7, color=".4" if i == 20 else ".75"
            )
        for j, (label, color, marker) in enumerate(
            [
                (r"$|\eta^\mu|<1.2$", "tab:blue", "s"),
                (r"$1.2\leq |\eta^\mu|<2.4$", "tab:red", "^"),
            ]
        ):
            sel = region_masks(40)[["central", "forward"][j]]
            ax.plot(
                x[sel],
                z.pull.to_numpy()[sel],
                ls="none",
                marker=marker,
                color=color,
                ms=7,
                label=label,
            )
        ax.set_xticks(np.arange(2, 40, 5), [r"$-F$", r"$-C$", r"$+C$", r"$+F$"] * 2)
        ax.xaxis.set_minor_locator(plt.NullLocator())
        ax.tick_params(axis="x", length=0, pad=6)
        ax.set_ylabel("(Prediction − truth) / σ", fontsize=18)
        ax.set_xlim(-0.5, 39.5)
        ax.set_ylim(-5.5, 6)
        ax.text(
            0.5,
            0.965,
            rf"$|d_{{xy}}^{{\mathrm{{BS}}}}| < {cut:.3f}$ cm",
            ha="center",
            va="top",
            transform=ax.transAxes,
            fontsize=16,
            bbox=dict(fc="white", ec="none", pad=1.5),
        )
        ax.text(
            0.25, -0.14, r"$\mu^-$", transform=ax.transAxes, ha="center", fontsize=19
        )
        ax.text(
            0.75, -0.14, r"$\mu^+$", transform=ax.transAxes, ha="center", fontsize=19
        )
    fig.legend(
        *axes[0].get_legend_handles_labels(),
        frameon=False,
        loc="upper center",
        ncols=2,
        fontsize=16,
    )
    save(fig, "pulls")


def anatomy(out):
    origins = pd.read_csv(out / "origins.csv")
    sub = []
    for cut in CUTS:
        g = origins[origins.cut_cm == cut]
        labels = ["b", "c", "meson", "unmatched", "rest"]
        x = np.stack([g[g.origin == s][list(REGIONS)].values for s in labels])
        flags = np.arange(8)
        ind = np.stack([flags % 2, flags % 4 < 2, flags >= 4], axis=1)
        for name, arr in [(s, x[i]) for i, s in enumerate(labels)] + [
            ("heavy", x[0] + x[1]),
            ("other", x.sum(axis=0) - x[2]),
            ("all", x.sum(axis=0)),
        ]:
            # Within-bin correlations use the summed covariance after removing
            # each muon bin's mean for each binary pass indicator.
            centered = (
                ind[None, :, :]
                - (arr @ ind / arr.sum(axis=1, keepdims=True))[:, None, :]
            )
            cov = np.einsum("ij,ija,ijb->ab", arr, centered, centered)
            sd = np.sqrt(np.diag(cov))
            corr = cov / np.outer(sd, sd)
            sub.append(
                dict(
                    cut_cm=cut,
                    source=name,
                    iso_displaced=corr[0, 1],
                    iso_kink=corr[0, 2],
                    displaced_kink=corr[1, 2],
                )
            )
    corr = pd.DataFrame(sub)
    corr.to_csv(out / "correlations.csv", index=False, float_format="%.10g")

    def region_table(cut):
        g = origins[origins.cut_cm == cut].groupby("origin")[list(REGIONS)].sum()
        rows = []
        for k in REGIONS:
            t = g[k].sum()
            rows.append([k, f"{t:,}", *[f"{g.loc[j,k]/t:.1%}" for j in labels]])
        return table(
            ["Region", "Events", "b", "c, no b", "π/K", "Unmatched", "Other"], rows
        )

    corrows = [
        [
            f"{r.cut_cm:.3f}",
            r.source,
            f"{r.iso_displaced:+.4f}",
            f"{r.iso_kink:+.4f}",
            f"{r.displaced_kink:+.4f}",
        ]
        for r in corr.itertuples()
        if r.source in ("b", "c", "meson", "unmatched", "all")
    ]
    return (
        region_table(0.05),
        region_table(0.02),
        table(
            [
                "Cut (cm)",
                "Source",
                "Isolation × displaced",
                "Isolation × kink",
                "Displaced × kink",
            ],
            corrows,
        ),
    )


def report(out, frames, meta):
    q = frames["summary"].set_index(
        ["cut_cm", "method", "controls", "target", "region"]
    )
    boot = frames["resampling"]

    def pm(x):
        return f"{x.bias:+.2f} ± {x.err:.2f}%"

    def get(cut, key="main", k=6, target="sum"):
        return [q.loc[cut, key, k, target, r] for r in ("all", "central", "forward")]

    def comparison(entries):
        rows = []
        for cut in CUTS:
            for label, key, k, target in entries:
                a, b, c = get(cut, key, k, target)
                rows.append([f"{cut:.3f}", label, pm(a), pm(b), pm(c), f"{a.chi2:.1f}"])
        return table(
            ["Cut (cm)", "Estimate", "Overall", "Central", "Forward", "χ² / 40 bins"],
            rows,
        )

    def six(keys):
        return comparison([(lab, key, 6, "sum") for lab, key in keys])

    baseline = six(
        [
            ("Simple ABCD", "simple"),
            ("Two sources, K = 1", "unit"),
            ("Corrected ABCD", "corrected"),
            ("Two sources, corrected", "main"),
        ]
    )
    checks = six(
        [
            ("All → all", "inclusive"),
            ("All → high", "main"),
            ("Low → high", "low"),
            ("High → high", "matched"),
        ]
    )
    variants = six(
        [
            ("Even → odd", "test1"),
            ("Odd → even", "test0"),
            ("π/K and heavy only", "resolved"),
            ("Unresolved with π/K", "light"),
            ("Both K from MC", "bothK"),
            ("Smaller pseudocount", "smooth"),
        ]
    )
    parts = comparison(
        [
            ("Six controls, D₀", "main", 6, "D0"),
            ("Six controls, D₁", "main", 6, "D1"),
            ("Seven controls, D₀", "main", 7, "D0"),
            ("Truth split, K = 1", "oracle", 7, "D0"),
            ("Truth split, corrected", "oracleK", 7, "D0"),
        ]
    )
    counts = []
    for cut in CUTS:
        for k, lab, target in [(6, "D₀ + D₁", "sum"), (7, "D₀", "D0")]:
            a, b, c = get(cut, "main", k, target)
            counts.append(
                [
                    f"{cut:.3f}",
                    lab,
                    f"{a.pred:,.0f}",
                    f"{a.truth:,}",
                    pm(a),
                    pm(b),
                    pm(c),
                ]
            )
    headline = table(
        ["Cut (cm)", "Hidden", "Prediction", "Truth", "Overall", "Central", "Forward"],
        counts,
    )
    btable = table(
        [
            "Cut (cm)",
            "Controls",
            "Bootstrap σ",
            "Mean shift",
            "Change vs corrected ABCD",
        ],
        [
            [
                f"{r.cut_cm:.3f}",
                r.controls,
                f"{r.bootstrap_se:.2f}",
                f"{r.bootstrap_shift:+.2f}",
                f"{r.delta:+.2f} ± {r.delta_se:.2f}",
            ]
            for r in boot.itertuples()
            if r.region == "all"
        ],
    )
    t50, t20, cor = anatomy(out)
    links = " · ".join(
        f'<a href="{k}.csv">{label}</a>'
        for k, label in [
            ("summary", "Results"),
            ("cells", "40-bin predictions"),
            ("counts", "Training and test counts"),
            ("fits", "Fitted yields"),
            ("origins", "Composition"),
            ("correlations", "Correlations"),
            ("resampling", "Resampling"),
        ]
    )
    page = f"""<!doctype html><html lang="en"><meta charset="utf-8">
<meta name="viewport" content="width=device-width,initial-scale=1">
<title>Eight-region QCD closure</title>{STYLE}<main>
<div class="kicker">CMS SIMULATION &nbsp; / &nbsp; 2016 POSTVFP &nbsp; / &nbsp; 21 DEC 2026</div>
<h1>Does the eight-region estimate close?</h1>
<p class="lead"><strong>No, for the high-m<sub>T</sub> W selection with an inclusive calibration.</strong>
At 0.020 cm the corrected two-source prediction is 1.61% high overall and 4.36% high forward.
At the nominal 0.050 cm boundary it is 6.11% high overall. The separation reduces the large
opposite-sign biases seen in simple ABCD only when a correction is applied.</p>
<p><a href="#fit">Fit definition</a> · <a href="#compare">Method comparison</a> ·
<a href="#transfer">Changing m<sub>T</sub></a> · <a href="#composition">Composition</a> ·
<a href="#errors">Statistics and downloads</a></p>
<h2>Predictions from held-out events</h2>
<p>Each fit uses only the mixed control counts in its validation half at m<sub>T</sub> ≥ 40 GeV.
The other half supplies the simulation calibration at all m<sub>T</sub>. The two halves then exchange
roles. Predictions are summed before forming the bias, 100 × (prediction / truth − 1).
Central means |η| &lt; 1.2. Forward means 1.2 ≤ |η| &lt; 2.4.</p>
{headline}
<p>Six controls predict both isolated small-displacement regions. This tests the signal selection without any
kink cut. Seven controls predict only D₀, using D₁ as input. The two tests share events and have
different targets. All quoted uncertainties are statistical.</p>
<h2 id="fit">How the model is constrained</h2>
<p>The eight regions use vertex-agnostic relative PF isolation in a 0.4 cone, beam-spot |d<sub>xy</sub>|
and Muon_trkKink. Medium ID applies throughout. The displacement boundary t is either 0.050 cm or 0.020 cm.
The second-muon veto stays fixed. All eight regions are evaluated for each charge, four signed η intervals
and five p<sub>T</sub> intervals.</p>
{table(["Displacement","Kink","Isolation ≥ 0.15","Isolation &lt; 0.15"],[
    ["t ≤ |dxy| &lt; 0.15 cm","≤ 20","A₀","B₀"],["|dxy| &lt; t","≤ 20","C₀","D₀"],
    ["t ≤ |dxy| &lt; 0.15 cm","&gt; 20","A₁","B₁"],["|dxy| &lt; t","&gt; 20","C₁","D₁"]])}
<p>The eight counts alone do not determine two arbitrary sources once the targets are hidden.
The tested model uses two MC templates. L contains charged π/K parents. H contains all remaining QCD,
mostly b and charm, retaining unmatched and other candidates. Generator labels are available only
in training and in diagnostic comparisons. Each training count receives 0.5 before forming ratios.</p>
<p>For the H template, K<sub>H</sub> = A₀D₀/(B₀C₀) comes from training. For L, K<sub>L</sub> = 1.
The fitted component counts obey both proposed equations.</p>
<ul><li>H uses D₀ = K<sub>H</sub> B₀ C₀ / A₀.</li><li>L uses D₀ = D₁ C₀ / C₁.</li></ul>
<p>For each muon bin the independent Poisson means are
<strong>μᵣ = (h Hᵣ + ℓ Lᵣ) × u<sup>small</sup> × v<sup>isolated</sup></strong>.
The exponents are binary indicators. Four nonnegative parameters float in each bin, the two source
normalizations h and ℓ and shared factors u and v for small displacement and isolation.
These factors preserve the equations above. The templates constrain relative kink rates and the
differences in how the sources populate the controls. The model assumes those differences carry
over to the validation selection. No m<sub>T</sub> or W p<sub>T</sub> enters the primary calibration.</p>
<h2 id="compare">Full signal region, D₀ + D₁</h2>
{baseline}
{figure("estimates","Six-control predictions and four-region baselines. The last two rows vary the mT range used to calibrate the two-source model.")}
<p>The <a href="../261221_qcd_abcd_dxy_scan/report.html">four-region estimates</a> combine the two kink categories before
prediction. Corrected ABCD uses a K measured in the opposite event half. With both component corrections set
to one, the two-source model still has large opposite-sign central and forward errors.
With K<sub>H</sub> calibrated, the full-selection result at 0.020 cm has χ² = 73.6 for 40 bins (approximate p = 0.00094).
The aggregate discrepancy at 0.050 cm is clearer in the signed total than in the 40-bin test.</p>
{figure("pulls","Two-source residuals for the six-control fit. Each block contains five increasing muon pT bins. F and C indicate forward and central, with the sign of η. The gray band covers ±2 statistical standard deviations.")}
<h2>Does identifying the parents solve the problem?</h2>
{parts}
<p>The truth-split diagnostic uses generator labels in the validation controls, evaluating the two ABCD
equations directly in their respective sources. It tests D₀ only. A residual dependence on η remains even
with perfect labels. The two six-control rows expose the individual contributions to the full signal prediction.</p>
<h2 id="transfer">Transfer between event selections</h2>
<p>Rows give training → validation. Low means m<sub>T</sub> &lt; 40 GeV, high means m<sub>T</sub> ≥ 40 GeV.
Low → high uses all low events to train and all high events to test. Other rows use disjoint parity halves
for each prediction. The matched high → high result checks the model in a common selection and requires
a high-m<sub>T</sub> calibration. It cannot establish portability.</p>
{checks}
<p>The 0.020 cm result is compatible with closure in the inclusive sample. The forward excess appears
when the selection changes. This points to a limitation in transferring the component shapes or corrections
across m<sub>T</sub>. It does not isolate one physical cause.</p>
<details><summary>Individual folds and alternative assumptions</summary>{variants}
<p>The first two rows are the one-way validation estimates, which use fewer events than the main result.
The restricted sample keeps only π/K and identified heavy flavor. The next variation assigns unresolved candidates
to L. The last two variations use both corrections measured from MC or a 0.1 pseudocount in place of 0.5.</p></details>
<h2 id="composition">Which muons enter the eight regions?</h2>
<p>Fractions within each high-m<sub>T</sub> region sum to one before rounding. Assign the first retained non-muon
parent π± or K± first, then any open b ancestor, then charm. Unmatched candidates have no valid stable
generator muon match. See the <a href="../261221_qcd_abcd_mesons/report.html">parent-tag study</a>.</p>
<h3>Nominal boundary, 0.050 cm</h3>{t50}
<h3>Tighter boundary, 0.020 cm</h3>{t20}
<details><summary>Pairwise binary correlations within the 40 muon bins</summary>
<p>Flags are passing isolation, being displaced, and having kink &gt; 20. Subtract each bin mean
before pooling the covariances and variances. Small coefficients can still correspond to large
transfer errors, especially for rare categories.</p>{cor}</details>
<h2 id="errors">Statistical checks and downloads</h2>
<p>First-order errors propagate independent Poisson counts for each parity, low or high m<sub>T</sub>,
origin group, region and muon bin through the fits. An event can contribute to one validation fold and
the other fold's calibration. That covariance enters the error of prediction minus truth and the ratio.
The χ² column sums the 40 squared standardized differences. The comparisons overlap.</p>
<p>As an independent check, {meta['n_resamples']:,} Poisson replicas repeat the fits, preserving the same shared
counts. The last column is the paired difference in bias relative to corrected ABCD for the same target.
All entries below are in percentage points. A positive mean shift in the replicas suggests a finite-count
effect. The estimates above are left unadjusted.</p>
{btable}
<p>Unweighted 2016 postVFP QCD MC, {meta['nfiles']:,} files. Trigger-matched muons have
26 &lt; p<sub>T</sub> &lt; 56 GeV and |η| &lt; 2.4. The selection removes prompt matches, low-mass DY-like pairs,
the specified quarkonia and reconstructed low-mass dimuons. The η edges are −2.4, −1.2, 0, 1.2, 2.4 and
the p<sub>T</sub> edges are 26, 28, 30, 33, 40, 56 GeV. This QCD-only test excludes prompt subtraction
and MC modeling uncertainties.</p>
<p>{links} · <a href="provenance.json">Provenance</a></p></main></html>"""
    (out / "report.html").write_text(page)
