"""Local muon ABCD tests, isolation components and split-sample validation."""

import json
from pathlib import Path

import hist
import numpy as np
import pandas as pd
from scipy.stats import chi2
import matplotlib.pyplot as plt
from wremnants.postprocessing.histselections import FakeSelectorSimpleABCD
from .bottom import selections
from .parent import index, pair
from .strata import ETA, PT, selection
from .sv import efficiency, corr
from .differential import STYLE
from .web import figure, table

from .report import plot_writer

NAMES = dict(
    total="Full isolation",
    charged="Charged",
    corrected="Corrected neutral",
    raw="Neutral + photon, raw",
    hadron="Neutral hadrons",
    photon="Photons",
    cone03="Full, R = 0.3",
    ring="Charged, 0.3–0.4",
    segment="Segment compatibility",
    kink="Track kink",
    sip="SIP3D",
    trans="PV dxy significance",
    long="PV dz significance",
    medium="Fail medium ID",
    near="Near displaced band",
    anti="Restricted anti-isolation",
    reference="Small-dxy MC reference",
)
MAIN = ["total", "charged", "corrected", "raw", "hadron", "photon"]
LOCAL = ["total", "near", "anti", "medium", "segment", "kink", "sip", "trans", "long"]
WKEY = ["w0", "w1", "w2", "w3"]
GROUPS = ["all", "central", "forward"]
WLAB = ["0–10", "10–20", "20–30", "≥30"]


def inputs(path):
    path = Path(path)
    meta = json.loads(path.with_suffix(".json").read_text())
    assert meta["events"] == 260892222 and "--includeFailID" in meta["command"]
    good = dict(np.load(path))
    bad = dict(np.load(path.with_name(path.stem + "_failID.npz")))
    assert np.all(good["medium"] == 1) and np.all(bad["medium"] == 0)
    keys = [
        "q",
        "eta",
        "pt",
        "rawPt",
        "dxy",
        "iso",
        "iso03",
        "chg03",
        "chg04",
        "neu04",
        "pho04",
        "pu04",
        "segmentComp",
        "trkKink",
        "dz",
        "dzErr",
        "pvDxy",
        "dxyErr",
        "sip3d",
        "fold",
        "mt",
        "ptW",
        "medium",
    ]

    def selected(x):
        mask = selection(x, sample="inclusive")
        tags, _ = selections(x)
        return dict(sl=tags["semileptonic"][mask], **{k: x[k][mask] for k in keys})

    g, f = selected(good), selected(bad)
    data = {k: np.concatenate((g[k], f[k])) for k in g}
    meta.update(nominal=len(good["pt"]), medium_fail=len(bad["pt"]))
    return data, meta


def variables(d):
    raw = d["neu04"].astype(float) + d["pho04"]
    neutral = np.maximum(0, raw - 0.5 * d["pu04"])
    total = neutral + d["chg04"]
    np.testing.assert_array_equal(d["iso"] < 0.15, total < 0.15)
    np.testing.assert_allclose(d["iso"], total, atol=1e-6, rtol=1e-6)
    return dict(
        total=d["iso"],
        charged=d["chg04"],
        corrected=neutral,
        raw=raw,
        hadron=d["neu04"],
        photon=d["pho04"],
        cone03=d["iso03"],
        ring=np.maximum(d["chg04"] - d["chg03"], 0),
    )


def scheme(key, d, y, threshold):
    """Choose tag/control X=1, target X=0 and isolation pass Y=1."""
    med = d["medium"] > 0
    tight = d["dxy"] < 0.05
    alt = {
        "segment": d["segmentComp"] < 0.8,
        "kink": d["trkKink"] > 10,
        "sip": d["sip3d"] > 4,
        "trans": d["pvDxy"] > 4 * d["dxyErr"],
        "long": abs(d["dz"]) > 4 * d["dzErr"],
    }
    if key in alt:
        return med & tight, alt[key], y < threshold
    if key == "medium":
        return tight, ~med, y < threshold
    if key == "near":
        med &= d["dxy"] < 0.075
    if key == "anti":
        med &= d["iso"] < 0.30
    return med, ~tight, y < threshold


def counts(idx, region, mask, n=40):
    return (
        np.bincount(idx[mask] * 4 + region[mask], minlength=n * 4)
        .reshape(n, 4)
        .astype(float)
    )


def region_masks(n):
    i = np.arange(n)
    central = np.isin((i // 5) % 4, [1, 2]) if n == 40 else i < 5
    return dict(all=i >= 0, central=central, forward=~central)


def framework(tables):
    """Check every same-selection estimate with the public WRemnants selector."""
    n = np.stack(tables)
    h = hist.Hist(
        hist.axis.Integer(0, len(n), name="scenario", flow=False),
        hist.axis.Variable([-2, 0, 2], name="charge", flow=False),
        hist.axis.Variable(ETA, name="eta", flow=False),
        hist.axis.Variable(PT, name="pt", flow=False),
        hist.axis.Boolean(name="passUntagged"),
        hist.axis.Boolean(name="passIso"),
        storage=hist.storage.Weight(),
    )
    h.values()[...] = n.reshape(h.shape)
    h.variances()[...] = h.values()
    sel = FakeSelectorSimpleABCD(
        h,
        name_x="passUntagged",
        name_y="passIso",
        smoothing_mode="binned",
        rebin_smoothing_axis=None,
        fakerate_axes=["scenario", "charge", "eta", "pt"],
    )
    result = sel.get_hist(h, is_nominal=True)
    a, b, c, d = np.moveaxis(n, -1, 0)
    assert a.min() > 1 and min(b.min(), c.min(), d.min()) > 0
    p = b * c / a
    np.testing.assert_allclose(result.values().reshape(p.shape), p)
    np.testing.assert_allclose(
        result.variances().reshape(p.shape), p**2 * (1 / a + 1 / b + 1 / c)
    )


def estimate(n, scale=1, extra=0, finite_scale=1):
    a, b, c, d = n.T
    assert np.all(n > 0)
    t = d.sum()
    pred = scale * b * c / a
    var = (pred**2 * (1 / a + 1 / b + 1 / c + extra)).sum()
    r = pred.sum() / t
    var_log = (1 / n).sum(axis=1) + extra
    wald = np.sum(np.log(scale * b * c / (a * d)) ** 2 / var_log)
    return dict(
        wald=wald,
        p_wald=chi2.sf(wald, len(n)),
        A=int(a.sum()),
        B=int(b.sum()),
        C=int(c.sum()),
        D=int(t),
        pred=pred.sum(),
        bias=100 * (r - 1),
        err=100 * np.sqrt(var / t**2 + r * r / t),
        finite_bias=100 * ((finite_scale * scale * b * c / (a + 1)).sum() / t - 1),
        minAB=int(min(a.min(), b.min())),
        target_eff=t / (c + d).sum(),
    )


def diagnostics(n, meta, cells, summary):
    a, b, c, d = n.T
    rates = efficiency(a, b, c, d)
    phi = rates["phi"]
    size = n.sum(axis=1)
    ratio = b * c / (a * d)
    np.testing.assert_allclose(
        phi,
        (ratio - 1) * a * d / np.sqrt((a + b) * (c + d) * (a + c) * (b + d)),
        atol=1e-14,
    )
    q, i, j = np.indices((2, 4, 5)).reshape(3, -1)
    cells.append(
        pd.DataFrame(
            dict(
                **meta,
                region=np.where((i == 1) | (i == 2), "central", "forward"),
                q=q * 2 - 1,
                eta_lo=ETA[i],
                eta_hi=ETA[i + 1],
                pt_lo=PT[j],
                pt_hi=PT[j + 1],
                A=a,
                B=b,
                C=c,
                D=d,
                **rates,
                ratio=ratio,
                ratio_se=ratio * np.sqrt((1 / n).sum(axis=1)),
                pull=np.sqrt(size - 1) * phi,
            )
        )
    )
    for region, w in region_masks(len(n)).items():
        wt = size[w] / size[w].sum()
        summary.append(
            dict(
                **meta,
                region=region,
                **estimate(n[w]),
                gap=wt @ rates["diff_pp"][w],
                gap_err=np.linalg.norm(wt * rates["se_pp"][w]),
                rms_phi=np.sqrt(wt @ (phi[w] ** 2)),
                X2=(size[w] - 1) @ (phi[w] ** 2),
            )
        )


def portability(idx, reg, mask, even, slices, meta, rows, control, nbins=40):
    """Train using even IDs at all mT and pT(W), validate on odd IDs."""
    train = counts(idx, reg, mask & even, nbins)
    a, b, c, d = train.T
    assert np.min(train) > 1
    k = a * d / (b * c)
    vk = (1 / train).sum(axis=1)
    for i in range(nbins):
        control.append(
            dict(
                **meta,
                nbins=nbins,
                bin=i,
                A=a[i],
                B=b[i],
                C=c[i],
                D=d[i],
                odds=b[i] / a[i],
                K=k[i],
                K_se=k[i] * np.sqrt(vk[i]),
            )
        )
    for name, slice_ in slices.items():
        test = counts(idx, reg, mask & ~even & slice_, nbins)
        for region, w in region_masks(nbins).items():

            def add(method, arr, **kw):
                rows.append(
                    dict(
                        **meta,
                        nbins=nbins,
                        window=name,
                        region=region,
                        method=method,
                        **estimate(arr, **kw),
                    )
                )

            # A and B from training. Only C and D know about the validation selection.
            mix = test[w].copy()
            mix[:, :2] = train[w, :2]
            add("frozen", mix)
            if meta["key"] != "total":
                continue
            mix[:, :2] = train[w, 2:]
            add("reference", mix)
            # Only K is shared between selections in the corrected variant.
            # Use the ten-bin grid for the sparser pT(W) windows.
            if name in WKEY and nbins == 40:
                continue
            add("local", test[w])
            add(
                "corrected",
                test[w],
                scale=k[w],
                extra=vk[w],
                finite_scale=b[w] / (b[w] + 1) * c[w] / (c[w] + 1),
            )


def stress_tests(d, idx, even, high, rows):
    """Expose each calibration and high-mT validation table for reproducibility."""
    m, x, y = scheme("total", d, d["iso"], 0.15)
    reg = 2 * (~x) + y.astype(int)
    output = []
    for sample, take in [("direct", m & d["sl"]), ("clean", m)]:
        for name, train, test in [
            ("forward", even, ~even & high),
            ("reverse", ~even, even & high),
            ("low_to_high", ~high, high),
        ]:
            assert not (train & test).any()
            ref = counts(idx, reg, take & train)
            val = counts(idx, reg, take & test)
            assert min(ref.min(), val.min()) > 1
            a, b, c, d0 = ref.T
            k = a * d0 / (b * c)
            var = (1 / ref).sum(axis=1)
            u, v, w, z = val.T
            ratio = k * v * w / (u * z)
            output.append(
                pd.DataFrame(
                    dict(
                        sample=sample,
                        split=name,
                        bin=np.arange(40),
                        train_A=a,
                        train_B=b,
                        train_C=c,
                        train_D=d0,
                        K=k,
                        K_se=k * np.sqrt(var),
                        A=u,
                        B=v,
                        C=w,
                        D=z,
                        pred=ratio * z,
                        ratio=ratio,
                        ratio_se=ratio * np.sqrt(var + (1 / val).sum(axis=1)),
                    )
                )
            )
            for region, i in region_masks(40).items():
                result = estimate(
                    val[i],
                    scale=k[i],
                    extra=var[i],
                    finite_scale=b[i] / (b[i] + 1) * c[i] / (c[i] + 1),
                )
                if name == "forward":
                    match = next(
                        r
                        for r in rows
                        if r["sample"] == sample
                        and r["nbins"] == 40
                        and r["method"] == "corrected"
                        and r["region"] == region
                        and r["window"] == "high"
                    )
                    np.testing.assert_allclose(result["pred"], match["pred"])
                else:
                    rows.append(
                        dict(
                            sample=sample,
                            region=region,
                            nbins=40,
                            method=name,
                            key="total",
                            setting="fixed",
                            cut=0.15,
                            window="high",
                            **result,
                        )
                    )
    return pd.concat(output, ignore_index=True)


def measure(path, out):
    d, meta = inputs(path)
    y = variables(d)
    even = d["fold"] == 0
    high = d["mt"] >= 40
    sl = d["sl"]
    idx = index(d["eta"], d["pt"], d["q"], ETA, PT, True)
    idx10 = 5 * (abs(d["eta"]) >= 1.2).astype(int) + idx % 5
    train = sl & even & (d["dxy"] < 0.05) & (d["medium"] == 1)
    eff = np.mean(y["total"][train] < 0.15)
    thresholds = {
        key: np.quantile(iso[train], eff) if key != "total" else 0.15
        for key, iso in y.items()
    }
    meta.update(
        matched_eff=float(eff), cuts={k: float(v) for k, v in thresholds.items()}
    )
    slices = dict(inclusive=np.ones_like(sl), low=~high, high=high)
    for i, name in enumerate(WKEY):
        slices[name] = high & (np.digitize(d["ptW"], [10, 20, 30]) == i)
    cells, summary, tables, transport, control, continuous = [], [], [], [], [], []
    for key in [*y, *LOCAL[1:]]:
        v = y.get(key, y["total"])
        choices = [("fixed", 0.15)]
        if key in y:
            choices.append(("matched", thresholds[key]))
        for setting, cut in choices:
            use, x, passed = scheme(key, d, v, cut)
            reg = 2 * (~x) + passed.astype(int)
            for sample, which in [("direct", sl), ("clean", np.ones_like(sl))]:
                m = use & which
                info = dict(key=key, setting=setting, sample=sample, cut=float(cut))
                for name in ("high", "inclusive"):
                    mask = m & slices[name]
                    if setting == "matched":
                        mask &= ~even
                    n = counts(idx, reg, mask)
                    if name == "high" and setting == "fixed" and key == "total":
                        expected = (
                            [6881, 6323, 224069, 197010]
                            if sample == "direct"
                            else [7673, 7048, 316243, 297381]
                        )
                        np.testing.assert_array_equal(n.sum(axis=0), expected)
                    # The outer charged ring at 0.15 leaves a single denominator
                    # event in one high-mT bin. Test it at matched acceptance.
                    if key == "ring" and setting == "fixed" and name == "high":
                        continue
                    tables.append(n)
                    diagnostics(n, dict(**info, window=name), cells, summary)
                    if key in y and setting == "fixed" and sample == "direct":
                        z = d["dxy"][mask]
                        u = v[mask]
                        j = idx[mask]
                        continuous.append(
                            dict(
                                key=key,
                                window=name,
                                pearson=corr(z, u),
                                pearson_within=corr(z, u, j),
                                phi_within=corr(x[mask], passed[mask], j),
                            )
                        )
                if setting == "fixed" and key in (
                    "total",
                    "segment",
                    "kink",
                    "medium",
                    "charged",
                    "corrected",
                ):
                    portability(idx, reg, m, even, slices, info, transport, control)
                    if key == "total":
                        portability(
                            idx10, reg, m, even, slices, info, transport, control, 10
                        )
                if setting == "matched" and key == "photon":
                    portability(idx, reg, m, even, slices, info, transport, control)
    framework(tables)
    validation = stress_tests(d, idx, even, high, transport)
    frames = dict(
        validation=validation,
        cells=pd.concat(cells, ignore_index=True),
        summary=pd.DataFrame(summary),
        transfer=pd.DataFrame(transport),
        calibration=pd.DataFrame(control),
        correlations=pd.DataFrame(continuous),
    )
    for key, t in frames.items():
        t.to_csv(out / (key + ".csv"), index=False, float_format="%.10g")
    return frames, meta


def run(args, outdir):
    out = Path(outdir)
    frames, meta = measure(args.infile, out)
    save, meta = plot_writer(args, out, meta)
    save(component_plot(args, frames["summary"]), "components")
    save(correlation_plot(args, frames["cells"]), "correlation")
    save(transport_plot(args, frames["transfer"]), "transport")
    report(out, frames, meta)


def legend(fig, ax):
    handles, labels = ax.get_legend_handles_labels()
    fig.legend(
        handles,
        labels,
        ncol=len(labels),
        frameon=False,
        loc="upper center",
        bbox_to_anchor=(0.53, 0.995),
        fontsize=16,
    )


def component_plot(args, f):
    fig, axes = pair(args, left=0.185, space=0.18, bottom=0.16)
    for ax, setting, title in zip(
        axes, ["fixed", "matched"], ["Threshold 0.15", "Matched pass rate"]
    ):
        z = f[(f.setting == setting) & (f["sample"] == "direct") & (f.window == "high")]
        keys = ["total", "charged", "corrected", "raw", "photon", "hadron", "cone03"]
        y = np.arange(len(keys))[::-1]
        ax.axvline(0, color="black", lw=1.2)
        ax.grid(axis="x", alpha=0.2)
        for r, label, off, col, s in [
            ("central", r"$|\eta^\mu|<1.2$", 0.12, "tab:blue", "o"),
            ("forward", r"$1.2\leq |\eta^\mu|<2.4$", -0.12, "tab:red", "s"),
        ]:
            t = z[z.region == r].set_index("key").loc[keys]
            ax.errorbar(
                t.bias,
                y + off,
                xerr=t.err,
                fmt=s,
                color=col,
                ms=8,
                lw=1.6,
                capsize=3,
                label=label,
            )
        ax.text(0.04, 0.955, title, transform=ax.transAxes, fontsize=16, va="top")
        ax.set_ylim(-0.6, len(keys) + 0.25)
        ax.set_xlim(-48, 60)
        ax.set_yticks(
            y, [NAMES[k] for k in keys] if setting == "fixed" else [""] * len(keys)
        )
        ax.yaxis.set_minor_locator(plt.NullLocator())
        ax.tick_params(axis="y", length=0, labelsize=14, pad=8)
        ax.tick_params(axis="x", labelsize=15)
        ax.set_xlabel("Prediction / truth − 1   (%)", fontsize=18)
    legend(fig, axes[0])
    return fig


def correlation_plot(args, f):
    fig, axes = pair(args, left=0.09, space=0.25)
    z = f[(f.setting == "fixed") & (f["sample"] == "direct") & (f.window == "high")]
    for ax, region in zip(axes, ["central", "forward"]):
        for key, col, marker in [
            ("total", "black", "o"),
            ("charged", "tab:orange", "s"),
            ("corrected", "tab:blue", "^"),
        ]:
            g = z[(z.key == key) & (z.region == region)]
            ax.scatter(
                g.phi,
                100 * (g.ratio - 1),
                c=col,
                s=46,
                alpha=0.8,
                marker=marker,
                label=NAMES[key],
            )
        ax.set_xlabel(r"$\phi$(displaced, isolation pass)", fontsize=18)
        ax.set_xlim(-0.078, 0.078)
        ax.set_ylim(-90, 120)
        ax.axhline(0, color="black", lw=1)
        ax.axvline(0, color="black", lw=1)
        ax.text(
            0.04,
            0.95,
            region.capitalize() + " muons",
            va="top",
            transform=ax.transAxes,
            fontsize=16,
        )
        ax.tick_params(labelsize=15)
    axes[0].set_ylabel("Prediction / truth − 1  (%)", fontsize=18)
    legend(fig, axes[0])
    return fig


def transport_plot(args, f):
    fig, axes = pair(args, space=0.17)
    axes[1].set_title("QCD MC    (13 TeV)", loc="right", fontsize=16, pad=10)
    for ax, sample, title in zip(
        axes, ["direct", "clean"], ["Direct semileptonic b", "All cleaned QCD"]
    ):
        t = f[
            (f["sample"] == sample)
            & (f.nbins == 10)
            & (f.region == "all")
            & (f.key == "total")
        ]
        for off, key, label, col, s in [
            (-0.15, "frozen", "Fixed B/A", "tab:red", "s"),
            (0.0, "local", "ABCD in slice", "0.32", "D"),
            (0.15, "corrected", "ABCD in slice × fixed K", "tab:blue", "o"),
        ]:
            z = t[t.method == key].set_index("window").loc[["low", "high", *WKEY]]
            ax.errorbar(
                np.arange(len(z)) + off,
                z.bias,
                yerr=z.err,
                fmt=s,
                ms=8,
                lw=1.7,
                capsize=3,
                label=label,
                color=col,
            )
        ax.axhline(0, color="black", lw=1.1)
        ax.axvline(1.5, ymax=0.84, color="0.4", lw=1, ls="--")
        ax.set_xticks(np.arange(6), ["<40", "≥40", *WLAB])
        ax.xaxis.set_minor_locator(plt.NullLocator())
        ax.set_ylim(-28, 58)
        ax.set_xlim(-0.52, 5.52)
        ax.tick_params(labelsize=15)
        ax.text(0.04, 0.95, title, va="top", transform=ax.transAxes, fontsize=17)
        ax.text(
            0.16,
            -0.18,
            r"$m_\mathrm{T}$ (GeV)",
            ha="center",
            transform=ax.transAxes,
            fontsize=16,
        )
        ax.text(
            0.68,
            -0.18,
            r"$p_\mathrm{T}(W)$ (GeV),  $m_\mathrm{T}\geq40$ GeV",
            ha="center",
            transform=ax.transAxes,
            fontsize=16,
        )
    axes[0].set_ylabel("Prediction / truth − 1   (%)", fontsize=18)
    legend(fig, axes[0])
    return fig


def report(out, frames, meta):
    sm = frames["summary"].set_index(["key", "setting", "sample", "window", "region"])
    tr = frames["transfer"].set_index(
        ["key", "sample", "nbins", "window", "method", "region"]
    )
    corr_table = frames["correlations"].set_index(["key", "window"])

    def pct(t):
        return f"{t.bias:+.1f} ± {t.err:.1f}%"

    def main(keys, setting="fixed", sample="direct", window="high"):
        rows = []
        for k in keys:
            total, c, f = [sm.loc[(k, setting, sample, window, g)] for g in GROUPS]
            rows.append(
                [
                    NAMES[k],
                    f"{total.cut:.4f}",
                    f"{100*total.target_eff:.1f}%",
                    pct(total),
                    pct(c),
                    pct(f),
                    f"{total.rms_phi:.4f}",
                    f"{total.X2:.1f}",
                ]
            )
        return table(
            [
                "Isolation",
                "Cut",
                "Pass at small |dxy|",
                "Overall",
                "Central",
                "Forward",
                "RMS φ",
                "X² / 40 bins",
            ],
            rows,
        )

    def comparison(k, method, window="high", n=40):
        return [tr.loc[(k, s, n, window, method, "all")] for s in ("direct", "clean")]

    opts = []
    for k in LOCAL:
        x, cen, fwd = [sm.loc[(k, "fixed", "direct", "high", g)] for g in GROUPS]
        mix = sm.loc[(k, "fixed", "clean", "high", "all")]
        opts.append([NAMES[k], *(pct(t) for t in [x, cen, fwd, mix]), f"{x.X2:.1f}"])
    portability_rows = []
    for k in ["total", "segment", "kink", "medium", "charged", "corrected", "photon"]:
        direct, clean = comparison(k, "frozen")
        portability_rows.append([NAMES[k], pct(direct), pct(clean), int(direct.minAB)])
    tests = []
    for method, title in [
        ("frozen", "Fixed B/A"),
        ("reference", "Small-dxy reference"),
        ("local", "ABCD in selection"),
        ("corrected", "ABCD in selection × fixed K"),
        ("reverse", "K, reversed halves"),
        ("low_to_high", "K, low → high mₜ"),
    ]:
        for s, label in [("direct", "Direct b"), ("clean", "Cleaned QCD")]:
            full, cen, fwd = [
                tr.loc[("total", s, 40, "high", method, r)] for r in GROUPS
            ]
            tests.append(
                [
                    title,
                    label,
                    pct(full),
                    pct(cen),
                    pct(fwd),
                    f"{full.finite_bias:+.1f}%",
                    f"{full.wald:.1f}",
                    f"{full.p_wald:.2g}" if full.p_wald > 1e-99 else "&lt;1e−99",
                ]
            )
    slices = []
    for w, label in zip(
        ["low", "high", *WKEY], ["mₜ < 40", "mₜ ≥ 40", *["pₜ(W) " + k for k in WLAB]]
    ):
        a, b = comparison("total", "corrected", w, 10)
        slices.append(
            [
                label,
                pct(a),
                int(a.minAB),
                f"{a.finite_bias:+.1f}%",
                pct(b),
                int(b.minAB),
                f"{b.finite_bias:+.1f}%",
            ]
        )
    correlations = []
    for k in MAIN:
        c = corr_table.loc[(k, "high")]
        t = sm.loc[(k, "fixed", "direct", "high", "all")]
        correlations.append(
            [
                NAMES[k],
                f"{c.pearson_within:+.4f}",
                f"{c.phi_within:+.4f}",
                f"{t.rms_phi:.4f}",
                *[
                    f"{sm.loc[(k,'fixed','direct','high',r)].gap:+.2f}"
                    for r in GROUPS[1:]
                ],
            ]
        )
    links = " · ".join(f'<a href="{k}.csv">{k.capitalize()} CSV</a>' for k in frames)
    producer = "https://github.com/WMass/cmssw/blob/267efac48a26c27343fa54117e8237efc374f848/PhysicsTools/NanoAOD/plugins/MuonVtxAgnosticIsoProducer.cc#L95-L132"
    page = f"""<!doctype html><html lang="en"><meta charset="utf-8">
<meta name="viewport" content="width=device-width,initial-scale=1">
<title>Local muon sidebands and isolation components</title>{STYLE}
<main><div class="kicker">CMS SIMULATION &nbsp; / &nbsp; 2016 POSTVFP &nbsp; / &nbsp; 21 DEC 2026</div>
<h1>Can local muon sidebands predict the QCD yield across event selections?</h1>
<p class="lead"><strong>The most promising test keeps isolation and |d<sub>xy</sub>|, fixes a correction in muon bins, and measures the three sideband counts in each selection.</strong>
For direct semileptonic b decays the high-m<sub>T</sub> bias is +3.7 ± 3.2%. Freezing the entire isolation transfer factor gives +24.1 ± 1.8%.
Reversing the halves gives +6.8 ± 3.2% for direct b decays. The correction depends on QCD simulation and has yet to be validated in data.</p>
<p><a href="#iso">Isolation components</a> · <a href="#corr">Correlation</a> · <a href="#other">Other local variables</a> · <a href="#freeze">Transfer tests</a> · <a href="#files">Downloads</a></p>
<p>The default test uses unweighted direct semileptonic b decays from the <a href="../261221_qcd_abcd_b/report.html">origin study</a>. The cleaned mixture includes other QCD origins.
Each prediction uses 40 charge × signed η × muon p<sub>T</sub> cells unless indicated.
Bias is 100 × (Σ prediction / Σ truth − 1), with statistical errors. Central and forward are split at |η| = 1.2.</p>
<h2 id="iso">Which isolation component is correlated with displacement?</h2>
<p>The table uses m<sub>T</sub> ≥ 40 GeV to compare with the earlier work. No event variable defines the four ABCD regions. The displaced band is 0.05 ≤ |d<sub>xy</sub>| &lt; 0.15 cm, and the target has |d<sub>xy</sub>| &lt; 0.05 cm relative to the beam spot. The first comparison uses 0.15 for each relative isolation cut.</p>
{main(MAIN)}
<p>The <a href="{producer}">vertex-agnostic isolation producer</a> forms the full isolation from the charged term plus max(0, neutral hadrons + photons − 0.5 × pileup). All terms are already relative to the muon p<sub>T</sub>.
The raw neutral sum omits the subtraction. Reconstructing the full cut from its components reproduced every stored pass decision in the study.</p>
<p><b>The corrected neutral cut is very loose.</b> To compare at similar acceptance, we set each threshold on even-numbered events to reproduce the full isolation pass rate of {100*meta["matched_eff"]:.2f}% in the small-|d<sub>xy</sub>| direct b sample without an m<sub>T</sub> cut.
We then use odd-numbered events at high m<sub>T</sub> for the following table. Actual efficiencies can differ there. The threshold uncertainties are not propagated.</p>
{main(MAIN+["cone03","ring"],"matched")}
{figure("components","Direct semileptonic b decays at high transverse mass. Each alternative isolation cut changes the target. The two panels have different sample sizes.")}
<details><summary>Same 0.15 cuts with no mₜ requirement</summary>{main(MAIN,window="inclusive")}</details>
<details><summary>Same 0.15 cuts for the cleaned QCD mixture at high mₜ</summary>{main(MAIN,sample="clean")}</details>
<h2 id="corr">Correlation and ABCD in a single muon bin</h2>
<p>A and B count displaced muons failing and passing isolation. C and D are the corresponding small-|d<sub>xy</sub>| counts.
For positive counts, prediction / truth = BC/(AD) and the binary correlation is φ = (BC − AD) / √[(A+B)(C+D)(A+C)(B+D)].
Thus φ = 0 and exact closure are equivalent for a single table. They have different numerical scales. Correlating the continuous observables is a different test.</p>
{table(["Isolation","Within-bin Pearson r","Within-bin φ","RMS φ","Central gap (pp)","Forward gap (pp)"],correlations)}
<p>Pearson r uses continuous |d<sub>xy</sub>| and isolation. The binary coefficient uses displaced = 1 and pass = 1. Both subtract the mean of each variable in each cell before pooling.
RMS φ weights squared cell correlations by event count before taking the square root. X² is the sum of (N − 1)φ² over cells. Gaps are the displaced minus small-|d<sub>xy</sub>| pass rates averaged with common cell weights.</p>
{figure("correlation","One point per charge, muon η and pT cell for each 0.15 cut. Displaced and isolation-pass indicators define the sign of φ. Different cell populations and pass fractions give different slopes.")}
<h2 id="other">Alternatives using the selected muon</h2>
<p>Use the full isolation cut of 0.15 throughout. The first four choices retain the nominal target. The rest split the nominal sample into two parts and therefore change the target.
The results below use all high-m<sub>T</sub> events for each of the three controls and the target. Central and forward refer to direct b decays.</p>
{table(["Control choice","Direct b","Central","Forward","Cleaned QCD","Direct X² / 40 bins"],opts)}
<p>The near band ends at 0.075 cm. The restricted anti-isolation sideband uses 0.15 ≤ I &lt; 0.30. The ID check inverts medium ID on otherwise selected small-|d<sub>xy</sub>| candidates, excluding any event with a nominal candidate.
For the remaining splits the controls have Muon_segmentComp &lt; 0.8, Muon_trkKink &gt; 10, SIP3D &gt; 4, |d<sub>xy</sub>(PV)|/σ &gt; 4 or |d<sub>z</sub>(PV)|/σ &gt; 4.
The segment variable measures consistency with muon chamber segments. Its small direct-b normalization bias alone is insufficient. The mixture does worse, and the control may include many prompt muons in data.</p>
<h2 id="freeze">What can be reused across event selections?</h2>
<p><b>Calibration</b> uses even event numbers over the full m<sub>T</sub> range. Each charge, η and muon p<sub>T</sub> bin gets its own two numbers, the displaced B/A ratio and the correction K = AD/(BC).
Each sample has its own calibration. Both quantities use the same isolation and d<sub>xy</sub> definitions. Neither depends explicitly on W kinematics.
<b>Validation</b> uses odd event numbers only. The table below is for m<sub>T</sub> ≥ 40 GeV. The first four methods use this split. This is an exploratory check, with several alternatives inspected on the same MC.</p>
<ul>
<li><b>Fixed B/A</b> multiplies C in the validation region by the inclusive training ratio B/A.</li>
<li><b>Small-dxy reference</b> multiplies C by the actual inclusive training D/C. This diagnostic uses MC truth and shows how the isolation odds themselves change with the event selection.</li>
<li><b>ABCD in selection</b> measures A, B and C in the region of interest. Only isolation and d<sub>xy</sub> define the sidebands.</li>
<li><b>ABCD in selection × fixed K</b> multiplies that estimate by K from the inclusive training sample. This is a simulation-corrected method. Using it in data would require prompt and separately simulated background subtraction in each control.</li>
<li><b>Reversed halves</b> uses odd events to derive K and tests on even events. <b>Low → high</b> deliberately changes the calibration sample, using all events below 40 GeV to derive K and all events above the threshold to test it. These two checks use overlapping samples with the primary comparison.</li></ul>
{table(["Method","Sample","Bias","Central","Forward","Count check","Wald / 40","p"],tests)}
<p>The Wald statistic sums the squared log prediction/truth ratios divided by their propagated variances. Each contributing Poisson count adds its reciprocal to the log variance. The 40-bin p-values are asymptotic.
The count check adds one to each denominator count in the prediction, including the calibration denominators. The main estimates use the unmodified counts.
Different predictions reuse events, and the calibration is common across validation regions.</p>
<p><b>Stability matters.</b> Reversing the halves increases the observed excess for both samples. The initial test alone does not establish that K is universal. The validation CSV contains every input and corrected prediction in each of the 40 muon cells for these three calibration choices.</p>
<h3>Check across W kinematics</h3>
<p>For all rows below use two |η| bins × five muon p<sub>T</sub> bins and combine both charges before the calculation. This avoids empty displaced cells. W transverse momentum slices retain the high-m<sub>T</sub> selection.
The table gives corrected biases, minimum validation control counts and sensitivity to the denominator adjustment.</p>
{table(["Region (GeV)","Direct b","Min A/B","Count check","Cleaned QCD","Min A/B","Count check"],slices)}
{figure("transport","All three methods use the same ten muon bins in this plot. The first two categories split by transverse mass. The last four partition the high-mass sample by reconstructed W transverse momentum.")}
<p>Some W slices are sensitive to the correction or limited by statistics. The results do not establish independence from arbitrary selections. No data or prompt-contamination uncertainties enter this simulation test.</p>
<details><summary>Freeze the entire transfer for the other variables</summary>
<p>Even inclusive controls predict the odd high-m<sub>T</sub> target, using 40 muon bins. The photon threshold uses the matched rate. The other isolation cuts use 0.15. Each alternative retains the target definition for its own split.</p>
{table(["Variable","Direct b","Cleaned QCD","Min A/B (direct)"],portability_rows)}</details>
<h2 id="files">Scope and downloads</h2>
<p>{meta["sample"]}, {meta["events"]:,} generated events, unit weights. The <a href="../261221_qcd_abcd_b/report.html">earlier selection</a> removes prompt matches, reconstructed low-mass pairs, identified DY-like pairs and quarkonia.
Direct b decays require an open b-hadron parent and an appropriately signed muon neutrino with the same parent in the stored ancestry. Generator information defines the test samples only.
Muon p<sub>T</sub> edges are 26, 28, 30, 33, 40, 56 GeV. Signed η edges are −2.4, −1.2, 0, 1.2, 2.4.
The charged ring is the difference of the R = 0.4 and 0.3 charged terms. At the fixed threshold a high-mass ring cell had one denominator event, so we report the matched test instead.</p>
<p>{links} · <a href="provenance.json">Provenance</a></p>
<p>In summary and cells, fixed means a fixed isolation threshold, matched means a threshold from the even split with validation on odd events.
In transfer, frozen uses fixed B/A, local uses the counts in the selected region and corrected applies the training K.
The key corrected denotes the corrected neutral isolation component. For the nominal method select key = total.
Calibration bins 0–39 follow charge (− then +), signed η then p<sub>T</sub>, with p<sub>T</sub> fastest. Bins 0–9 use increasing |η| then p<sub>T</sub>.</p></main></html>"""
    (out / "report.html").write_text(page)
