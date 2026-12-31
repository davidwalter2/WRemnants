"""Isolation × dxy closure by generator ancestry of the selected muon."""

from pathlib import Path
import json

import numpy as np
import pandas as pd
from scipy.stats import chi2
import matplotlib.pyplot as plt
from wums import plot_tools

from .measure import evaluate, PT, NAMES
from .strata import tabulate, calibrate, summarize, NTOYS, W
from .differential import map_plot, explorer, AXIS_NAMES, STYLE
from .report import plot_writer, ETA
from .web import table, figure

LABELS = {
    "all": "All cleaned QCD",
    "noPi": "Exclude π± parents",
    "noPiK": "Exclude π± and K± parents",
    "bottom": "Any open b hadron in ancestry",
    "direct": "Direct b parent",
    "semileptonic": "Direct b parent + νμ",
    "B0": "Direct B⁰ + νμ",
    "Bp": "Direct B± + νμ",
    "tight": "Direct b + νμ, tighter matching",
    "flavour": "NanoAOD flavour 5",
    "nearest": "Nearest same-charge μ with b ancestor",
    "rest": "No identified b ancestor",
}
REGIONS = ["all", "central", "forward"]
PRIMARY = ("all", "bottom", "semileptonic")


def selections(d):
    b, c, mother = d["bHadron"] > 0, d["cHadron"] > 0, d["mother"]
    direct = b & (d["bHadron"] == mother)
    sl = direct & (d["muNu"] == 1)
    pi, ka = mother == 211, mother == 321
    tight = (d["genDR"] < 0.05) & (np.abs(d["genR"] - 1) < 0.2) & (d["q"] == d["genQ"])
    tags = dict(
        all=np.ones_like(b),
        noPi=~pi,
        noPiK=~pi & ~ka,
        bottom=b,
        direct=direct,
        semileptonic=sl,
        B0=sl & (mother == 511),
        Bp=sl & (mother == 521),
        tight=sl & tight,
        flavour=d["flav"] == 5,
        nearest=d["nearB"] > 0,
        rest=~b,
    )
    # Mutually exclusive classes. Use immediate parents for pion and kaon
    # decays, keeping all b cascades together above them in the hierarchy.
    classes = {
        "Direct b + νμ": sl,
        "Direct b without recorded νμ": direct & ~sl,
        "b via charm": b & ~direct & c,
        "Other b cascades": b & ~direct & ~c,
        "π± parent, no b": ~b & pi,
        "K± parent, no b": ~b & ka,
        "Other charm, no b": ~b & ~pi & ~ka & c,
        "Unmatched": mother == 0,
        "Other or unresolved": ~b & ~c & ~pi & ~ka & (mother != 0),
    }
    np.testing.assert_array_equal(sum(m.astype(int) for m in classes.values()), 1)
    return tags, classes


def counts(t):
    return t[list("ABCD")].to_numpy(float)


def contrast(total, first):
    """Propagate shared Poisson counts through splitting and filtering.

    The independent inputs are the tagged and complementary tables. The
    derivative of the pooled prediction acts on both. All shifts are in pp.
    """

    def pred(n):
        a, b, c, d = n.T
        p = b * c / a
        grad = np.column_stack((-p / a, p / b, p / c, np.zeros_like(d)))
        return p.sum(), grad

    n = counts(total)
    x = counts(first)
    y = n - x
    assert np.min(y) > 0
    p, g = pred(n)
    u, h = pred(x)
    v, j = pred(y)
    d = n[:, 3].sum()
    dx = x[:, 3].sum()

    def error(fx, fy):
        return 100 * np.sqrt((x * fx**2 + y * fy**2).sum())

    pooled = g / d
    pooled[:, 3] = -p / d**2
    selected = h / dx
    selected[:, 3] = -u / dx**2
    split_x = (h - g) / d
    split_y = (j - g) / d
    split_x[:, 3] = split_y[:, 3] = -(u + v - p) / d**2

    def finite(n):
        a, b, c, _ = n.T
        return (b * c / (1 + a)).sum()

    return dict(
        change=100 * (u / dx - p / d),
        change_err=error(selected - pooled, -pooled),
        split_change=100 * (u + v - p) / d,
        split_err=error(split_x, split_y),
        finite_split_change=100 * (finite(x) + finite(y) - finite(n)) / d,
        split_bias=100 * ((u + v) / d - 1),
        min_rest_A=y[:, 0].min(),
    )


def analyze(path, out):
    meta = json.loads(Path(path).with_suffix(".json").read_text())
    assert meta["events"] == 260892222 and meta["onia"] == [
        443,
        100443,
        553,
        100553,
        200553,
    ]
    data = dict(np.load(path))
    tags, classes = selections(data)
    tables = {}
    tests = []
    results = []
    rng = np.random.default_rng(261221)
    for tag, mask in tags.items():
        axes = {"none": [40, np.inf]}
        if tag in PRIMARY:
            axes.update(W)
        for axis, edges in axes.items():
            t = tabulate(
                data,
                "mt" if axis == "none" else axis,
                edges,
                tag=None if tag == "all" else mask,
            )
            t["tag"] = tag
            t["axis"] = axis
            tables[tag, axis] = t
            if axis != "none":
                v = t.groupby(["q", "eta_lo", "pt_lo"])[list("ABCD")].sum()
                np.testing.assert_array_equal(v, counts(tables[tag, "none"]))
            if tag in PRIMARY:
                tests.extend(
                    dict(tag=tag, axis=axis, **row) for row in calibrate(t, rng, NTOYS)
                )
            for w, g in [(-1, t), *t.groupby("w_bin")] if axis != "none" else [(-1, t)]:
                for region, f in [("all", g), *g.groupby("region")]:
                    r = summarize(f)
                    r["p_asym"] = chi2.sf(r["X2"], r["cells"])
                    results.append(
                        dict(tag=tag, axis=axis, w_bin=w, region=region, **r)
                    )
    whole = tables["all", "none"]
    np.testing.assert_array_equal(
        counts(whole), counts(tables["bottom", "none"]) + counts(tables["rest", "none"])
    )
    comparisons = []
    for tag in ["bottom", "semileptonic"]:
        t = tables[tag, "none"]
        for region, ix in [
            ("all", whole.index),
            *whole.groupby("region").groups.items(),
        ]:
            comparisons.append(
                dict(tag=tag, region=region, **contrast(whole.loc[ix], t.loc[ix]))
            )
    # For the diagnostic |eta| projection and the extended extrapolation
    # share the original six-region definition (far, near, target).
    clean = (
        (data["prompt"] == 0)
        & (data["reco"] == 0)
        & ((data["pairs"] & 127) == 0)
        & (data["mt"] >= 40)
        & (data["dxy"] < 0.15)
    )
    reg = 2 * (2 - np.digitize(data["dxy"], [0.05, 0.1])) + (data["iso"] >= 0.15)
    pt = np.digitize(data["pt"], PT) - 1
    eta = (abs(data["eta"].astype(float)) * 5).astype(int)
    index = (reg * 12 + eta) * 5 + pt

    def six(mask):
        return (
            np.bincount(index[clean & mask], minlength=360)
            .reshape(6, 12, 5)
            .astype(float)
        )

    def four(n):
        bx, ax, b, a, d, c = n.sum(axis=(1, 2))
        return np.array([a + ax, b + bx, c, d], int)

    origin = []
    for label, mask in classes.items():
        origin.append(dict(origin=label, **dict(zip("ABCD", four(six(mask))))))
    origin = pd.DataFrame(origin)
    np.testing.assert_array_equal(counts(origin).sum(axis=0), counts(whole).sum(axis=0))
    profiles = []
    projections = []
    for tag in PRIMARY:
        fine = six(tags[tag])
        np.testing.assert_array_equal(
            four(fine), counts(tables[tag, "none"]).sum(axis=0)
        )
        for neta in [2, 12]:
            n = fine.reshape(6, neta, 12 // neta, 5).sum(axis=2)
            for method in (["simple", "extended1D"] if neta == 2 else ["simple"]):
                result, _, p, v = evaluate(n, method)
                profiles.append(dict(tag=tag, method=method, neta=neta, **result))
                for i in range(neta):
                    truth = n[4, i].sum()
                    ratio = p[i].sum() / truth
                    projections.append(
                        dict(
                            tag=tag,
                            method=method,
                            neta=neta,
                            eta_lo=i * 2.4 / neta,
                            eta_hi=(i + 1) * 2.4 / neta,
                            ratio=ratio,
                            se=np.sqrt(v[i].sum() / truth**2 + ratio**2 / truth),
                            **dict(zip(NAMES, n[:, i].sum(axis=1).astype(int))),
                        )
                    )
    frames = dict(
        cells=pd.concat(tables.values(), ignore_index=True),
        summary=pd.DataFrame(results),
        tests=pd.DataFrame(tests),
        composition=origin,
        paired=pd.DataFrame(comparisons),
        profiles=pd.DataFrame(profiles),
        eta=pd.DataFrame(projections),
    )
    for key, f in frames.items():
        f.to_csv(out / (key + ".csv"), index=False, float_format="%.10g")
    return tables, frames, meta


def run(args, outdir):
    out = Path(outdir)
    tables, frames, meta = analyze(args.infile, out)
    save, provenance = plot_writer(args, out, meta)
    tt = {k: tables["semileptonic", k] for k in W}
    save(eta_plot(args, frames["eta"]), "eta_bottom")
    save(origin_plot(args, frames["summary"]), "origin")
    for var, t in tt.items():
        save(
            map_plot(t, var, args, r"QCD MC  ·  direct $H_b \to \mu\nu_\mu X$"),
            "direct_" + var,
        )
    report(out, frames, tt, provenance)


def decor(ax, args):
    plot_tools.add_decor(
        ax,
        "CMS",
        "Simulation " + args.cmsDecor,
        data=False,
        lumi=None,
        loc=0,
        text_size=16,
        no_energy=True,
    )
    ax.tick_params(labelsize=16)
    ax.set_axisbelow(True)


def eta_plot(args, f):
    fig, axes = plt.subplots(1, 2, figsize=(14, 6.4))
    fig.subplots_adjust(left=0.085, right=0.98, top=0.81, bottom=0.16, wspace=0.28)
    for ax in axes:
        ax.set_xlabel(ETA, fontsize=20)
        ax.set_xticks(np.arange(0, 2.41, 0.4))
        ax.set_xlim(0, 2.4)
        ax.grid(axis="y", alpha=0.2)
        ax.tick_params(labelsize=15)
    ax, other = axes
    decor(ax, args)
    ax.set_ylabel("Prediction / truth", fontsize=19)
    ax.axhline(1, color="black", lw=1.3)
    ax.set_ylim(0.38, 2.28)
    for tag, off, label, color, sym in [
        ("all", -0.023, "All cleaned QCD", "0.35", "s"),
        ("semileptonic", 0.023, r"Direct $H_b \to \mu\nu_\mu X$", "tab:blue", "o"),
    ]:
        t = f[(f.neta == 12) & (f.tag == tag)]
        x = (t.eta_lo + t.eta_hi) / 2
        ax.errorbar(
            x + off,
            t.ratio,
            yerr=t.se,
            fmt=sym,
            color=color,
            ms=8,
            capsize=3,
            lw=1.9,
            label=label,
        )
    t = f[(f.neta == 12) & (f.tag == "semileptonic")]
    x = (t.eta_lo + t.eta_hi) / 2
    other.set_title(
        r"Direct $H_b \to \mu\nu_\mu X$    ·    2016 postVFP   (13 TeV)",
        fontsize=16,
        pad=11,
    )
    other.set_ylabel("Isolated fraction", fontsize=19)
    other.set_ylim(0.18, 0.97)
    for a, b, off, label, color, sym in [
        (t.C, t.D, -0.022, r"$|d_{xy}^{\rm BS}| < 0.05$ cm", "tab:purple", "D"),
        (t.A + t.Ax, t.B + t.Bx, 0.022, r"$0.05$–$0.15$ cm", "tab:orange", "o"),
    ]:
        y = b / (a + b)
        other.errorbar(
            x + off,
            y,
            yerr=np.sqrt(y * (1 - y) / (a + b)),
            fmt=sym,
            color=color,
            ms=8,
            capsize=3,
            lw=1.9,
            label=label,
        )
    for a in axes:
        a.legend(loc="upper left", frameon=False, fontsize=16)
    return fig


def origin_plot(args, summary):
    fig, ax = plt.subplots(figsize=(11, 7.1))
    fig.subplots_adjust(left=0.36, right=0.97, top=0.84, bottom=0.16)
    names = ["all", "noPi", "noPiK", "bottom", "semileptonic", "B0", "Bp", "tight"]
    y = np.arange(len(names))[::-1]
    decor(ax, args)
    ax.axvline(0, color="black", lw=1.2)
    ax.axhspan(2.5, 3.5, color="#e7f0f7", zorder=-1)
    for reg, off, label, color, sym in [
        ("central", 0.1, r"$|\eta^\mu| < 1.2$", "tab:blue", "o"),
        ("forward", -0.1, r"$1.2 \leq |\eta^\mu| < 2.4$", "tab:red", "s"),
    ]:
        r = (
            summary[(summary.axis == "none") & (summary.region == reg)]
            .set_index("tag")
            .loc[names]
        )
        ax.errorbar(
            r.bias,
            y + off,
            xerr=r.err,
            fmt=sym,
            color=color,
            capsize=4,
            lw=1.9,
            ms=9,
            label=label,
        )
    ax.set_yticks(
        y,
        [
            LABELS[k]
            .replace("νμ", r"$\nu_\mu$")
            .replace("B⁰", r"$B^0$")
            .replace("B±", r"$B^\pm$")
            for k in names
        ],
    )
    ax.yaxis.set_minor_locator(plt.NullLocator())
    ax.tick_params(axis="y", length=0, labelsize=15, pad=10)
    ax.grid(axis="x", alpha=0.18)
    ax.set_xlim(-33, 38)
    ax.set_xlabel("Prediction / truth − 1   (%)", fontsize=19)
    ax.legend(
        loc="lower center",
        bbox_to_anchor=(0.5, 1.075),
        ncols=2,
        frameon=False,
        fontsize=16,
    )
    ax.set_title("QCD   (13 TeV)", loc="right", fontsize=15, pad=10)
    return fig


def report(out, frames, tt, meta):
    sl = "semileptonic"
    summary = frames["summary"].set_index(["tag", "axis", "w_bin", "region"])
    tests = frames["tests"].set_index(["tag", "axis", "w_bin"])

    def row(tag, reg="all", axis="none"):
        return summary.loc[(tag, axis, -1, reg)]

    def bias(tag, reg, axis="none"):
        r = row(tag, reg, axis)
        return f"{r.bias:+.1f} ± {r.err:.1f}%"

    def line(tag):
        r = row(tag)
        return [
            LABELS[tag],
            f"{r.D:,.0f}",
            *[bias(tag, reg) for reg in REGIONS],
            f"{r.X2:.1f}",
            f"{r.p_asym:.2g}",
        ]

    head = [
        "Muon sample",
        "Truth D",
        "All η",
        "Central",
        "Forward",
        "X² (40 bins)",
        "Asymptotic p",
    ]
    main = table(head, [line(tag) for tag in (*PRIMARY, "B0", "Bp")])
    check = table(
        head,
        [
            line(tag)
            for tag in ("noPi", "noPiK", "direct", "tight", "flavour", "nearest")
        ],
    )
    mix = []
    for r in frames["composition"].itertuples():
        mix.append(
            [
                r.origin,
                *[f"{n:,}" for n in [r.A, r.B, r.C, r.D]],
                f"{100*(r.A+r.B)/(row('all').A+row('all').B):.2f}%",
                f"{100*r.D/row('all').D:.2f}%",
            ]
        )
    pairs = []
    for r in frames["paired"].itertuples():
        if r.region == "all":
            continue
        pairs.append(
            [
                LABELS[r.tag],
                r.region.capitalize(),
                f"{row('all',r.region).bias:+.1f}%",
                f"{r.split_bias:+.1f}%",
                f"{r.split_change:+.1f} ± {r.split_err:.1f}",
                f"{r.finite_split_change:+.1f}",
            ]
        )
    transfer = []
    for reg in REGIONS[1:]:
        r = row(sl, reg)
        transfer.append(
            [
                reg.capitalize(),
                f"{100*r.B/(r.A+r.B):.2f}%",
                f"{100*r.D/(r.C+r.D):.2f}%",
                f"{r.pred:,.0f}",
                f"{r.D:,.0f}",
                bias(sl, reg),
            ]
        )
    a = row(sl)
    pooled = a.B * a.C / (a.A * a.D)
    pooled_err = pooled * np.sqrt(1 / a.A + 1 / a.B + 1 / a.C + 1 / a.D)
    wrows = []
    for axis in ("none", *W):
        r = tests.loc[(sl, axis, -1)]
        wrows.append(
            [
                AXIS_NAMES[axis],
                *[bias(sl, reg, axis) for reg in REGIONS],
                f"{row(sl,'all',axis).finite_bias:+.1f}%",
                f"{r.X2:.1f} / {int(r.cells)}",
                f"{int(r.n_ge)} / {r.toys:,.0f}",
            ]
        )
    extended = []
    for r in frames["profiles"].itertuples():
        if r.neta != 2 or r.tag == "all":
            continue
        f = frames["eta"]
        f = f[(f.method == r.method) & (f.tag == r.tag) & (f.neta == 2)]
        extended.append(
            [
                LABELS[r.tag],
                "Simple" if r.method == "simple" else "Extended",
                f"{r.bias_pct:+.1f} ± {r.bias_err_pct:.1f}%",
                *[f"{100*(t.ratio-1):+.1f} ± {100*t.se:.1f}%" for t in f.itertuples()],
                f"{r.dev_unscaled:.2f}",
                f"{r.p_unscaled:.2g}",
            ]
        )
    links = " · ".join(f'<a href="{k}.csv">{k.capitalize()} CSV</a>' for k in frames)
    page = f"""<!doctype html><html lang="en"><meta charset="utf-8">
<meta name="viewport" content="width=device-width,initial-scale=1">
<title>Isolation and dxy closure for muons from b hadrons</title>
{STYLE}<main><div class="kicker">CMS SIMULATION &nbsp; / &nbsp; QCD 2016 POSTVFP &nbsp; / &nbsp; 21 DEC 2026</div>
<h1>Does isolation × |d<sub>xy</sub>| close for muons from b hadrons?</h1>
<p class="lead"><strong>No. Even for direct semileptonic decays, simple ABCD predicts 13% too few muons centrally and 24% too many forward.</strong>
Both B⁰ and B± separately show the sign change. The mixture of b and other sources affects the result, but cannot account for the full discrepancy.</p>
<p><a href="#mix">Composition</a> · <a href="#checks">Matching checks</a> · <a href="#extended">Extended ABCD</a> · <a href="#wmaps">W maps and individual bins</a> · <a href="#files">Downloads</a></p>
<p>The broad tag accepts an open b hadron anywhere in the selected muon’s recorded ancestry, including cascades.
The direct semileptonic tag requires the first non-muon parent to be an open b hadron and a muon neutrino of the expected sign with that same parent. Charge conjugates are included.</p>
{main}
<p>Bias is <b>100 × (Σ prediction / Σ truth − 1)</b>. Each prediction is made separately in charge × four signed η bins × five muon p<sub>T</sub> bins.
Central means |η| &lt; 1.2 and forward means 1.2 ≤ |η| &lt; 2.4. Errors are statistical. Selections overlap.</p>
<p>For direct semileptonic decays, the 40 bins predict {a.pred:,.0f} events for {a.D:,.0f} observed.
Even with all muon bins pooled before ABCD the bias is {100*(pooled-1):+.1f} ± {100*pooled_err:.1f}%.
Summing predictions and combining raw counts give different answers because ABCD uses ratios.</p>
{figure("eta_bottom","Left, predictions made in five muon pT bins for each 0.2-wide |η| interval, combining charges and η signs before prediction. Right, the observed isolation fractions in direct semileptonic decays, with all muon pT bins combined.")}
<h2>How the transfer fails</h2>
<p>Simple ABCD uses P = C × B/A. In the displaced band A counts nonisolated muons and B counts isolated muons. At small |d<sub>xy</sub>| the corresponding counts are C and D.
For direct decays, isolation is less frequent in the displaced band at central η, and more frequent there at forward η.</p>
{table(["Direct b + νμ","Isolated in displaced band","Isolated at small |dxy|","Σ prediction","Σ truth","Bias"],transfer)}
<p>The fractions pool events within each η range for illustration. The predictions retain all 40 bins. This tests factorization after reconstruction and selection. It does not separate decay kinematics, the jet environment and detector effects.</p>
<h2 id="mix">How much does mixing sources matter?</h2>
{table(["Exclusive origin","A","B","C","D","Share of A + B","Share of D"],mix)}
<p>Rows assign all b ancestors first. Charged pion and kaon rows then use the first non-muon parent. An unmatched muon has no valid stable generator muon match.
The first parent retained in NanoAOD can skip intermediate particles. These categories cannot identify every decay in flight.</p>
<p>To isolate the effect of pooling sources, keep all events and form two ABCD predictions per cell, one for the specified tag and one for its complement. Sum both predictions and compare with the original pooled estimate.</p>
{table(["Split off","Region","Pooled bias","Split bias","Shift (pp)","A+1 shift (pp)"],pairs)}
<p>Shifts are in percentage points. Statistical errors account for the same events entering both estimates. For the broad b split the complementary A count falls to six in some cells. The last column tests sensitivity to small counts by replacing A with A+1 in each estimate. The precise size of the mixing effect is uncertain.</p>
{figure("origin","Simple ABCD in the 40 muon bins. The shaded row requires a matching muon neutrino from the b hadron. Error bars show one statistical standard deviation.")}
<h2 id="checks">Parent and matching checks</h2>
{check}
<p>The π± and K± exclusions use immediate recorded parents regardless of earlier ancestry. The direct-parent check drops the neutrino requirement.
The tighter match requires equal charge, ΔR &lt; 0.05 and |p<sub>T</sub>(reco)/p<sub>T</sub>(gen) − 1| &lt; 0.20.
The independent nearest-muon match uses the same charge, ΔR &lt; 0.10 and a 0.50 relative p<sub>T</sub> window. The NanoAOD flavour tag uses Muon_genPartFlav = 5.</p>
<h2 id="extended">Extended ABCD has limited precision</h2>
<p>For a matched comparison, combine charges and η signs and use two |η| bins × five muon p<sub>T</sub> bins for both methods.
Split the displaced range at 0.10 cm. With R = isolated / nonisolated in a given band, the extended prediction is C × R<sub>near</sub>² / R<sub>far</sub>.
Only 1,022 direct semileptonic events populate the far band. The table uses the Poisson likelihood deviance against uncorrected closure, with ten degrees of freedom.</p>
{table(["Muon sample","ABCD","All η","Central","Forward","Deviance","p"],extended)}
<p>The extended test cannot reject closure at this precision. The simple method still fails with a free common normalization for direct decays (deviance 105.5 for 9 degrees of freedom).</p>
<h2 id="wmaps">Direct semileptonic decays with W binning</h2>
{table(["Fourth axis","All η","Central","Forward","All η with A+1","X² / bins","Null draws ≥ X²"],wrows)}
<p>The two W partitions use the same events. Each cell has positive counts. A can be as low as two for p<sub>T</sub>(W).
The A+1 column checks the upward bias of ratios with sparse denominators. The conditional tests use raw integer counts, independently of this diagnostic.</p>
{figure("direct_ptW","Simple ABCD in reconstructed W transverse momentum bins. Labels give prediction / truth and colors show signed residuals.")}
{figure("direct_mt","The corresponding partition in W transverse mass. Blue means underprediction and red means overprediction.")}
<h3>Inspect individual bins</h3>
<p>Exact p-values are two-sided Fisher tests per cell, without a trials correction.</p>
{explorer(tt)}
<h2 id="files">Selection, tests and downloads</h2>
<p>Unit weights for {meta["events"]:,} generated events in {meta["nfiles"]:,} files from {meta["sample"]}.
The selection follows the <a href="../261221_qcd_abcd/report.html">original closure study</a> and its <a href="../261221_qcd_abcd_4d/report.html">W-bin follow-up</a>. It retains the prompt and reconstructed low-mass vetoes and removes identified low-mass DY-like pairs, J/ψ, ψ(2S) and Υ(1S,2S,3S) events.
The selected reconstructed muon is matched using Muon_genPartIdx to a status-1 generator muon. Open b hadrons exclude bare quarks and bottomonium. The tag applies to the selected leg only.</p>
<p>Use m<sub>T</sub> ≥ 40 GeV, relative isolation &lt; 0.15 and |d<sub>xy</sub>| relative to the beam spot. The target has |d<sub>xy</sub>| &lt; 0.05 cm and the control range is 0.05–0.15 cm.
Signed η edges are −2.4, −1.2, 0, 1.2, 2.4. Muon p<sub>T</sub> edges are 26, 28, 30, 33, 40, 56 GeV.
There is no fitted correction or smoothing. Errors use independent Poisson counts, with binomial errors for isolation fractions.</p>
<p>X² sums the squares of standardized displaced isolated counts conditional on each cell’s two margins. Positive signed residuals indicate overprediction.
The asymptotic p-value uses one degree of freedom per cell. For the main comparisons we also simulate 50,000 independent sets of hypergeometric tables under closure. No simulation reaches the observed 40-bin X² for direct decays.</p>
<p>{links} · <a href="provenance.json">Provenance</a></p>
<p>For the direct sample select tag = semileptonic. In cells.csv and summary.csv A and B combine both displaced bands. In eta.csv and profiles.csv A and B denote the near band only, with Ax and Bx for the far band. K = truth / prediction.</p></main></html>"""
    (out / "report.html").write_text(page)
