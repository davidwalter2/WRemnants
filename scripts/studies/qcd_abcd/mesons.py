"""Pion and kaon origin fractions, discrimination and isolation × kink tests."""

from pathlib import Path
import json
import hashlib

import numpy as np
import pandas as pd
from html import escape

from .local import counts, estimate, framework, region_masks
from .roc import auc, ranks, split, LABELS
from .strata import ETA, PT, selection
from .parent import index, pair
from .report import plot_writer
from .differential import STYLE
from .web import table, figure

NAMES = dict(
    pi="π±",
    kaon="K±",
    both="π± + K±",
    direct="Direct b",
    other="Other QCD",
    unmatched="Unmatched",
    clean="Cleaned QCD",
)
METHODS = dict(
    dxy50="|dxy| ≥ 0.050 cm",
    dxy20="|dxy| ≥ 0.020 cm",
    kink10="Kink > 10",
    kink20="Kink > 20",
    kink30="Kink > 30",
    match="Kink at matched W rate",
    tight20="Kink > 20, |dxy| < 0.020 cm",
    fail="Fail medium ID",
    fail20="Fail medium ID and kink > 20",
)


def data(path, prompt):
    path = Path(path)
    doc = path.with_suffix(".json")
    meta = json.loads(doc.read_text())
    if prompt:
        assert set(meta["sample"]) == {
            "Wplusmunu_2016PostVFP",
            "Wminusmunu_2016PostVFP",
        }
        meta.update(
            nfiles=len(meta.pop("files")),
            manifest_sha256=hashlib.sha256(doc.read_bytes()).hexdigest(),
        )

    def read(p, medium):
        with np.load(p) as f:
            assert np.all(f["medium"] == medium)
            keep = (
                (f["reco"] == 0) & (f["dxy"] < 0.15)
                if prompt
                else selection(f, sample="inclusive")
            )
            if prompt:
                keep &= f["mt"] >= 40
            keys = ["pt", "eta", "q", "mt", "medium", *LABELS]
            if not prompt:
                keys += [
                    "mother",
                    "nearMother",
                    "bHadron",
                    "cHadron",
                    "muNu",
                    "genDR",
                    "genQ",
                    "genR",
                    "flav",
                ]
            return {k: f[k][keep] for k in keys}

    good = read(path, 1)
    fail = read(path.with_name(path.stem + "_failID.npz"), 0)
    d = {k: np.concatenate([good[k], fail[k]]) for k in good}
    d["cell"] = index(d["eta"], d["pt"], d["q"], ETA, PT, True)
    return d, meta


def origins(d):
    pi = d["mother"] == 211
    ka = d["mother"] == 321
    both = pi | ka
    direct = (d["bHadron"] > 0) & (d["mother"] == d["bHadron"]) & (d["muNu"] == 1)
    return dict(
        pi=pi,
        kaon=ka,
        both=both,
        direct=direct,
        other=~both,
        unmatched=d["mother"] == 0,
        clean=np.ones_like(pi),
    )


def windows(d):
    base = (d["mt"] >= 40) & (d["medium"] == 1)
    iso = d["iso"] < 0.15
    return dict(
        loose=base,
        nominal=base & iso & (d["dxy"] < 0.05),
        tight=base & iso & (d["dxy"] < 0.02),
    )


def composition(q, orig):
    rows = []
    extra = dict(
        no_b=orig["both"] & (q["bHadron"] == 0),
        no_bc=orig["both"] & (q["bHadron"] == 0) & (q["cHadron"] == 0),
        nearby=np.isin(q["nearMother"], [211, 321]),
        tight_match=orig["both"]
        & (q["q"] == q["genQ"])
        & (q["genDR"] < 0.05)
        & (abs(q["genR"] - 1) < 0.2),
        neutral_k=np.isin(q["mother"], [130, 310, 311]),
        kl=q["mother"] == 130,
        pi0=q["mother"] == 111,
        flav3=q["flav"] == 3,
    )
    for window, mask in dict(
        **windows(q),
        preiso=(q["medium"] == 1) & (q["mt"] >= 40) & (q["dxy"] < 0.05),
        inclusive=(q["medium"] == 1) & (q["dxy"] < 0.05) & (q["iso"] < 0.15),
    ).items():
        for region, rg in region_masks(40).items():
            m = mask & rg[q["cell"]]
            total = int(m.sum())
            for name, o in {**orig, **extra}.items():
                n = int((m & o).sum())
                rows.append(
                    dict(
                        window=window,
                        region=region,
                        source=name,
                        total=total,
                        n=n,
                        fraction=n / total,
                        se=np.sqrt((n / total) * (1 - n / total) / total),
                        also_pik=int((m & o & orig["both"]).sum()),
                    )
                )
    return pd.DataFrame(rows)


def scores(w, q, orig):
    mw, mq = windows(w), windows(q)
    curves, results, fixed, cellrows = [], [], [], []
    for window in ("loose", "nominal"):
        print("AUC", window, flush=True)
        for key in LABELS:
            if key == "iso" and window != "loose":
                continue
            sign = -1 if key == "segmentComp" else 1
            x = w[key][mw[window]] * sign
            wr = ranks(x)
            if window == "nominal":
                # Match the prompt events removed by the proposed 0.020 cm boundary.
                wtail = int((w["dxy"][mw[window]] >= 0.020).sum())
                j = np.searchsorted(wr[1].cumsum(), len(x) - wtail)
                equal = wr[0][j]
                nw = wr[1][j + 1 :].sum()
            wb = split(x, w["cell"][mw[window]])
            for source in ("pi", "kaon", "both", "direct", "other", "unmatched"):
                mask = mq[window] & orig[source]
                y = q[key][mask] * sign
                pts, wp = [], []
                res = auc(wr, ranks(y), pts, wp)
                info = dict(window=window, source=source, variable=key)
                z = split(y, q["cell"][mask])
                if min(b[1].sum() for b in z) > 1:
                    local = [auc(a, b) for a, b in zip(wb, z)]
                    weight = np.array([row["n_nonprompt"] for row in local]) / len(y)
                    res.update(
                        matched=weight @ np.array([row["auc"] for row in local]),
                        matched_se=np.linalg.norm(
                            weight * np.array([row["auc_se"] for row in local])
                        ),
                    )
                    cellrows.extend(
                        dict(**info, cell=i, **row) for i, row in enumerate(local)
                    )
                results.append(dict(**info, **res))
                if source in ("pi", "kaon", "both", "direct"):
                    curves.append(pts[0].assign(**info))
                for row in wp:
                    row["threshold"] *= sign
                    fixed.append(dict(**info, **row))
                if window == "nominal":
                    fixed.append(
                        dict(
                            **info,
                            budget=wtail / len(x),
                            prompt=nw / len(x),
                            nonprompt=np.mean(y > equal),
                            threshold=sign * equal,
                        )
                    )
    return dict(
        scores=pd.DataFrame(results),
        curves=pd.concat(curves, ignore_index=True),
        fixed=pd.DataFrame(fixed),
        auc_cells=pd.DataFrame(cellrows),
    )


def controls(d, matched):
    m = d["medium"] == 1
    high = d["mt"] >= 40
    small = d["dxy"] < 0.05
    iso = (d["iso"] < 0.15).astype(int)
    for key in METHODS:
        use = m & high
        if key.startswith("dxy"):
            tag = d["dxy"] >= int(key[3:]) * 0.001
        elif key.startswith("kink"):
            use &= small
            tag = d["trkKink"] > int(key[4:])
        elif key == "tight20":
            use &= d["dxy"] < 0.020
            tag = d["trkKink"] > 20
        elif key == "match":
            use &= small
            tag = d["trkKink"] > matched
        else:
            tag = ~m
            use = high & small
            if key == "fail20":
                use &= m | (d["trkKink"] > 20)
        yield key, use, 2 * (~tag) + iso


def closure(q, w, orig, matched):
    """Work with disjoint pass and control regions and the same isolation cut."""
    wtab = {k: counts(w["cell"], reg, use) for k, use, reg in controls(w, matched)}
    rows, tables, check = [], [], []
    for key, use, reg in controls(q, matched):
        clean = counts(q["cell"], reg, use)
        for source, which in orig.items():
            n = counts(q["cell"], reg, use & which)
            if n[:, 0].min() > 1 and n.min() > 0:
                check.append(n)
            info = dict(source=source, control=key)
            tables.append(
                pd.DataFrame(
                    dict(
                        **info,
                        cell=np.arange(40),
                        **{k: n[:, j].astype(int) for j, k in enumerate("ABCD")},
                        **{
                            "W_" + k: wtab[key][:, j].astype(int)
                            for j, k in enumerate("ABCD")
                        },
                    )
                )
            )
            for area, sel in region_masks(40).items():
                t = n[sel]
                a, b, c, d = t.T
                wa, wb, wc, wd = wtab[key][sel].sum(axis=0)
                # Under conditional independence, B has a hypergeometric distribution
                # for fixed control and isolation margins in each cell.
                size = t.sum(axis=1)
                expect = (a + b) * (b + d) / size
                var = (a + b) * (c + d) * (a + c) * (b + d) / (size**2 * (size - 1))
                assert size.min() > 1
                observed = b.sum()
                z = (observed - expect.sum()) / np.sqrt(var.sum())
                result = dict(
                    **info,
                    region=area,
                    A=int(a.sum()),
                    B=int(observed),
                    C=int(c.sum()),
                    D=int(d.sum()),
                    W_A=int(wa),
                    W_B=int(wb),
                    W_C=int(wc),
                    W_D=int(wd),
                    tag_rate=observed / (observed + d.sum()),
                    w_rate=wb / (wb + wd),
                    qcd_share=observed / clean[sel, 1].sum(),
                    gain=(observed / (observed + d.sum())) / (wb / (wb + wd)),
                    minA=int(a.min()),
                    emptyA=int((a == 0).sum()),
                    B_null=expect.sum(),
                    z=z,
                )
                if t.min() > 0 and a.min() > 1:
                    result.update(estimate(t))
                rows.append(result)
    framework(check)
    return dict(controls=pd.DataFrame(rows), cells=pd.concat(tables, ignore_index=True))


def run(args, outdir):
    out = Path(outdir)
    print("Read skims", flush=True)
    q, meta = data(args.infile, False)
    w, meta["roc_prompt"] = data(args.mesonSkim, True)
    orig = origins(q)
    comp = composition(q, orig)
    assert int(windows(q)["nominal"].sum()) == 297381
    wsel = windows(w)["nominal"]
    n = int((w["dxy"][wsel] >= 0.02).sum())
    matched = np.partition(w["trkKink"][wsel], -n - 1)[-n - 1]
    meta["kink_at_dxy20_rate"] = float(matched)
    frames = dict(composition=comp, **closure(q, w, orig, matched))
    for key, f in frames.items():
        f.to_csv(out / (key + ".csv"), index=False, float_format="%.11g")
    frames.update(scores(w, q, orig))
    for key, f in frames.items():
        if key not in ("composition", "controls", "cells"):
            f.to_csv(out / (key + ".csv"), index=False, float_format="%.11g")
    save, meta = plot_writer(args, out, meta)
    save(plot(args, frames), "roc_mesons")
    report(out, frames, meta)


def plot(args, frames):
    fig, axes = pair(args, top=0.80, bottom=0.17, left=0.105, space=0.27)
    axes[1].set_title(
        r"2016 postVFP    /    $m_{\rm T} \geq 40$ GeV    (13 TeV)",
        fontsize=16,
        pad=10,
        loc="right",
    )
    curves = frames["curves"]
    lookup = frames["scores"].set_index(["window", "source", "variable"])
    sets = [
        (
            "loose",
            r"$\pi^\pm, K^\pm$ parents  /  before isolation, $|d_{xy}| < 0.15$ cm",
            [
                ("both", k, LABELS[k], col)
                for k, col in zip(
                    LABELS, ["tab:blue", "tab:orange", "tab:green", "tab:red"]
                )
            ],
        ),
        (
            "nominal",
            r"Track kink  /  isolated, $|d_{xy}| < 0.05$ cm",
            [
                ("pi", "trkKink", r"$\pi^\pm$", "tab:purple"),
                ("kaon", "trkKink", r"$K^\pm$", "tab:cyan"),
                ("both", "trkKink", r"$\pi^\pm + K^\pm$", "tab:red"),
                ("direct", "trkKink", "Direct b", "0.27"),
            ],
        ),
    ]
    for ax, (window, title, traces) in zip(axes, sets):
        ax.set_xscale("log")
        ax.set_yscale("log")
        ax.set_xlim(1e-4, 1)
        ax.set_ylim(1e-4, 1)
        ax.set_xlabel("Prompt W tag efficiency", fontsize=18)
        ax.set_ylabel("Nonprompt tag efficiency", fontsize=18)
        ax.tick_params(labelsize=15)
        ax.grid(alpha=0.24)
        ax.plot([1e-4, 1], [1e-4, 1], ls="--", lw=1, color="0.4")
        for src, key, name, col in traces:
            z = curves[
                (curves.window == window)
                & (curves.source == src)
                & (curves.variable == key)
            ]
            score = lookup.loc[window, src, key].auc
            ax.plot(
                1 - z.prompt,
                1 - z.nonprompt,
                color=col,
                lw=2,
                label=f"{name}    {score:.3f}",
            )
        ax.legend(
            loc="lower right",
            title="Standard AUC",
            fontsize=12.5,
            title_fontsize=13,
            frameon=True,
            facecolor="white",
            framealpha=0.93,
        )
        fig.text(
            sum(ax.get_position().intervalx) / 2, 0.948, title, fontsize=15, ha="center"
        )
    return fig


def report(out, frames, meta):
    c = frames["composition"].set_index(["window", "region", "source"])
    r = frames["controls"].set_index(["source", "control", "region"])
    s = frames["scores"].set_index(["window", "source", "variable"])
    f = frames["fixed"].set_index(["window", "source", "variable", "budget"])
    cut = meta["kink_at_dxy20_rate"]

    def name(k):
        return escape(METHODS[k]) if k != "match" else f"Kink &gt; {cut:.3f}"

    def number(key, window="nominal"):
        return int(c.loc[window, "all", key].n)

    total = number("clean")
    groups = ["pi", "kaon", "both", "direct"]

    def origin_table():
        rows = []
        for key, label in [
            ("pi", "π±"),
            ("kaon", "K±"),
            ("kl", "K⁰L"),
            ("both", "π± and K±"),
            ("direct", "Direct semileptonic b"),
            ("unmatched", "Unmatched"),
            ("clean", "All cleaned QCD"),
        ]:
            a, b, g = [
                c.loc["nominal", area, key] for area in ("all", "central", "forward")
            ]
            rows.append(
                [
                    label,
                    f"{a.n:,.0f}",
                    f"{a.fraction:.3%}",
                    f"{b.fraction:.3%}",
                    f"{g.fraction:.3%}",
                    f"{number(key,'tight'):,}",
                ]
            )
        return table(
            [
                "Parent or sample",
                "Nominal",
                "Fraction",
                "Central",
                "Forward",
                "At 0.020 cm",
            ],
            rows,
        )

    def auc_table():
        rows = []
        for window, label in [("loose", "Before isolation"), ("nominal", "Nominal")]:
            for k in groups:
                vals = [
                    f"{s.loc[window,k,j].auc:.3f}" if (window, k, j) in s.index else "—"
                    for j in LABELS
                ]
                matched = s.loc[window, k, "trkKink"].matched
                rows.append([label, NAMES[k], *vals, f"{matched:.3f}"])
        return table(
            [
                "Selection",
                "Source",
                "Isolation",
                "|dxy|",
                "Segment",
                "Kink",
                "Kink within bins",
            ],
            rows,
        )

    def efficiency_table():
        rows = []
        for budget in [0.01, 0.001, frames["fixed"].budget.min()]:
            for key in ["dxy", "trkKink"]:
                rates = [f.loc["nominal", k, key, budget] for k in groups]
                a = rates[2]
                tag = (
                    f"|dxy| &gt; {a.threshold:.6f} cm"
                    if key == "dxy"
                    else f"Kink &gt; {a.threshold:.3f}"
                )
                rows.append(
                    [tag, f"{a.prompt:.4%}", *[f"{x.nonprompt:.2%}" for x in rates]]
                )
        return table(["Sideband", "W", "π±", "K±", "π± + K±", "Direct b"], rows)

    def tag_table():
        rows = []
        for key in METHODS:
            a, b, u, t = [
                r.loc[k, key, "all"] for k in ("both", "direct", "unmatched", "clean")
            ]
            rows.append(
                [
                    name(key),
                    f"{a.B:,.0f}",
                    f"{t.B:,.0f}",
                    f"{a.qcd_share:.1%}",
                    f"{b.qcd_share:.1%}",
                    f"{u.qcd_share:.1%}",
                    f"{t.w_rate:.4%}",
                ]
            )
        return table(
            [
                "Control",
                "π/K in B",
                "QCD B",
                "π/K share",
                "Direct b share",
                "Unmatched share",
                "W in B/(B+D)",
            ],
            rows,
        )

    def estimate(p):
        if pd.isna(p.bias):
            return f"{p.emptyA:.0f} empty A" if p.emptyA else "Sparse"
        return f"{p.bias:+.1f} ± {p.err:.1f}%"

    def closure_table():
        rows = []
        for key in METHODS:
            a, b, g = [
                r.loc["both", key, area] for area in ("all", "central", "forward")
            ]
            rows.append(
                [
                    name(key),
                    f"{a.minA:.0f}",
                    estimate(a),
                    estimate(b),
                    estimate(g),
                    estimate(r.loc["clean", key, "all"]),
                ]
            )
        return table(
            [
                "Control",
                "Min π/K A",
                "π/K bias",
                "Central π/K",
                "Forward π/K",
                "All QCD bias",
            ],
            rows,
        )

    ref = r.loc["both", "kink20", "all"]
    match = r.loc["both", "match", "all"]
    removed = number("both") - number("both", "tight")
    links = " · ".join(
        f'<a href="{key}.csv">{label}</a>'
        for key, label in [
            ("composition", "Composition"),
            ("scores", "AUC and errors"),
            ("auc_cells", "AUC by bin"),
            ("fixed", "Efficiencies"),
            ("curves", "ROC points"),
            ("controls", "ABCD results"),
            ("cells", "ABCD counts"),
        ]
    )
    page = f"""<!doctype html><html lang="en"><meta charset="utf-8">
<meta name="viewport" content="width=device-width,initial-scale=1">
<title>Pion and kaon decays in the muon W sample</title>{STYLE}
<main><div class="kicker">CMS SIMULATION &nbsp; / &nbsp; 2016 POSTVFP &nbsp; / &nbsp; 21 DEC 2026</div>
<h1>Can track kink isolate pion and kaon decays?</h1>
<p class="lead">Of {total:,} selected nonprompt candidates, {number('both')+number('kl'):,}
({(number('both')+number('kl'))/total:.2%}) have a recorded π±, K± or K⁰L parent.
Track kink improves separation from prompt W muons for this component, especially for kaons.
An isolation × kink prediction closes for the charged-parent subset at kink &gt; 20 and
overpredicts the full QCD target.</p>
<h2>What enters the signal region?</h2>
<p>The nominal selection has medium ID, relative isolation &lt; 0.15, beam-spot |d<sub>xy</sub>| &lt; 0.050 cm
and m<sub>T</sub> ≥ 40 GeV. Central and forward refer to |η| below and above 1.2.
Fractions use the cleaned QCD yield in each region. Rows overlap.</p>
{origin_table()}
<p>These are unweighted simulated counts. The remaining tests use π/K to mean the combined charged-parent
subset, including {number('both')-number('no_b')} with a b ancestor. The neutral-kaon sample is too small
for a separate performance estimate. The <a href="../261221_qcd_abcd_dxy_scan/report.html">0.020 cm selection</a>
retains {number('both','tight'):,} charged-parent candidates ({number('both','tight')/number('clean','tight'):.2%} of cleaned QCD).</p>
<h2>Discrimination against prompt W muons</h2>
{figure("roc_mesons","Higher curves retain more of the specified background at fixed W acceptance. Both axes show fractions on log scales.")}
<p>Standard AUC uses full unbinned scores with half weight for ties. A value of 0.5 gives chance ranking.
The first selection has no offline isolation cut and |d<sub>xy</sub>| &lt; 0.15 cm, as in the
<a href="../261221_qcd_abcd_roc/report.html">earlier ROC study</a>. The second uses the nominal signal region.
Within-bin AUC averages over charge, signed η and muon p<sub>T</sub> with each background's population fractions.</p>
{auc_table()}
<h3>At matched W leakage inside the nominal selection</h3>
{efficiency_table()}
<p>Each pair uses the same upper limit on the fraction of isolated W muons tagged.
Thresholds are rounded and identical scores stay together. In the last pair the |d<sub>xy</sub>| cut removes
the same W muons as tightening the nominal selection to 0.020 cm. Kink tags {match.B:,.0f}
charged-parent muons versus {removed:,} for displacement. The two tags retain very different amounts of direct b.</p>
<h2>What is in the isolated sideband?</h2>
<p>All kink-only cuts split the medium-ID sample at |d<sub>xy</sub>| &lt; 0.050 cm unless stated.
The failed-ID controls instead keep the full nominal medium-ID target and add a disjoint loose-ID sample.
The last row uses the WRemnants light-meson control definition.
Displacement controls span the indicated boundary up to 0.15 cm.</p>
{tag_table()}
<p>The share columns refer to QCD only. W in B/(B+D) is the fraction of isolated W muons assigned to
the control, given the indicated control and target. The fraction of W in real data requires relative yields.
Unmatched muons have no identified stable generator muon, so their origin remains uncertain.</p>
<h2>Does isolation × kink close?</h2>
<p>For each cut, A and B are nonisolated and isolated controls. C and D are the corresponding target-side
counts. Kink &gt; 20 predicts the kink ≤ 20 target inside medium ID. At that cut the π/K sample has
{ref.A:,.0f} in A, {ref.B:,.0f} in B, {ref.C:,.0f} in C and {ref.D:,.0f} in D.
The table gives 100 × (Σ BC/A divided by Σ D − 1) with MC statistical errors.</p>
{closure_table()}
<p>Simple ABCD uses 40 bins (two charges × four signed η × five muon p<sub>T</sub>).
The WRemnants selector checks the binned predictions. Missing estimates have an empty cell or a denominator
of at most one. Small denominators can bias ratios. The controls download includes a sensitivity check
replacing A by A+1. At kink &gt; 20 the charged subset gives χ² = {ref.wald:.1f} for 40 degrees of
freedom (log-ratio test, p = {ref.p_wald:.2f}). This is a generator-level separation of components.
A data estimate would also need to constrain the remaining backgrounds in the controls.</p>
<h2>How the parent is assigned</h2>
<p>Use Muon_genPartIdx to find a stable generator muon and skip muon copies to the first retained non-muon
ancestor. The input generator settings enable π±, K± and K⁰L decays. The NanoAOD fields do not store
a decay position or detector simulation track ancestry. This tag cannot identify every decay in flight or
determine where the decay occurred. A nearest same-charge match within ΔR &lt; 0.1 and a 50% relative
p<sub>T</sub> window yields {number('nearby'):,} charged-parent candidates.
A tighter requirement on the original match (same charge, ΔR &lt; 0.05 and 20% relative p<sub>T</sub>)
retains {number('tight_match'):,}. This stricter requirement can remove kinked tracks.</p>
<p>The same 2016 postVFP trigger-matched single-muon selection uses 26 &lt; p<sub>T</sub> &lt; 56 GeV and
|η| &lt; 2.4, vertex-agnostic relative PF isolation in a cone of radius 0.4 and the low-mass dimuon veto.
Cleaned QCD ({meta['nfiles']:,} files) excludes prompt matches, low-mass DY-like pairs and the specified
charmonium and bottomonium states. The prompt reference uses generator-matched W± → μν
({meta['roc_prompt']['nfiles']} files). No pileup or normalization weights enter.</p>
<p>{links} · <a href="provenance.json">Provenance</a></p></main></html>"""
    (out / "report.html").write_text(page)
