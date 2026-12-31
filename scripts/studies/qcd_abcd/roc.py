"""Event-level ROC and working points for local ABCD variables."""

from pathlib import Path
import hashlib
import json

import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
from wums import plot_tools

from .strata import ETA, PT
from .parent import index
from .web import figure, table
from .differential import STYLE
from .report import plot_writer

LABELS = {
    "iso": "Isolation",
    "dxy": "|dxy|",
    "segmentComp": "Segment compatibility",
    "trkKink": "Track kink",
}
WORKING = {"iso": 0.15, "dxy": 0.05, "segmentComp": 0.8, "trkKink": 10.0}
TITLE = {"direct": "Direct semileptonic b", "clean": "Cleaned QCD"}


def load(path, prompt):
    path = Path(path)

    def read(file):
        with np.load(file) as f:
            mask = (f["reco"] == 0) & (f["dxy"] < 0.15)
            if not prompt:
                mask &= (f["prompt"] == 0) & ((f["pairs"] & 127) == 0)
            x = {k: f[k][mask] for k in [*LABELS, "medium", "eta", "pt", "q", "mt"]}
            if not prompt:
                x["direct"] = (
                    (f["bHadron"][mask] > 0)
                    & (f["mother"][mask] == f["bHadron"][mask])
                    & (f["muNu"][mask] == 1)
                )
            return x

    good = read(path)
    bad = read(path.with_name(path.stem + "_failID.npz"))
    assert good["medium"].min() == 1 and bad["medium"].max() == 0
    d = {k: np.concatenate([good[k], bad[k]]) for k in good}
    d["cell"] = index(d["eta"], d["pt"], d["q"], ETA, PT, True)
    return d


def ranks(v):
    # Positive class = nonprompt, so larger scores must be less prompt-like.
    return np.unique(v, return_counts=True)


def auc(w, q, curves=None, wp=None):
    """Exact pair-ranking AUC, with half weight for ties and a DeLong error."""
    values = np.union1d(w[0], q[0])
    a = np.zeros(len(values), float)
    b = a.copy()
    a[np.searchsorted(values, w[0])] = w[1]
    b[np.searchsorted(values, q[0])] = q[1]
    nw, nq = a.sum(), b.sum()
    assert min(nw, nq) > 1
    p = np.cumsum(a) / nw
    t = np.cumsum(b) / nq
    # For a W score, count strictly larger QCD scores plus half of ties.
    win_w = 1 - t + 0.5 * b / nq
    win_q = p - 0.5 * a / nw
    score = a @ win_w / nw
    np.testing.assert_allclose(score, b @ win_q / nq, atol=1.0e-12)
    se = np.sqrt(
        a @ ((win_w - score) ** 2) / (nw * (nw - 1))
        + b @ ((win_q - score) ** 2) / (nq * (nq - 1))
    )
    result = dict(
        n_prompt=int(nw),
        n_nonprompt=int(nq),
        auc=score,
        auc_se=se,
        legacy_area=1 - score,
    )
    if curves is None:
        return result
    p = np.r_[0.0, p]
    t = np.r_[0.0, t]
    np.testing.assert_allclose(np.trapezoid(t, p), 1 - score, atol=1.0e-12)
    # Achievable tails only. No random splitting of tied scores.
    for rate in (0.001, 0.01, 0.05, 0.10):
        j = np.searchsorted(p, 1 - rate, side="left")
        cut = values[j - 1]
        wp.append(dict(budget=rate, prompt=1 - p[j], nonprompt=1 - t[j], threshold=cut))
    # Thin only the lines to draw, after computing exact AUC and efficiencies.
    grid = np.unique(
        np.r_[np.linspace(0, 1, 1501), 1 - np.geomspace(1.0e-7, 1.0, 1100)]
    )
    ids = np.searchsorted(p, grid).clip(max=len(p) - 1)
    k = np.unique(np.r_[0, ids, np.maximum(0, ids - 1), len(p) - 1])
    curves.append(pd.DataFrame(dict(prompt=p[k], nonprompt=t[k])))
    return result


def split(v, cell):
    idx = np.argsort(cell, kind="stable")
    return [
        ranks(x)
        for x in np.split(v[idx], np.cumsum(np.bincount(cell, minlength=40))[:-1])
    ]


def tagged(d, key, cut):
    if key == "segmentComp":
        return d[key] < cut
    if key == "trkKink":
        return d[key] > cut
    return d[key] >= cut


def tag_rates(d, key, base):
    associated = tagged(d, key, WORKING[key])
    if key in ("segmentComp", "trkKink"):
        # Previous segment and kink controls kept the small-dxy requirement.
        fid = base & (d["dxy"] < 0.05)
    else:
        fid = base
    masks = dict(common=base)
    if fid is not base:
        masks.update(control=fid)
    if key != "iso":
        masks.update(isolated=fid & (d["iso"] < 0.15), anti=fid & (d["iso"] >= 0.15))
    else:
        masks.update(small_dxy=base & (d["dxy"] < 0.05))
    return {k: (int(m.sum()), int(associated[m].sum())) for k, m in masks.items()}


def measure(args, out):
    w, q = load(args.promptSkim, True), load(args.infile, False)
    meta = json.loads(Path(args.infile).with_suffix(".json").read_text())
    doc = Path(args.promptSkim).with_suffix(".json")
    wm = json.loads(doc.read_text())
    assert set(wm["sample"]) == {"Wplusmunu_2016PostVFP", "Wminusmunu_2016PostVFP"}
    meta["roc_prompt"] = {k: v for k, v in wm.items() if k != "files"}
    meta["roc_prompt"].update(
        nfiles=len(wm["files"]),
        manifest_sha256=hashlib.sha256(doc.read_bytes()).hexdigest(),
    )
    assert (
        wm["code_sha256"]
        == hashlib.sha256(Path(__file__).with_name("skim.py").read_bytes()).hexdigest()
    )
    scores, curves, operating, rates, cells = [], [], [], [], []

    def masks(d):
        medium = d["medium"] == 1
        high = d["mt"] >= 40
        return dict(
            high=medium & high,
            inclusive=medium,
            small=medium & high & (d["dxy"] < 0.05),
            isolated=medium & high & (d["iso"] < 0.15),
            preID=high,
        )

    mw, mq = masks(w), masks(q)
    assert mq["high"].sum() == 628345 and (mq["high"] & q["direct"]).sum() == 434283
    for window, wmask in mw.items():
        print(window, int(wmask.sum()), int(mq[window].sum()), flush=True)
        for key in LABELS:
            if window == "isolated" and key == "iso":
                continue
            sign = -1 if key == "segmentComp" else 1
            x = sign * w[key][wmask]
            wr = ranks(x)
            wrates = tag_rates(w, key, wmask)
            compare = window == "high"
            if compare:
                wbins = split(x, w["cell"][wmask])
            for source in TITLE:
                mask = mq[window]
                if source == "direct":
                    mask = mask & q["direct"]
                info = dict(window=window, source=source, variable=key)
                y = sign * q[key][mask]
                points, wp = [], []
                res = auc(wr, ranks(y), points, wp)
                curves.append(points[0].assign(**info))
                for row in wp:
                    row["threshold"] *= sign
                    operating.append(dict(**info, **row))
                if compare:
                    qc = split(y, q["cell"][mask])
                    result = [auc(a, b) for a, b in zip(wbins, qc)]
                    ww = np.array([r["n_nonprompt"] for r in result], float) / len(y)
                    res["matched"] = ww @ np.array([r["auc"] for r in result])
                    res["matched_se"] = np.linalg.norm(
                        ww * np.array([r["auc_se"] for r in result])
                    )
                    for i, r in enumerate(result):
                        k = i // 5 % 4
                        j = i % 5
                        cells.append(
                            dict(
                                **info,
                                q=2 * (i // 20) - 1,
                                eta_lo=ETA[k],
                                eta_hi=ETA[k + 1],
                                pt_lo=PT[j],
                                pt_hi=PT[j + 1],
                                weight=ww[i],
                                **r,
                            )
                        )
                scores.append(dict(**info, **res))
                qrates = tag_rates(q, key, mask)
                for region, (nw, a) in wrates.items():
                    nq, b = qrates[region]
                    if not nw or not nq:
                        continue
                    rates.append(
                        dict(
                            **info,
                            region=region,
                            cut=WORKING[key],
                            n_prompt=nw,
                            tag_prompt=a,
                            n_nonprompt=nq,
                            tag_nonprompt=b,
                            prompt=a / nw,
                            nonprompt=b / nq,
                            enrichment=(b / nq) / (a / nw) if a else np.nan,
                        )
                    )
    frames = dict(
        scores=pd.DataFrame(scores),
        rates=pd.DataFrame(rates),
        efficiencies=pd.DataFrame(operating),
        cells=pd.DataFrame(cells),
        curves=pd.concat(curves, ignore_index=True),
    )
    for k, f in frames.items():
        f.to_csv(out / (k + ".csv"), float_format="%.11g", index=False)
    return frames, meta


def run(args, outdir):
    out = Path(outdir)
    frames, meta = measure(args, out)
    save, meta = plot_writer(args, out, meta)
    for source in TITLE:
        save(roc_plot(args, frames, source), "roc_" + source)
        save(roc_plot(args, frames, source, True), "tails_" + source)
    write_report(out, frames, meta)


def roc_plot(args, frames, source, tail=False):
    def get(k):
        f = frames[k]
        return f[(f.window == "high") & (f.source == source)]

    lines = get("curves")
    summary = get("scores").set_index("variable")
    cuts = get("rates")
    cuts = cuts[cuts.region == "common"].set_index("variable")
    fig, ax = plot_tools.figure(
        None,
        xlabel="Prompt tag efficiency" if tail else "Prompt efficiency",
        ylabel="Nonprompt tag efficiency" if tail else "Nonprompt efficiency",
        automatic_scale=False,
        width_scale=1.28,
        grid=False,
        xlim=(1e-6, 1) if tail else (0, 1),
        ylim=(1e-4, 1) if tail else (0, 1),
        logx=tail,
        logy=tail,
    )
    fig.subplots_adjust(left=0.16, bottom=0.15, right=0.97, top=0.84)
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
    ax.set_title("2016 postVFP   (13 TeV)", loc="right", fontsize=16, pad=10)
    fig.text(
        0.16,
        0.915,
        TITLE[source] + r"    /    $W^\pm\to\mu\nu$    /    $m_\mathrm{T}\geq40$ GeV",
        fontsize=17,
    )
    ax.plot([0, 1], [0, 1], ls="--", color="0.4", lw=1.2)
    ax.grid(alpha=0.22)
    ax.tick_params(labelsize=15)
    colors = plt.get_cmap("tab10")
    for i, key in enumerate(LABELS):
        g = lines[lines.variable == key]
        x, y = g.prompt.values, g.nonprompt.values
        p, q = cuts.loc[key, ["prompt", "nonprompt"]]
        if tail:
            x, y = 1 - x, 1 - y
        else:
            p, q = 1 - p, 1 - q
        name = LABELS[key] if key != "dxy" else r"$|d_{xy}^{\rm BS}|$"
        text = f"{name}   {summary.loc[key,'auc']:.3f}"
        ax.plot(x, y, color=colors(i), lw=2.2, marker="none", label=text)
        ax.plot(
            p,
            q,
            marker=["o", "s", "D", "^"][i],
            color=colors(i),
            markersize=9,
            ls="none",
            mec="white",
            mew=0.8,
            clip_on=False,
            zorder=4,
        )
    ax.legend(
        loc="lower right" if tail else "upper left",
        frameon=True,
        facecolor="white",
        fontsize=15,
        title="Standard AUC",
        title_fontsize=15,
        ncol=1,
    )
    return fig


def write_report(out, frames, meta):
    cuts = dict(
        iso="Relative isolation ≥ 0.15",
        dxy="|d<sub>xy</sub>| ≥ 0.05 cm",
        segmentComp="Segment compatibility &lt; 0.8",
        trkKink="Track kink &gt; 10",
    )
    scores = frames["scores"].set_index(["window", "source", "variable"])
    rates = frames["rates"].set_index(["window", "region", "source", "variable"])
    budget = frames["efficiencies"].set_index(
        ["window", "source", "variable", "budget"]
    )

    def percent(x):
        return f"{x:.4%}" if x < 0.001 else f"{x:.2%}"

    def auc_table():
        rows = []
        for key, name in LABELS.items():
            direct, clean = [scores.loc["high", src, key] for src in TITLE]
            rows.append(
                [
                    name,
                    f"{direct.auc:.4f} ± {direct.auc_se:.4f}",
                    f"{direct.matched:.4f}",
                    f"{clean.auc:.4f} ± {clean.auc_se:.4f}",
                    f"{clean.matched:.4f}",
                ]
            )
        return table(
            ["Variable", "Direct b", "Within bins", "Cleaned QCD", "Within bins"], rows
        )

    def rates_table(region):
        rows = []
        for key, cut in cuts.items():
            if region == "isolated" and key == "iso":
                continue
            a, b = [rates.loc["high", region, src, key] for src in TITLE]
            rows.append(
                [
                    cut,
                    percent(a.prompt),
                    percent(a.nonprompt),
                    f"{a.enrichment:.2f}×",
                    percent(b.nonprompt),
                    f"{b.enrichment:.2f}×",
                ]
            )
        return table(
            [
                "Sideband",
                "W tagged",
                "Direct b tagged",
                "b/W gain",
                "QCD tagged",
                "QCD/W gain",
            ],
            rows,
        )

    def budget_table():
        rows = []
        for key, name in LABELS.items():
            a, b = [budget.loc["high", src, key, 0.01] for src in TITLE]
            sign = "&lt;" if key == "segmentComp" else "&gt;"
            rows.append(
                [
                    name,
                    f"{sign} {a.threshold:.5g}" + (" cm" if key == "dxy" else ""),
                    percent(a.prompt),
                    percent(a.nonprompt),
                    percent(b.nonprompt),
                ]
            )
        return table(
            ["Variable", "Tag if", "W tagged", "Direct b tagged", "Cleaned QCD tagged"],
            rows,
        )

    def checks():
        rows = []
        for src, label in TITLE.items():
            for key, name in LABELS.items():
                row = [label, name]
                for w in ("high", "inclusive", "small", "isolated", "preID"):
                    row.append(
                        "—"
                        if (w, src, key) not in scores.index
                        else f"{scores.loc[w,src,key].auc:.4f}"
                    )
                rows.append(row)
        return table(
            [
                "Sample",
                "Variable",
                "Baseline",
                "Any m<sub>T</sub>",
                "Small |d<sub>xy</sub>|",
                "Isolated",
                "Relax ID",
            ],
            rows,
        )

    def figures(src):
        return (
            '<div class="plots">'
            + figure("roc_" + src, "Prompt selection. Lower curves separate better.")
            + figure(
                "tails_" + src,
                "Sideband selection on log scales. Higher curves separate better.",
            )
            + "</div>"
        )

    cols = [
        ("scores", "AUC and errors"),
        ("rates", "Sideband counts"),
        ("efficiencies", "Fixed W rates"),
        ("cells", "All 40 bins"),
        ("curves", "ROC points"),
    ]
    links = " · ".join(f'<a href="{k}.csv">{v}</a>' for k, v in cols)
    a, b = [scores.loc["high", src, "iso"] for src in TITLE]
    page = f"""<!doctype html><html lang="en"><meta charset="utf-8">
<meta name="viewport" content="width=device-width,initial-scale=1">
<title>Prompt and nonprompt muon separation for ABCD</title>{STYLE}
<style>.plots{{display:grid;grid-template-columns:1fr 1fr;gap:1em}}.plots figure{{min-width:0}}
@media(max-width:800px){{.plots{{grid-template-columns:1fr}}}}</style>
<main><div class="kicker">CMS SIMULATION &nbsp; / &nbsp; 2016 POSTVFP &nbsp; / &nbsp; 21 DEC 2026</div>
<h1>Which muon variables enrich the nonprompt sideband?</h1>
<p class="lead">Isolation and beam-spot |d<sub>xy</sub>| separate prompt W muons from direct b decays.
Segment compatibility and track kink give almost the same acceptance for both sources.
Their small direct-b closure biases leave the control region vulnerable to prompt contamination.</p>
<p>The baseline contains {a.n_prompt:,.0f} prompt W muons and {b.n_nonprompt:,.0f} cleaned QCD muons,
including {a.n_nonprompt:,.0f} direct semileptonic b decays. All events have unit weight.
The baseline uses medium ID, |d<sub>xy</sub>| &lt; 0.15 cm and m<sub>T</sub> ≥ 40 GeV,
with no offline isolation cut. None of the four scores uses m<sub>T</sub>.</p>
<h2>Ranking power</h2>
{auc_table()}
<p>Standard AUC is the probability that a nonprompt muon ranks as more nonprompt than a prompt
muon, counting ties by half. An AUC of 0.5 gives chance ranking and 1 gives perfect separation.
Smaller segment compatibility and larger values of the other three scores define the nonprompt direction.
Uncertainties are one statistical standard error from the two samples (DeLong).</p>
<p>Within-bin AUC compares muons in the same charge, signed η and p<sub>T</sub> bin, then averages
the 40 AUCs with that background's population fractions. This checks for discrimination due to different kinematic spectra.</p>
<h2>At the same prompt leakage</h2>
<p>Each threshold selects as many nonprompt muons as possible with at most 1% of W muons passing
in the indicated direction. Identical scores stay together. Thresholds are rounded for display.</p>
{budget_table()}
<p>Isolation has the highest overall AUC. At low W acceptance, |d<sub>xy</sub>| retains more background.
Track kink gives some enrichment in the extreme tail of the mixture. With at most 0.1% of W muons
tagged it keeps {budget.loc['high','clean','trkKink',.001].nonprompt:.2%} of cleaned QCD, compared with
{budget.loc['high','clean','dxy',.001].nonprompt:.2%} for |d<sub>xy</sub>|. Changing a threshold also
changes the ABCD regions, so these comparisons alone do not establish closure.</p>
<h2>At the ABCD cuts</h2>
<p>These are the marked points in the plots, all evaluated on the same baseline. Gain is the factor
by which applying the cut changes the background-to-W ratio. A gain of 1 leaves that ratio unchanged.
Absolute purity in data depends on the starting yields.</p>
{rates_table("common")}
<h3>In the isolated control region</h3>
<p>Here the denominators already pass relative isolation &lt; 0.15.
For segment compatibility and track kink they also pass |d<sub>xy</sub>| &lt; 0.05 cm, matching the
<a href="../261221_qcd_abcd_local/report.html">previous ABCD tests</a>. The displaced control
uses 0.05 ≤ |d<sub>xy</sub>| &lt; 0.15 cm.</p>
{rates_table("isolated")}
<h2>ROC curves</h2>
<p>The left plots follow the WRemnants convention with prompt acceptance on the horizontal axis and
nonprompt acceptance on the vertical axis. Their geometric area is 1 − standard AUC. The right plots
show the complementary sideband efficiencies. Both legends give standard AUC computed from all events
before thinning the plotted points.</p>
<h3>Direct semileptonic b decays</h3>{figures("direct")}
<h3>Cleaned QCD mixture</h3>{figures("clean")}
<h2>Selection checks</h2>
<p>Each column changes one requirement relative to baseline. The checks remove the m<sub>T</sub> cut,
tighten |d<sub>xy</sub>| to &lt; 0.05 cm, require isolation &lt; 0.15, or add candidates failing medium ID.
The last check retains the trigger and global high-purity track requirements, preferring a passing candidate when present.</p>
{checks()}
<h2>Sample and reproducibility</h2>
<p>W± → μν ({meta['roc_prompt']['nfiles']} files) uses a reconstructed muon matched to a prompt post-FSR
generator muon. The QCD sample ({meta['nfiles']:,} files) removes prompt matches, low-mass DY-like pairs
and the J/ψ, ψ(2S) and Υ(1S–3S) contributions. Both samples apply the reconstructed low-mass dimuon veto.
The direct subset requires a matched muon whose first non-muon parent is an open b hadron
with a charge-compatible muon neutrino in the same decay. The two background samples overlap.</p>
<p>The trigger-matched muon has 26 &lt; p<sub>T</sub> &lt; 56 GeV and |η| &lt; 2.4.
Both samples use the same track, resolution smearing and XY-corrected DeepMET prescription.
The isolation score is vertex-agnostic relative PF isolation with cone radius 0.4.
These efficiencies describe the selected simulation, including trigger effects.</p>
<p>{links} · <a href="provenance.json">Provenance</a></p></main></html>"""
    (out / "report.html").write_text(page)
