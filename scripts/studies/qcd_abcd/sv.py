"""Association of the selected muon to a secondary vertex and isolation."""

from pathlib import Path
import json

import numpy as np
import pandas as pd
from scipy.stats import rankdata
import matplotlib.pyplot as plt
from wremnants.utilities.styles import styles

from .bottom import selections
from .parent import HETA, HPT, index, pair
from .report import plot_writer, PT_LABEL
from .strata import selection, tabulate, summarize, ETA, PT
from .differential import STYLE, intervals
from .web import table, figure

LABELS = {
    "sv": "Stored SV association",
    "nominal": "Association, |dxy| < 0.05 cm",
    "loose": "Association, |dxy| < 0.30 cm",
    "parent": "Association, parent bins",
    "geometry": "Nearby SV with decay significance > 4",
    "wrem": "Nearby SV as above and SIP3D > 4",
    "dxy": "Previous |dxy| ≥ 0.05 cm split",
}


def efficiency(a, b, c, d):
    """Isolation rates with (A,B) and without (C,D) the chosen tag."""
    n1, n0 = a + b, c + d
    f1, f0 = b / n1, d / n0
    e1, e0 = np.sqrt(f1 * (1 - f1) / n1), np.sqrt(f0 * (1 - f0) / n0)
    return dict(
        n_tag=n1,
        n_no=n0,
        f_tag=f1,
        f_no=f0,
        se_tag=e1,
        se_no=e0,
        diff_pp=100 * (f1 - f0),
        se_pp=100 * np.hypot(e1, e0),
        phi=(b * c - a * d) / np.sqrt(n1 * n0 * (a + c) * (b + d)),
    )


def corr(x, y, cell=None):
    """Correlation before or after subtracting the two per-cell means."""

    def residual(z):
        z = z.astype(float)
        if cell is None:
            return z - z.mean()
        n = np.bincount(cell)
        av = np.bincount(cell, weights=z) / np.maximum(1, n)
        return z - av[cell]

    dx, dy = residual(x), residual(y)
    return (dx @ dy) / np.sqrt((dx @ dx) * (dy @ dy))


def aggregate(g, x, y, i):
    info = summarize(g)
    out = efficiency(*(float(info[k]) for k in "ABCD"))
    np.testing.assert_allclose(out["phi"], corr(x, y < 0.15), atol=1e-12)
    np.testing.assert_equal(len(y), out["n_tag"] + out["n_no"])
    # Standardize both conditional rates to the pooled population. Treat
    # its observed kinematic composition as fixed in the binomial errors.
    w = (g.n_tag + g.n_no).to_numpy() / len(y)
    std1, std0 = w @ g.f_tag, w @ g.f_no
    return dict(
        **info,
        **out,
        r=corr(x, y),
        rank_r=corr(x, rankdata(y)),
        r_within=corr(x, y, i),
        phi_within=corr(x, y < 0.15, i),
        std_tag=std1,
        std_no=std0,
        std_diff_pp=100 * (std1 - std0),
        std_se_pp=np.linalg.norm(w * g.se_pp),
        lower=int((g.diff_pp < 0).sum()),
        median_tag=np.median(y[x]),
        median_no=np.median(y[~x]),
    )


def scan(y, x):
    rows = []
    for k in (False, True):
        vals = np.sort(y[x == k].astype(float))
        for cut in np.arange(1, 121) / 200:
            m = np.searchsorted(vals, cut, side="left")
            f = m / len(vals)
            rows.append(
                dict(
                    sv=int(k),
                    cut=cut,
                    count=int(m),
                    n=len(vals),
                    eff=f,
                    se=np.sqrt(f * (1 - f) / len(vals)),
                )
            )
    return pd.DataFrame(rows)


def measure(path, out):
    meta = json.loads(Path(path).with_suffix(".json").read_text())
    assert meta["events"] == 260892222
    data = dict(np.load(path))
    tags, _ = selections(data)
    tag = tags["semileptonic"]
    assoc = data["svIdx"] >= 0
    near = data["svNear"] > 0
    assert np.min(data["svIdx"]) == -1
    mask = selection(data, tag=tag)
    assert mask.sum() == 434283
    # No use of the muon index as a row in SV_* after the vertex filter.
    audit = dict(
        associated=int((assoc & mask).sum()),
        outside=int(((data["svIdx"] >= data["svCount"]) & mask).sum()),
        empty=int((mask & assoc & (data["svCount"] == 0)).sum()),
        both=int((mask & assoc & near).sum()),
        only_near=int((mask & ~assoc & near).sum()),
    )
    y = data["iso"][mask]
    scan_table = scan(y, assoc[mask])
    summary = []
    cells = []
    for key in LABELS:
        limit = {"nominal": 0.05, "loose": 0.30}.get(key, 0.15)
        take = selection(data, tag=tag, dxy_max=limit)
        ctrl = {
            "geometry": near,
            "wrem": near & (data["sip3d"] > 4),
            "dxy": data["dxy"] >= 0.05,
        }.get(key, assoc)
        if key == "parent":
            source = dict(data, eta=data["motherEta"], pt=data["motherPt"])
            eb, pb = HETA, HPT
        else:
            source, eb, pb = data, ETA, PT
        g = tabulate(
            source,
            "mt",
            [40, np.inf],
            tag=tag,
            eta_edges=eb,
            pt_edges=pb,
            control_tag=None if key == "dxy" else ctrl,
            dxy_max=limit,
        )
        g["test"] = key
        g["dxy_max"] = limit
        i = index(
            source["eta"][take], source["pt"][take], data["q"][take], eb, pb, True
        )
        x = ctrl[take]
        y = data["iso"][take].astype(float)
        n = np.zeros((len(g), 4))
        np.add.at(n, (i, 2 * (~x) + (y < 0.15).astype(int)), 1)
        np.testing.assert_array_equal(g[list("ABCD")], n)
        for k, v in efficiency(*n.T).items():
            g[k] = v
        np.testing.assert_allclose(
            g.pred_over_truth, (g.f_tag / (1 - g.f_tag)) / (g.f_no / (1 - g.f_no))
        )
        g["r"] = [corr(x[i == j], y[i == j]) for j in range(len(g))]
        cells.append(g)
        for region, bins in [("all", g), *g.groupby("region")]:
            keep = np.isin(i, bins.index)
            summary.append(
                dict(
                    test=key,
                    region=region,
                    dxy_max=limit,
                    **aggregate(bins, x[keep], y[keep], i[keep]),
                )
            )
    frames = dict(
        cells=pd.concat(cells), summary=pd.DataFrame(summary), thresholds=scan_table
    )
    for k, f in frames.items():
        f.to_csv(out / (k + ".csv"), index=False, float_format="%.10g")
    (out / "audit.json").write_text(json.dumps(audit, indent=2))
    return frames, meta, audit


def run(args, outdir):
    out = Path(outdir)
    frames, meta, audit = measure(args.infile, out)
    save, meta = plot_writer(args, out, meta)
    sv = frames["cells"].query("test == 'sv'")
    save(rates_plot(args, frames["thresholds"], sv), "isolation")
    save(map_plot(args, sv), "association")
    report(out, frames, meta, audit)


def rates_plot(args, thresholds, sv):
    fig, (left, right) = pair(args, left=0.082, space=0.27)
    for ax in (left, right):
        ax.grid(axis="y", alpha=0.2)
        ax.tick_params(labelsize=15)
    left.axvline(0.15, color="black", ls="--", lw=1.4)
    left.text(0.16, 5.5, "0.15", fontsize=14)
    for tag, col, marker, xshift, label in [
        (0, "tab:blue", "o", -0.06, "No SV association"),
        (1, "tab:orange", "s", 0.06, "SV association"),
    ]:
        f = thresholds[thresholds.sv == tag]
        left.plot(f.cut, 100 * f.eff, color=col, lw=2.5, label=label)
        point = f[f.cut == 0.15].iloc[0]
        left.plot(0.15, 100 * point.eff, marker, color=col, ms=9)
        rates = []
        errs = []
        for _, g in sv.groupby("eta_lo"):
            w = (g.n_tag + g.n_no).to_numpy()
            w = w / w.sum()
            rates.append(100 * w @ (g.f_tag if tag else g.f_no))
            errs.append(100 * np.linalg.norm(w * (g.se_tag if tag else g.se_no)))
        right.errorbar(
            np.arange(4) + xshift,
            rates,
            yerr=errs,
            fmt=marker,
            capsize=4,
            ms=8,
            color=col,
            lw=1.8,
        )
    left.set_xlabel(styles.axis_labels["relIso"] + " threshold", fontsize=19)
    left.set_ylabel("Below threshold  (%)", fontsize=19)
    left.set_ylim(0, 102)
    left.set_xlim(0, 0.60)
    right.set_xticks(range(4), ["−2.4 to −1.2", "−1.2 to 0", "0 to 1.2", "1.2 to 2.4"])
    right.xaxis.set_minor_locator(plt.NullLocator())
    right.set_xlabel(styles.axis_labels["eta"], fontsize=19)
    right.set_xlim(-0.5, 3.5)
    right.set_ylim(15, 76)
    right.set_ylabel(r"Passing $I_{\rm rel}<0.15$  (%)", fontsize=19)
    handles, labels = left.get_legend_handles_labels()
    fig.legend(
        handles,
        labels,
        ncol=2,
        frameon=False,
        loc="upper center",
        bbox_to_anchor=(0.53, 0.995),
        fontsize=17,
    )
    return fig


def map_plot(args, sv):
    fig, axes = pair(args, top=0.835, bottom=0.31, left=0.124, space=0.38)
    fig.text(
        0.53,
        0.954,
        "SV association and isolation    /    Correlation and change in pass rate",
        ha="center",
        size=18,
    )
    for ax, q, label in zip(axes, [-1, 1], [r"$\mu^-$", r"$\mu^+$"]):
        g = sv[sv.q == q].sort_values(["eta_lo", "pt_lo"])
        phi = g.phi.to_numpy().reshape(4, 5)
        delta = g.diff_pp.to_numpy().reshape(4, 5)
        im = ax.imshow(
            phi,
            origin="lower",
            aspect="auto",
            interpolation="nearest",
            cmap="Blues_r",
            vmin=-0.25,
            vmax=-0.15,
        )
        for (i, j), v in np.ndenumerate(phi):
            color = "white" if v < -0.207 else "#081729"
            ax.text(
                j, i + 0.13, f"{v:.3f}", ha="center", va="center", size=15, color=color
            )
            ax.text(
                j,
                i - 0.185,
                f"{delta[i,j]:.1f} pp",
                ha="center",
                va="center",
                size=12,
                color=color,
            )
        ax.set_xticks(range(5), intervals(PT))
        ax.set_yticks(range(4), ["−2.4 to −1.2", "−1.2 to 0", "0 to 1.2", "1.2 to 2.4"])
        ax.minorticks_off()
        ax.tick_params(axis="both", length=0, pad=5, labelsize=14)
        ax.set_xlabel(PT_LABEL, fontsize=18, loc="center")
        ax.set_ylabel(
            label + "    " + styles.axis_labels["eta"], fontsize=19, loc="center"
        )
    cax = fig.add_axes([0.31, 0.112, 0.45, 0.025])
    cb = fig.colorbar(im, cax=cax, orientation="horizontal")
    cb.ax.minorticks_off()
    cb.ax.tick_params(labelsize=13, length=4)
    cb.set_label(
        r"$\phi$(SV association, isolation pass)    ·    darker = more negative",
        loc="center",
        fontsize=14,
    )
    return fig


def report(out, frames, meta, audit):
    sm = frames["summary"].set_index(["test", "region"])
    main = sm.loc["sv", "all"]
    cells = frames["cells"]
    t = cells[cells.test == "sv"]
    raw = []
    adjusted = []
    for region in ("all", "central", "forward"):
        x = sm.loc["sv", region]
        raw.append(
            [
                region.capitalize(),
                f"{int(x.n_tag):,}",
                f"{100*x.f_tag:.2f}%",
                f"{int(x.n_no):,}",
                f"{100*x.f_no:.2f}%",
                f"{x.diff_pp:+.2f} ± {x.se_pp:.2f}",
                f"{x.r:+.3f}",
                f"{x.phi:+.3f}",
            ]
        )
        adjusted.append(
            [
                region.capitalize(),
                f"{100*x.std_tag:.2f}%",
                f"{100*x.std_no:.2f}%",
                f"{x.std_diff_pp:+.2f} ± {x.std_se_pp:.2f}",
                f"{x.r_within:+.3f}",
                f"{x.phi_within:+.3f}",
            ]
        )
    checks = []
    for key, label in LABELS.items():
        x = sm.loc[key, "all"]
        checks.append(
            [
                label,
                f"{100*x.n_tag/(x.n_tag+x.n_no):.1f}%",
                f"{100*x.f_tag:.2f}%",
                f"{100*x.f_no:.2f}%",
                f"{x.std_diff_pp:+.2f} ± {x.std_se_pp:.2f}",
                f"{x.phi_within:+.3f}",
                f"{int(x.lower)} / {int(x.cells)}",
            ]
        )
    rows = []
    for key in ("sv", "dxy"):
        for region in ("central", "forward", "all"):
            x = sm.loc[key, region]
            rows.append(
                [
                    "SV" if key == "sv" else "|dxy|",
                    region.capitalize(),
                    f"{x.phi:+.4f}",
                    f"{x.std_diff_pp:+.2f} ± {x.std_se_pp:.2f}",
                    f"{int(x.D):,}",
                    f"{x.pred:,.0f}",
                    f"{x.bias:+.1f} ± {x.err:.1f}%",
                ]
            )
    cmssw = "https://github.com/WMass/cmssw/blob/267efac48a26c27343fa54117e8237efc374f848/PhysicsTools"
    page = f"""<!doctype html><html lang="en"><meta charset="utf-8">
<meta name="viewport" content="width=device-width,initial-scale=1">
<title>Muon isolation and secondary vertices in direct semileptonic b decays</title>{STYLE}
<main><div class="kicker">CMS SIMULATION &nbsp; / &nbsp; 2016 POSTVFP &nbsp; / &nbsp; 21 DEC 2026</div>
<h1>Muon isolation and secondary vertices in direct semileptonic b decays</h1>
<p class="lead"><b>Muons associated with a secondary vertex pass isolation less frequently in all 40 muon bins.</b>
At the same charge, η and p<sub>T</sub> distribution the pass rate is {100*main.std_tag:.2f}% with an SV association and {100*main.std_no:.2f}% without.
The difference is {main.std_diff_pp:+.2f} ± {main.std_se_pp:.2f} percentage points. This dependence makes a simple transfer between the categories unreliable.</p>
<p><a href="#bins">Kinematic bins</a> · <a href="#checks">Alternative SV definitions</a> · <a href="#closure">Comparison with dxy</a> · <a href="#definition">Association and downloads</a></p>
<h2>Two categories of reconstructed muons</h2>
<p>Take the selected muon’s stored SV association (<code>Muon_svIdx ≥ 0</code>) versus no recorded association (<code>−1</code>).
Both groups consist of generator-tagged direct semileptonic b decays. This split measures reconstruction of a vertex linked to the muon.
The main test keeps the previous {int(main.n_tag+main.n_no):,} events with |d<sub>xy</sub>| &lt; 0.15 cm so the two methods use identical inputs.</p>
{table(["Muon η","With SV","Pass with SV","Without SV","Pass without SV","Gap (pp)","r","φ"],raw)}
<p>Central means |η| &lt; 1.2, forward means 1.2 ≤ |η| &lt; 2.4. All gaps are the tagged rate minus the untagged rate.
The point-biserial correlation <b>r</b> is Pearson’s r of the association flag with the <em>numerical</em> relative isolation.
The binary correlation <b>φ</b> uses the <em>pass</em> decision I<sub>rel</sub> &lt; 0.15.
Larger isolation values imply a lower chance to pass, explaining the opposite signs.
The pooled Spearman rank correlation with I<sub>rel</sub> is {main.rank_r:+.3f}. The medians are {main.median_tag:.3f} with an association and {main.median_no:.3f} without.</p>
{figure("isolation","Left, cumulative fraction passing a range of isolation cuts in each category. Right, isolation pass rates at 0.15 with matched charge and muon pT distributions in each η interval. Statistical errors are smaller than the markers.")}
<h2 id="bins">At the same muon kinematics</h2>
<p>Both categories are standardized to the combined event distribution over charge × four signed η intervals × five muon p<sub>T</sub> intervals.
We calculate rates within each bin and average with the same weights. Within-bin correlations subtract the bin mean of each variable before pooling the residuals.
The uncertainties on rate gaps are binomial, with the observed bin weights held fixed.</p>
{table(["Muon η","Pass with SV","Pass without SV","Gap (pp)","Within-bin r","Within-bin φ"],adjusted)}
{figure("association","Each cell gives φ for SV association versus isolation pass and the change in pass rate in percentage points. The color scale spans the observed negative correlations.")}
<p>Individual gaps span {t.diff_pp.min():.1f} to {t.diff_pp.max():.1f} percentage points. Correlations with the continuous isolation value range from {t.r.min():+.3f} to {t.r.max():+.3f}. The downloadable cell table includes both coefficients, all four counts, statistical errors and two-sided Fisher p-values.</p>
<h2 id="checks">Robustness to the definition of the split</h2>
{table(["Tag or variation","Tagged","Pass tagged","Pass untagged","Matched gap (pp)","Within-bin φ","Bins with lower rate"],checks)}
<p>The 0.05 cm variation uses the nominal muon selection. The 0.30 cm variation uses the full loose skim.
The parent variation controls for charge and generator parent η and p<sub>T</sub> following the <a href="../261221_qcd_abcd_parent/report.html">parent study</a>, retaining all kinematic tails.
For the geometric check, a nearby SV has ΔR &lt; 0.1 and three-dimensional decay length significance above four. The WRemnants nonprompt tag adds muon SIP3D &gt; 4.
These are alternative binary tags applied to the same events.</p>
<h2 id="closure">Correlation and ABCD measure different aspects of the split</h2>
{table(["Control tag","Muon η","Pooled φ","Matched gap (pp)","Isolated untagged","ABCD prediction","Bias"],rows)}
<p>Each tag defines a different target. In each of the 40 muon bins A and B are tagged fail and pass counts, C and D are untagged fail and pass counts.
The prediction C × B/A transfers the tagged isolation odds to the untagged sample. Bias is 100 × (Σ prediction / Σ D − 1), with independent Poisson errors.
The displaced tag selects 0.05 ≤ |d<sub>xy</sub>| &lt; 0.15 cm.
Its small pooled φ hides opposite central and forward changes. The binary correlation also depends on how common a tag is, so compare the conditional pass rates as well.</p>
<h2 id="definition">What the SV flag means</h2>
<p>The local WMass CMSSW <a href="{cmssw}/NanoAOD/python/muons_cff.py#L214">muon definition</a> stores the first vertex key assigned through a
<a href="{cmssw}/PatAlgos/plugins/PATObjectCrossLinker.cc#L196-L208">shared source candidate</a>.
The <a href="{cmssw}/NanoAOD/plugins/VertexTableProducer.cc#L166-L174">SV table</a> applies a later decay length selection.
Of {audit["associated"]:,} stored associations, {audit["outside"]:,} have indices outside the output SV array, including {audit["empty"]:,} in events with an empty output array.
We use only the association flag and never use that index to retrieve SV properties.
The independent geometric tag overlaps {audit["both"]:,} linked muons and includes another {audit["only_near"]:,} without a stored link. Proximity alone need not mean the muon is a vertex daughter.</p>
<p>Unit weights, {meta["sample"]}, {meta["events"]:,} generated events. The <a href="../261221_qcd_abcd_b/report.html">direct semileptonic tag and vetoes</a> are unchanged.
The matched stable muon must have an open b hadron as first recorded non-muon parent and an appropriately signed muon neutrino from the same parent.
Keep m<sub>T</sub> ≥ 40 GeV, 26 &lt; p<sub>T</sub>(μ) &lt; 56 GeV, beam-spot |d<sub>xy</sub>| and vertex-agnostic PF relative isolation in a cone of radius 0.4.
The association does not establish the physical cause of the isolation difference.</p>
<p><a href="summary.csv">Summary</a> · <a href="cells.csv">Cell counts and correlations</a> · <a href="thresholds.csv">Isolation scan</a> · <a href="audit.json">SV checks</a> · <a href="provenance.json">Provenance</a></p>
<p>For the primary comparison select test = sv. Rates in CSV files are fractions. Columns ending in _pp are percentage points. K is truth / prediction.</p></main></html>"""
    (out / "report.html").write_text(page)
