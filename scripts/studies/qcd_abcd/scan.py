"""Scan a common displacement boundary for isolation × beam-spot dxy ABCD."""

from pathlib import Path
import hashlib
import json

import numpy as np
import pandas as pd
import matplotlib.pyplot as plt

from .strata import ETA, PT, W, selection
from .parent import index, pair
from .local import framework, diagnostics, estimate, region_masks
from .report import plot_writer
from .web import figure, table
from .differential import STYLE, intervals

MICRONS = np.arange(50, 501, 10)
CUTS = MICRONS / 10000.0
W_BUDGET = 0.001
SAMPLES = ("direct", "clean")
NAMES = ("Direct semileptonic b", "Cleaned QCD")


def cube(d, cell, mask):
    """Fill all boundaries together. Values equal to a boundary are displaced."""
    dx = d["dxy"][mask]
    slot = np.searchsorted(CUTS.astype(dx.dtype), dx, side="right")
    code = 2 * cell[mask] + (d["iso"][mask] < 0.15)
    m = len(CUTS) + 1
    n = np.bincount(code * m + slot, minlength=80 * m).reshape(40, 2, m)
    below = np.cumsum(n, axis=-1)
    inside = below[:, :, :-1]
    return (
        np.concatenate([below[:, :, -1:] - inside, inside], axis=1)
        .transpose(2, 0, 1)
        .astype(float)
    )


def paired_error(n, ref):
    """Propagate a difference between two nested selections via disjoint dxy bands."""

    def derivatives(t):
        a, b, c, d = t.T
        p = b * c / a
        return (
            np.stack(
                (-p / a, p / b, p / c, np.full_like(a, -p.sum() / d.sum())), axis=1
            )
            / d.sum()
        )

    g, h = derivatives(n), derivatives(ref)
    moved = n[:, :2] - ref[:, :2]
    np.testing.assert_equal(moved, ref[:, 2:] - n[:, 2:])
    assert moved.min() >= 0
    v = (
        ref[:, :2] * (g[:, :2] - h[:, :2]) ** 2
        + n[:, 2:] * (g[:, 2:] - h[:, 2:]) ** 2
        + moved * (g[:, :2] - h[:, 2:]) ** 2
    ).sum()
    return 100 * np.sqrt(v)


def prompt(path):
    path = Path(path)
    doc = path.with_suffix(".json")
    wm = json.loads(doc.read_text())
    assert set(wm["sample"]) == {"Wplusmunu_2016PostVFP", "Wminusmunu_2016PostVFP"}
    wm["nfiles"] = len(wm.pop("files"))
    wm["manifest_sha256"] = hashlib.sha256(doc.read_bytes()).hexdigest()
    with np.load(path) as data:
        d = {
            k: data[k] for k in ("dxy", "iso", "medium", "reco", "mt", "q", "eta", "pt")
        }
    cell = index(d["eta"], d["pt"], d["q"], ETA, PT, True)
    take = (d["reco"] == 0) & (d["dxy"] < 0.15) & (d["medium"] == 1)
    h = cube(d, cell, take & (d["mt"] >= 40))
    t = cube(d, cell, take)
    assert h[-1, :, 1].sum() == 406 and h[-1, :, 3].sum() == 7697035
    leak = t[:, :, 1].sum(axis=1) / t[0, :, [1, 3]].sum()
    choice = int(np.flatnonzero(leak <= W_BUDGET)[0])
    wm.update(reference_um=int(MICRONS[choice]), max_isolated_leakage=W_BUDGET)
    return {"inclusive": t, "high": h}, wm


def raw_rows(n, ref, w, wref, info, cells, rows):
    start = len(rows)
    diagnostics(n, info, cells, rows)
    for i, k in enumerate("ABCD"):
        cells[-1]["W_" + k] = w[:, i].astype(int)
    for row in rows[start:]:
        sel = region_masks(40)[row["region"]]
        a, b, c, d = w[sel].sum(axis=0)
        eff = b / (b + d)
        frac = row["B"] / (row["B"] + row["D"])
        row.update(
            W_A=int(a),
            W_B=int(b),
            W_C=int(c),
            W_D=int(d),
            w_leak=eff,
            w_leak_se=np.sqrt(eff * (1 - eff) / (b + d)),
            w_loss=1 - d / wref[sel, 3].sum(),
            efficiency=frac,
            enrichment=frac / eff,
            delta_bias=row["bias"] - estimate(ref[sel])["bias"],
            delta_se=paired_error(n[sel], ref[sel]),
        )
    q = n.sum(axis=0)
    a, b, c, d = q
    np.testing.assert_equal([a + c, b + d], ref.sum(axis=0)[:2] + ref.sum(axis=0)[2:])


def calibrate(train, test, info, validation, detail=None):
    """Disjoint training and validation event sets. No W kinematics in K."""
    assert min(train.min(), test.min()) > 1
    a, b, c, d = train.T
    k = a * d / (b * c)
    vk = (1 / train).sum(axis=1)
    if detail is not None:
        cols = {name: test[:, j].astype(int) for j, name in enumerate("ABCD")}
        tcols = {
            "train_" + name: train[:, j].astype(int) for j, name in enumerate("ABCD")
        }
        detail.append(
            pd.DataFrame(
                dict(
                    **info,
                    cell=np.arange(len(k)),
                    **tcols,
                    **cols,
                    K=k,
                    K_se=k * np.sqrt(vk),
                )
            )
        )
    for name, sel in region_masks(len(k)).items():
        for method in ("simple", "corrected"):
            pars = (
                {}
                if method == "simple"
                else dict(
                    scale=k[sel],
                    extra=vk[sel],
                    finite_scale=(b / (b + 1) * c / (c + 1))[sel],
                )
            )
            validation.append(
                dict(**info, region=name, method=method, **estimate(test[sel], **pars))
            )


def crossfit(total, signal, even, odd_high, info, results):
    """Train K on each half and apply it to the other half's high-mT events.

    Propagate errors in independent event groups, including a group's dual
    role in predicting its own half and training the opposite half.
    """
    train = np.stack([even, total - even])
    test = np.stack([signal - odd_high, odd_high])
    assert np.all(train >= test) and test.min() > 1
    a, b, c, d = np.moveaxis(train, -1, 0)
    x, y, z, t = np.moveaxis(test, -1, 0)
    p = (a * d / (b * c))[::-1] * y * z / x
    stabilized = (a * d / ((b + 1) * (c + 1)))[::-1] * y * z / (x + 1)
    gtrain = p[::-1, :, None] * np.array([1, -1, -1, 1]) / train
    gtest = p[:, :, None] * np.array([-1, 1, 1, 0]) / test
    for region, sel in region_masks(len(total)).items():
        truth = t[:, sel].sum()
        ratio = p[:, sel].sum() / truth
        adj = gtest.copy()
        adj[:, :, 3] -= ratio
        var = ((train - test) * gtrain**2 + test * (gtrain + adj) ** 2)[:, sel].sum()
        results.append(
            dict(
                **info,
                region=region,
                D=int(truth),
                pred=p[:, sel].sum(),
                bias=100 * (ratio - 1),
                err=100 * np.sqrt(var) / truth,
                finite_bias=100 * (stabilized[:, sel].sum() / truth - 1),
                minAB=int(test[:, sel, :2].min()),
            )
        )


def measure(args, out):
    w, wm = prompt(args.qcdDxyScan)
    path = Path(args.infile)
    meta = json.loads(path.with_suffix(".json").read_text())
    meta.update(roc_prompt=wm)
    with np.load(path) as f:
        mask = selection(f, sample="inclusive") & (f["medium"] == 1)
        d = {
            k: f[k][mask]
            for k in (
                "pt",
                "eta",
                "q",
                "mt",
                "ptW",
                "iso",
                "dxy",
                "fold",
                "bHadron",
                "mother",
                "muNu",
            )
        }
    sl = (d["bHadron"] > 0) & (d["bHadron"] == d["mother"]) & (d["muNu"] == 1)
    even = d["fold"] == 0
    high = d["mt"] >= 40
    idx = index(d["eta"], d["pt"], d["q"], ETA, PT, True)
    tables, cells, rows, validation, detail, slices, combined = (
        [],
        [],
        [],
        [],
        [],
        [],
        [],
    )
    for sample, take in zip(SAMPLES, [sl, np.ones_like(sl)]):
        full = cube(d, idx, take)
        signal = cube(d, idx, take & high)
        expected = (
            [6881, 6323, 224069, 197010]
            if sample == "direct"
            else [7673, 7048, 316243, 297381]
        )
        np.testing.assert_equal(signal[-1].sum(axis=0), expected)
        train = cube(d, idx, take & even)
        val = cube(d, idx, take & ~even & high)
        for i, cut in enumerate(CUTS):
            info = dict(sample=sample, cut_cm=cut)
            crossfit(full[i], signal[i], train[i], val[i], info, combined)
            for window, z in [("inclusive", full), ("high", signal)]:
                raw_rows(
                    z[i],
                    z[-1],
                    w[window][i],
                    w[window][-1],
                    dict(**info, window=window),
                    cells,
                    rows,
                )
                tables.append(z[i])
            for split, x, y in [
                ("even_to_odd", train[i], val[i]),
                ("odd_to_even", full[i] - train[i], signal[i] - val[i]),
                ("low_to_high", full[i] - signal[i], signal[i]),
            ]:
                calibrate(x, y, dict(**info, split=split), validation, detail)
                if split != "low_to_high":
                    tables.append(y)

        # Check the chosen point and nominal boundary in the established ten-bin
        # projection for the sparser differential tests.
        def fold10(z):
            z = z.reshape(len(CUTS), 2, 4, 5, 4).sum(axis=1)
            return np.stack([z[:, 1] + z[:, 2], z[:, 0] + z[:, 3]], axis=1).reshape(
                len(CUTS), 10, 4
            )

        tr = fold10(train)
        tot = fold10(full)
        for var, edges in W.items():
            ibin = np.digitize(d[var], edges[1:-1])
            parts = []
            for j, (lo, hi) in enumerate(zip(edges, edges[1:])):
                mask = take & high & (ibin == j)
                test = cube(d, idx, mask & ~even)
                both = fold10(cube(d, idx, mask))
                parts.append(test)
                z = fold10(test)
                for i, u in enumerate(MICRONS):
                    if u in (wm["reference_um"], 200, 500):
                        info = dict(
                            sample=sample, cut_cm=CUTS[i], axis=var, lo=lo, hi=hi
                        )
                        crossfit(tot[i], both[i], tr[i], z[i], info, slices)
            np.testing.assert_equal(sum(parts), val)
    framework(tables)
    frames = dict(
        summary=pd.DataFrame(rows),
        cells=pd.concat(cells, ignore_index=True),
        validation=pd.DataFrame(validation),
        calibration=pd.concat(detail, ignore_index=True),
        slices=pd.DataFrame(slices),
        crossfit=pd.DataFrame(combined),
    )
    for name, frame in frames.items():
        frame.to_csv(out / (name + ".csv"), index=False, float_format="%.11g")
    print("Reference (um)", wm["reference_um"], flush=True)
    return frames, meta


def run(args, outdir):
    out = Path(outdir)
    frames, meta = measure(args, out)
    save, meta = plot_writer(args, out, meta)
    ref = meta["roc_prompt"]["reference_um"] / 10000.0
    f = frames["summary"]
    high = f[f.window == "high"]
    save(closure_plot(args, high, ref, False), "closure")
    save(closure_plot(args, frames["crossfit"], ref, True), "corrected")
    save(controls(args, high, ref), "controls")
    report(out, frames, meta)


def layout(args, ref, title):
    fig, axes = pair(args, left=0.10, space=0.25)
    axes[1].set_title(
        title + r"    /    $m_{\mathrm{T}} \geq 40$ GeV    (13 TeV)",
        fontsize=16,
        pad=10,
        loc="right",
    )
    for ax in axes:
        ax.set_axisbelow(True)
        ax.grid(alpha=0.18)
        ax.tick_params(labelsize=14)
        ax.set_xlim(0.004, 0.051)
        ax.set_xticks([0.005, 0.01, 0.02, 0.03, 0.04, 0.05])
        ax.set_xlabel(r"Boundary in $|d_{xy}^{\rm BS}|$  (cm)", fontsize=18)
        ax.axvline(ref, color=".38", ls="--", lw=1.3)
    return fig, axes


def heading(fig, ax):
    handles, labels = ax.get_legend_handles_labels()
    fig.legend(
        handles,
        labels,
        loc="upper center",
        bbox_to_anchor=(0.53, 0.99),
        ncols=len(labels),
        fontsize=16,
        frameon=False,
    )


def closure_plot(args, df, ref, corrected):
    fig, axes = layout(
        args, ref, "Two-fold MC correction" if corrected else "Simple ABCD"
    )
    for ax, sample, title in zip(axes, SAMPLES, NAMES):
        ax.axhline(0, color="black", lw=1)
        for reg, lab, col, marker in [
            ("all", "All η", "k", "o"),
            ("central", r"$|\eta^\mu| < 1.2$", "tab:blue", "s"),
            ("forward", r"$1.2 \leq |\eta^\mu| < 2.4$", "tab:red", "^"),
        ]:
            z = df[(df["sample"] == sample) & (df.region == reg)]
            ax.fill_between(
                z.cut_cm, z.bias - z.err, z.bias + z.err, color=col, alpha=0.15, lw=0
            )
            ax.plot(
                z.cut_cm,
                z.bias,
                marker=marker,
                ms=5,
                markevery=5,
                color=col,
                lw=2,
                label=lab,
            )
        ax.set_ylim((-11, 18) if corrected else (-32, 36))
        ax.text(
            0.97,
            0.965,
            title,
            transform=ax.transAxes,
            ha="right",
            va="top",
            fontsize=16,
        )
        ax.set_ylabel("Prediction / truth − 1   (%)", fontsize=18)
    heading(fig, axes[0])
    return fig


def controls(args, df, ref):
    fig, (ax, bx) = layout(args, ref, "Isolated sideband")
    for sample, name, color, marker in zip(
        SAMPLES, NAMES, ["tab:blue", "tab:orange"], ["o", "s"]
    ):
        g = df[(df["sample"] == sample) & (df.region == "all")]
        ax.plot(
            g.cut_cm,
            g.B,
            color=color,
            marker=marker,
            markevery=5,
            label=name,
            lw=2,
            ms=6,
        )
        bx.plot(
            g.cut_cm,
            100 * g.efficiency,
            color=color,
            marker=marker,
            markevery=5,
            label=name,
            lw=2,
            ms=6,
        )
    bx.plot(
        g.cut_cm,
        100 * g.w_leak,
        color="k",
        label=r"Prompt $W^\pm \to \mu\nu$",
        lw=2,
        marker="^",
        markevery=5,
        ms=6,
    )
    bx.fill_between(
        g.cut_cm,
        100 * (g.w_leak - g.w_leak_se),
        100 * (g.w_leak + g.w_leak_se),
        color="black",
        alpha=0.18,
        lw=0,
    )
    ax.set_ylabel("Unweighted QCD events in B", fontsize=18)
    bx.set_ylabel("Isolated muons in B   (%)", fontsize=18)
    for a in [ax, bx]:
        a.set_yscale("log")
    bx.axhline(100 * W_BUDGET, color=".38", ls=":", lw=1.3)
    bx.set_ylim(0.003, 100)
    ax.set_ylim(4800, 180000)
    heading(fig, bx)
    return fig


def bias(r):
    return f"{r.bias:+.2f} ± {r.err:.2f}%"


def explorer(summary, ref):
    cols = [
        "sample",
        "window",
        "cut_cm",
        "region",
        "A",
        "B",
        "C",
        "D",
        "pred",
        "bias",
        "err",
        "minAB",
        "w_leak",
        "w_leak_se",
        "w_loss",
        "efficiency",
        "enrichment",
        "wald",
        "delta_bias",
        "delta_se",
    ]
    content = summary[cols].to_json(orient="records", double_precision=9)
    html = """<section class="board"><div class="controls">
    <label>QCD selection<select id="sample"><option value="clean">Cleaned QCD</option>
    <option value="direct">Direct semileptonic b</option></select></label>
    <label>Event selection<select id="window"><option value="high">mT ≥ 40 GeV</option>
    <option value="inclusive">No mT cut</option></select></label>
    <label class="slider">Boundary <output for="cut" id="number"></output>
    <input type="range" id="cut" min="50" max="500" step="10" value="__REF__"></label>
    </div><div class="links"><button value="__REF__">W leakage reference</button>
    <button value="200">0.020 cm</button><button value="500">Nominal 0.050 cm</button></div>
    <div id="results" aria-live="polite"></div></section>
    <script>
    const data=__DATA__;
    const byId=id=>document.getElementById(id);
    const cut=byId("cut");
    const pct=(x,n=2)=>(100*x).toFixed(n)+"%";
    const count=x=>Math.round(x).toLocaleString('en-US');
    const signed=x=>(x>0?"+":"")+x.toFixed(2);
    function render(){
      const z=data.filter(r=>r.window===byId("window").value&&r.sample===byId("sample").value&&Math.round(10000*r.cut_cm)===Number(cut.value));
      byId("number").textContent=(cut.value/10000).toFixed(3)+" cm ("+cut.value+" μm)";
      const names={all:'All η',central:'Central',forward:'Forward'};
      const row=items=>"<tr>"+items.map(x=>"<td>"+x+"</td>").join("")+"</tr>";
      const grid=(keys,values)=>'<div class="scroll"><table><thead><tr>'+keys.map(x=>"<th>"+x+"</th>").join("")+"</tr></thead><tbody>"+values.map(row).join("")+"</tbody></table></div>";
      let a=z.find(r=>r.region==='all');
      byId("results").innerHTML=grid(["Region","A","B","C","D","Predicted D","Bias ± stat.","Min A or B"],
        z.map(r=>[names[r.region],...[r.A,r.B,r.C,r.D,r.pred].map(count),signed(r.bias)+" ± "+r.err.toFixed(2)+"%",r.minAB]))+
        grid(["Region","W leakage ± stat.","W loss vs nominal","QCD in B / (B+D)","QCD/W gain"],
        z.map(r=>[names[r.region],pct(r.w_leak,4)+" ± "+pct(r.w_leak_se,4),pct(r.w_loss,4),pct(r.efficiency),r.enrichment.toFixed(0)+"×"]))+
        "<p>The 40-bin test gives χ² = "+a.wald.toFixed(1)+" for 40 degrees of freedom. The change in total bias from 0.050 cm is "+signed(a.delta_bias)+" ± "+a.delta_se.toFixed(2)+" percentage points, accounting for shared events.</p>";
    }
    document.querySelectorAll('.board select, .board input').forEach(el=>el.addEventListener('input',render));
    document.querySelectorAll('.board button').forEach(el=>el.addEventListener('click',()=>{cut.value=el.value;render();}));
    render();
    </script>"""
    return html.replace("__REF__", str(ref)).replace("__DATA__", content)


def report(out, frames, meta):
    ref = meta["roc_prompt"]["reference_um"]
    point = ref / 10000.0
    raw = frames["summary"].set_index(["window", "sample", "cut_cm", "region"])
    corrected = frames["crossfit"].set_index(["sample", "cut_cm", "region"])
    reg = ["all", "central", "forward"]
    compare = [point, 0.020, 0.050]
    rows = []
    for cut in sorted(set([0.005, 0.010, 0.015, 0.030] + compare)):
        a, b, c = [raw.loc["high", "clean", cut, k] for k in reg]
        rows.append(
            [
                f"{cut:.3f}",
                f"{a.B:,.0f}",
                f"{a.w_leak:.4%}",
                f"{a.enrichment:.0f}×",
                bias(a),
                bias(b),
                bias(c),
            ]
        )
    main = table(
        ["Cut (cm)", "QCD B", "W in B", "QCD/W gain", "All η", "Central", "Forward"],
        rows,
    )

    def comp(df):
        rows = []
        for s, name in zip(SAMPLES, NAMES):
            for cut in compare:
                tri = [df.loc[s, cut, k] for k in reg]
                rows.append(
                    [
                        name,
                        f"{cut:.3f}",
                        *[bias(a) for a in tri],
                        f"{tri[0].finite_bias:+.2f}%",
                    ]
                )
        return table(
            ["Sample", "Cut (cm)", "All η", "Central", "Forward", "All η, +1 check"],
            rows,
        )

    stress = frames["validation"]
    stress = stress[
        (stress.split == "low_to_high") & (stress.method == "corrected")
    ].set_index(["sample", "cut_cm", "region"])
    diff = frames["slices"]
    slices = diff[diff.region == "all"].set_index(["sample", "cut_cm", "axis", "lo"])

    def slicetable(axis):
        edges = W[axis]
        rows = []
        for s, name in zip(SAMPLES, NAMES):
            for cut in compare:
                rows.append(
                    [
                        name,
                        f"{cut:.3f}",
                        *[bias(slices.loc[s, cut, axis, x]) for x in edges[:-1]],
                    ]
                )
        return table(["Sample", "Cut (cm)", *intervals(edges)], rows)

    i = raw.loc["inclusive", "clean", point, "all"]
    a = raw.loc["high", "clean", 0.020, "all"]
    n = raw.loc["high", "clean", 0.050, "all"]
    links = " · ".join(
        f'<a href="{k}.csv">{label}</a>'
        for k, label in [
            ("summary", "Scan"),
            ("cells", "40 bins"),
            ("crossfit", "Two-fold estimates"),
            ("validation", "Individual splits"),
            ("calibration", "K and counts"),
            ("slices", "W intervals"),
        ]
    )
    page = f"""<!doctype html><html lang="en"><meta charset="utf-8">
<meta name="viewport" content="width=device-width,initial-scale=1">
<title>Isolation × displacement ABCD scan</title>{STYLE}
<style>
.board{{margin:1em 0;padding:17px;background:#f4f8fa;border-top:3px solid #397399}}
.board .controls{{align-items:end}} .slider{{flex:1;min-width:210px;display:block}}
input[type=range]{{display:block;width:100%;margin:10px 0;accent-color:#156396}}
output{{font-weight:bold}}
.links{{display:flex;gap:.6em;flex-wrap:wrap;margin:12px 0}}
button{{font:inherit;font-size:.9em;cursor:pointer;border-radius:5px;color:#13547f;
border:1px solid #9db1bf;background:white;padding:6px 10px}}
button:hover,button:focus{{background:#deedf5}}
.board p{{margin-bottom:0;font-size:.92em}} .board table{{font-size:.86rem}}
summary{{cursor:pointer;font-weight:600;color:#075d90}}details{{margin:16px 0}}
</style><main>
<div class="kicker">CMS SIMULATION &nbsp; / &nbsp; 2016 POSTVFP &nbsp; / &nbsp; 21 DEC 2026</div>
<h1>Isolation × displacement ABCD scan</h1>
<p class="lead">Moving the |d<sub>xy</sub>| boundary increases control statistics. Across all {len(CUTS)} boundaries,
simple ABCD underpredicts the central background and overpredicts the forward background for both samples.</p>
<p><strong>0.020 cm is a useful comparison point.</strong> It gives {a.B/n.B:.1f} times the isolated cleaned QCD
control statistics of the nominal 0.050 cm selection, with similar QCD/W enrichment.
It removes {a.w_loss:.4%} of nominal isolated W muons and {1-a.D/n.D:.1%} of nominal isolated QCD muons
from the high-m<sub>T</sub> target. Even with a correction, residual η and W shape biases remain.</p>
<p><a href="#scan">Explore all cuts</a> · <a href="#correction">Test the correction</a> ·
<a href="#slices">W distributions</a> · <a href="#method">Method and downloads</a></p>
<h2>Simple ABCD in the W selection</h2>
<p>For a boundary t the displaced sideband is t ≤ |d<sub>xy</sub><sup>BS</sup>| &lt; 0.15 cm.
The target requires |d<sub>xy</sub><sup>BS</sup>| &lt; t. All four regions use relative isolation
split at 0.15. Changing t changes the target as well as the controls.</p>
<p>The table shows the cleaned mixture at m<sub>T</sub> ≥ 40 GeV. Bias is prediction divided by truth minus one.
Central and forward refer to |η| below and above 1.2. Each prediction sums the estimates in the corresponding
charge, signed η and muon p<sub>T</sub> bins.</p>
{main}
{figure("closure","Simple ABCD in 40 bins. Shading gives one statistical standard error. The dashed line marks the W leakage reference. Adjacent boundaries share events.")}
<h2 id="scan">Explore all cuts</h2>
<p>A and B are the nonisolated and isolated displaced controls. C and D are the corresponding counts below
the boundary. The prediction for D is BC/A in each bin. Min A or B is the smallest of those two counts
across the indicated bins.</p>
{explorer(frames["summary"],ref)}
<p>W leakage is the fraction of isolated W muons entering B. W loss is the fraction removed from the
nominal isolated W target by tightening the cut. QCD/W gain is the ratio of QCD to W efficiencies in B.
Actual W contamination in data depends on the starting yields and other prompt processes.</p>
<p>As a reference, the first boundary with at most {W_BUDGET:.1%} measured W leakage before imposing an
m<sub>T</sub> cut is <strong>{point:.3f} cm</strong> ({i.w_leak:.4%} ± {i.w_leak_se:.4%}).
This illustrative criterion uses the average across η. The forward leakage in the W selection reaches
{raw.loc["high","clean",point,"forward"].w_leak:.4%} at that cut. No QCD closure result enters the criterion.</p>
{figure("controls","B counts in unweighted QCD MC and the fraction of each isolated sample entering B. The dotted line marks 0.1%.")}
<h2 id="correction">Can an inclusive correction predict the W region?</h2>
<p>For each boundary, sample and muon bin, estimate K = AD/(BC) with even event numbers over all
m<sub>T</sub> and p<sub>T</sub>(W). Multiply the simple prediction for odd events at m<sub>T</sub> ≥ 40 GeV
by this K. Exchange the two halves, sum the predictions and compare with the full high-m<sub>T</sub> target.
The high-m<sub>T</sub> validation controls A, B and C are counted afresh. Only K is transferred.</p>
{comp(corrected)}
<p>At 0.020 cm the corrected total agrees within one statistical standard error in cleaned QCD,
while the central and forward yields still differ from truth in opposite directions.
The last column checks the effect of replacing each inverse count 1/N by 1/(N+1) in K and the prediction.
This matters most at 0.050 cm, where the controls are sparse.</p>
{figure("corrected","Corrected closure on the two held-out halves. Uncertainties include the shared events when the halves exchange roles.")}
<details><summary>Independent low-to-high m<sub>T</sub> transfer test</summary>
<p>This separate stress test derives K below 40 GeV and applies it at and above 40 GeV.
Its calibration excludes the entire high-m<sub>T</sub> region. It uses the same validation events as the two-fold test.</p>
{comp(stress)}</details>
<h2 id="slices">Corrected closure across W kinematics</h2>
<p>These checks repeat the two-fold prediction in each W interval using ten muon bins
(two |η| × five p<sub>T</sub>, merging both charges and η signs).
Training uses the full W range in the opposite half for every interval. The coarser binning changes
the estimate. The interval results need not sum to the 40-bin prediction.</p>
<h3>Reconstructed p<sub>T</sub>(W) in GeV, m<sub>T</sub> ≥ 40 GeV</h3>
{slicetable("ptW")}
<h3>Reconstructed m<sub>T</sub> in GeV</h3>
{slicetable("mt")}
<p>The same correction enters all intervals of a given scan point. The W distributions overlap.
In sparse bins finite-count bias can be appreciable, particularly at 0.050 cm.
The slice table download includes the smallest sideband counts and the +1 check.</p>
<h2 id="method">Method and downloads</h2>
<p>These are the unweighted 2016 postVFP muon-enriched QCD ({meta["nfiles"]:,} files) and
generator-matched W± → μν ({meta["roc_prompt"]["nfiles"]} files) samples from the
<a href="../261221_qcd_abcd_roc/report.html">ROC comparison</a>.
They use trigger matching, medium ID, 26 &lt; p<sub>T</sub>(μ) &lt; 56 GeV, |η| &lt; 2.4,
vertex-agnostic PF isolation in a cone of radius 0.4 and the reconstructed low-mass dimuon veto.
Cleaned QCD removes prompt matches, low-mass DY-like pairs, J/ψ, ψ(2S) and Υ(1S–3S).
Direct b is the subset with a matched muon and muon neutrino from a common open b hadron.</p>
<p>The grid has both charges, signed η edges −2.4, −1.2, 0, 1.2, 2.4 and p<sub>T</sub> edges
26, 28, 30, 33, 40, 56 GeV. The <a href="../261221_qcd_abcd_local/report.html">earlier closure study</a>
uses the same definitions. The 40-bin test sums squared log ratios divided by 1/A + 1/B + 1/C + 1/D.
The WRemnants simple ABCD selector checks the predictions and variances.</p>
<p>Errors use first-order Poisson propagation for the QCD counts and binomial errors for W efficiencies
at each fixed cut. The two-fold variance propagates independent low and high counts in each half,
including the role of high events in the opposite calibration. The scan points overlap.
Neither MC modeling nor uncertainties in subtracting prompt backgrounds in data are covered.</p>
<p>{links} · <a href="provenance.json">Provenance</a></p>
</main></html>"""
    (out / "report.html").write_text(page)
