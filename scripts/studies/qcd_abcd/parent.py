"""Simple isolation x dxy closure in mother-hadron and muon kinematics."""

import json
from pathlib import Path

import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
from scipy.stats import chi2

from .bottom import selections, decor
from .differential import STYLE, intervals
from .measure import evaluate
from .report import plot_writer, PT_LABEL
from .strata import selection, tabulate, summarize, calibrate, PT, ETA, NTOYS
from .web import table, figure

HPT = np.array([0, 40, 50, 60, 80, np.inf])
HETA = np.array([-np.inf, -1.2, 0, 1.2, np.inf])
LABEL = {
    "mu": "Muon η, muon pₜ",
    "h": "Hadron η, hadron pₜ",
    "heta": "Hadron η, muon pₜ",
    "hpt": "Muon η, hadron pₜ",
    "mu_q": "Muon η, muon pₜ, charge",
    "h_q": "Hadron η, hadron pₜ, charge",
    "balanced": "Hadron, balanced pₜ bins",
    "fine": "Hadron, finer pₜ bins",
    "fine_eta": "Hadron, finer η and pₜ",
}
ABCD = list("ABCD")


def index(eta, pt, q, eb, pb, split):
    """Flatten bins in charge, eta, pt order, as in strata.tabulate."""
    iq = (q > 0).astype(int) if split else 0
    ie = np.digitize(eta, eb[1:-1])
    ip = np.digitize(pt, pb[1:-1])
    return (iq * (len(eb) - 1) + ie) * (len(pb) - 1) + ip


def projections(mu):
    groups = {"all": np.ones(len(mu), bool)}
    for region in ["central", "forward"]:
        groups[region] = (mu.region == region).values
    for axis in ("pt_lo", "eta_lo"):
        for i, x in enumerate(sorted(mu[axis].unique())):
            groups[f"{axis[:2]}{i}"] = (mu[axis] == x).values
    groups.update({f"cell{i}": row for i, row in enumerate(np.eye(len(mu)))})
    return list(groups), np.stack(list(groups.values())).astype(float)


def predict(n, masks):
    """Project C with a shared B/A in each transfer bin.

    n[h,u,r] is a disjoint Poisson count in transfer bin h, muon bin u
    and region r. The Jacobian gives all prediction/truth ratios, including
    dependence on the shared D counts and on reused transfer factors.
    """
    a, b, _, _ = n.sum(axis=1).T
    tr = b / a
    c = masks @ n[:, :, 2].T
    truth = masks @ n[:, :, 3].sum(axis=0)
    pred = c @ tr
    ratio = pred / truth
    jac = np.empty((len(masks), *n.shape))
    jac[:, :, :, 0] = (-c * tr / a)[:, :, None]
    jac[:, :, :, 1] = (c / a)[:, :, None]
    jac[:, :, :, 2] = masks[:, None, :] * tr[None, :, None]
    jac[:, :, :, 3] = -masks[:, None, :] * ratio[:, None, None]
    jac /= truth[:, None, None, None]
    weighted = (jac * np.sqrt(n)).reshape(len(masks), -1)
    cov = weighted @ weighted.T
    return (
        pd.DataFrame(
            dict(
                D=truth.astype(int),
                pred=pred,
                bias=100 * (ratio - 1),
                err=100 * np.sqrt(cov.diagonal()),
            )
        ),
        jac,
        cov,
    )


def extended(d, reg):
    """Fold eta and combine charges for the statistics-limited far band."""
    rows = []
    for key, pt, eta, edges in [
        ("mu", d["pt"], d["eta"], PT),
        ("h", d["motherPt"], d["motherEta"], HPT),
    ]:
        # measure.evaluate expects far pass/fail, near pass/fail, target pass/fail.
        i = np.where(reg >= 2, 4, np.where(d["dxy"] >= 0.10, 0, 2)) + (reg % 2 == 0)
        n = np.zeros((6, 2, 5))
        np.add.at(
            n, (i, (abs(eta) >= 1.2).astype(int), np.digitize(pt, edges[1:-1])), 1
        )
        assert n.sum() == len(pt)
        for method in ("simple", "extended1D"):
            result, *_ = evaluate(n, method)
            rows.append(dict(grid=key, method=method, **result))
    return pd.DataFrame(rows)


def measure(path, out):
    meta = json.loads(Path(path).with_suffix(".json").read_text())
    assert meta["events"] == 260892222
    data = dict(np.load(path))
    tags, _ = selections(data)
    tag = tags["semileptonic"]
    take = selection(data, tag=tag)
    d = {k: v[take] for k, v in data.items()}
    assert np.all((d["motherPt"] > 0) & (abs(d["motherEta"]) < 10))
    reg = 2 * (d["dxy"] < 0.05) + (d["iso"] < 0.15).astype(int)
    np.testing.assert_array_equal(np.bincount(reg), [6881, 6323, 224069, 197010])
    mu = tabulate(data, "mt", [40, np.inf], tag=tag)
    u = index(d["eta"], d["pt"], d["q"], ETA, PT, True)
    names, masks = projections(mu)
    # Alternative binning uses rounded quantiles of displaced events.
    balanced = [0, 42, 47, 53, 62, np.inf]
    finer = [0, 38, 42, 45, 48, 51, 54, 58, 63, 73, np.inf]
    finer_eta = [-np.inf, -1.8, -1.2, -0.6, 0, 0.6, 1.2, 1.8, np.inf]
    grids = {
        "mu": ("eta", "pt", ETA, PT),
        "h": ("motherEta", "motherPt", HETA, HPT),
        "heta": ("motherEta", "pt", HETA, PT),
        "hpt": ("eta", "motherPt", ETA, HPT),
        "balanced": ("motherEta", "motherPt", HETA, balanced),
        "fine": ("motherEta", "motherPt", HETA, finer),
        "fine_eta": ("motherEta", "motherPt", finer_eta, finer),
    }
    grids.update(mu_q=grids["mu"], h_q=grids["h"])
    rng = np.random.default_rng(261221)
    projected = []
    summaries = []
    cells = []
    joint = []
    baseline = {}
    for key, (en, pn, eb, pb) in grids.items():
        split = key.endswith("_q")
        source = dict(data, eta=data[en], pt=data[pn])
        g = tabulate(
            source,
            "mt",
            [40, np.inf],
            tag=tag,
            eta_edges=eb,
            pt_edges=pb,
            split_charge=split,
        )
        h = index(d[en], d[pn], d["q"], eb, pb, split)
        n = np.zeros((len(g), len(mu), 4))
        np.add.at(n, (h, u, reg), 1)
        np.testing.assert_array_equal(n.sum(axis=1), g[ABCD])
        np.testing.assert_array_equal(n.sum(axis=0), mu[ABCD])
        g["transfer_bin"] = np.arange(len(g))
        g["grid"] = key
        g["transfer"] = g.B / g.A
        cells.append(g)
        if key in ("h", "h_q"):
            ii, jj = np.where(n.sum(axis=2) > 0)
            joint.append(
                pd.DataFrame(
                    dict(
                        grid=key,
                        transfer_bin=ii,
                        muon_bin=jj,
                        **dict(zip(ABCD, n[ii, jj].astype(int).T)),
                    )
                )
            )
        p, jac, cov = predict(n, masks)
        p["grid"] = key
        p["projection"] = names
        r = summarize(g)
        np.testing.assert_allclose(p.pred.iloc[0], g.pred.sum())
        np.testing.assert_allclose(p.err.iloc[0], r["err"])
        np.testing.assert_allclose(p.pred.iloc[-40:].sum(), g.pred.sum())
        if key in ("mu", "mu_q"):
            # In the muon scheme, the transfer bin follows from u alone.
            j = np.arange(len(mu))
            baseline[split] = (p.bias.to_numpy(), jac[:, j % len(g), j, :])
        base, grad = baseline[split]
        p["delta"] = p.bias - base
        p["delta_err"] = 100 * np.sqrt(
            ((jac - grad[:, None, :, :]) ** 2 * n).sum(axis=(1, 2, 3))
        )
        if key in ("mu", "mu_q"):
            np.testing.assert_allclose(p.delta_err, 0, atol=1e-12)
        projected.append(p)
        pd.DataFrame(cov, index=names, columns=names).to_csv(
            out / f"cov_{key}.csv", float_format="%.10g"
        )
        test = calibrate(g, rng, NTOYS)[-1]
        summaries.append(
            dict(
                grid=key,
                **r,
                p_asym=chi2.sf(r["X2"], len(g)),
                n_ge=test["n_ge"],
                toys=NTOYS,
            )
        )

    frames = dict(
        cells=pd.concat(cells),
        projections=pd.concat(projected),
        summary=pd.DataFrame(summaries),
        joint=pd.concat(joint),
        extended=extended(d, reg),
    )
    for k, frame in frames.items():
        frame.to_csv(out / f"{k}.csv", index=False, float_format="%.10g")
    meta.update(
        parent_pt_range=[float(d["motherPt"].min()), float(d["motherPt"].max())],
        parent_eta_range=[float(d["motherEta"].min()), float(d["motherEta"].max())],
        outside=int((abs(d["motherEta"]) >= 2.4).sum()),
        selected=int(take.sum()),
    )
    return frames, meta


def run(args, outdir):
    out = Path(outdir)
    frames, meta = measure(args.infile, out)
    save, meta = plot_writer(args, out, meta)
    save(maps(args, frames["cells"]), "native")
    save(spectra(args, frames["projections"]), "muon")
    report(out, frames, meta)


def pair(args, top=0.80, bottom=0.16, left=0.095, space=0.22):
    fig, axes = plt.subplots(1, 2, figsize=(15, 6.6))
    fig.subplots_adjust(left=left, right=0.984, wspace=space, top=top, bottom=bottom)
    decor(axes[0], args)
    axes[1].set_title(
        r"QCD  ·  direct $H_b \to \mu\nu_\mu X$    (13 TeV)",
        fontsize=16,
        pad=10,
        loc="right",
    )
    return fig, axes


def maps(args, cells):
    fig, axes = pair(args, top=0.84, bottom=0.31, left=0.13, space=0.42)
    fig.text(
        0.54,
        0.954,
        r"Simple ABCD   /   Prediction $\div$ truth in each bin",
        ha="center",
        fontsize=18,
    )
    for ax, key in zip(axes, ["mu", "h"]):
        u = cells[cells.grid == key]
        hadron = key == "h"
        z = u.pull.to_numpy().reshape(4, 5)
        r = u.pred_over_truth.to_numpy().reshape(4, 5)
        s = u.ratio_se.to_numpy().reshape(4, 5)
        im = ax.imshow(
            z,
            origin="lower",
            aspect="auto",
            interpolation="nearest",
            cmap="RdBu_r",
            vmin=-5,
            vmax=5,
        )
        for (i, j), v in np.ndenumerate(r):
            color = "white" if abs(z[i, j]) > 2.95 else "#102339"
            ax.text(
                j,
                i + 0.115,
                f"{v:.2f}",
                fontsize=16,
                ha="center",
                va="center",
                color=color,
            )
            ax.text(
                j,
                i - 0.19,
                f"± {s[i,j]:.2f}",
                fontsize=12,
                ha="center",
                va="center",
                color=color,
            )
        ax.set_yticks(
            range(4),
            [
                "< −1.2" if hadron else "−2.4 to −1.2",
                "−1.2 to 0",
                "0 to 1.2",
                "≥ 1.2" if hadron else "1.2 to 2.4",
            ],
        )
        ax.set_xticks(range(5), intervals(HPT if hadron else PT))
        ax.minorticks_off()
        ax.tick_params(axis="both", length=0, labelsize=14, pad=6)
        ax.set_ylabel(
            r"$\eta(H_b)$" if hadron else r"$\eta^\mu$", fontsize=19, loc="center"
        )
        ax.set_xlabel(
            r"$p_\mathrm{T}(H_b)$ (GeV)" if hadron else PT_LABEL,
            fontsize=18,
            loc="center",
            labelpad=6,
        )
    cax = fig.add_axes([0.33, 0.11, 0.44, 0.026])
    cb = fig.colorbar(im, cax=cax, orientation="horizontal", extend="both")
    cb.ax.minorticks_off()
    cb.ax.tick_params(labelsize=13, length=4)
    cb.set_label(
        "Signed residual    ·    blue underpredicts, red overpredicts",
        fontsize=14,
        loc="center",
    )
    return fig


def spectra(args, df):
    fig, axes = pair(args)
    for ax, prefix, labels, xlabel in zip(
        axes,
        ["pt", "et"],
        [intervals(PT), ["−2.4 to −1.2", "−1.2 to 0", "0 to 1.2", "1.2 to 2.4"]],
        [PT_LABEL, r"$\eta^\mu$"],
    ):
        for grid, shift, color, label, symbol in [
            ("mu", -0.06, "tab:blue", "Muon bins", "o"),
            ("h", 0.06, "tab:orange", "Parent hadron bins", "s"),
        ]:
            g = df[(df.grid == grid) & df.projection.str.startswith(prefix)]
            x = np.arange(len(labels))
            ax.errorbar(
                x + shift,
                g.bias,
                yerr=g.err,
                fmt=symbol,
                color=color,
                label=label,
                ms=9,
                lw=2,
                capsize=4,
            )
        ax.axhline(0, color="black", lw=1.2)
        ax.grid(axis="y", alpha=0.2)
        ax.set_xticks(x, labels)
        ax.xaxis.set_minor_locator(plt.NullLocator())
        ax.tick_params(labelsize=15)
        ax.set_xlim(-0.5, len(x) - 0.5)
        ax.set_ylim(-32, 89)
        ax.set_xlabel(xlabel, fontsize=20)
    axes[0].set_ylabel("Prediction / truth − 1   (%)", fontsize=18)
    handles, labels = axes[0].get_legend_handles_labels()
    fig.legend(
        handles,
        labels,
        frameon=False,
        ncols=2,
        fontsize=17,
        loc="upper center",
        bbox_to_anchor=(0.52, 0.995),
    )
    return fig


def report(out, frames, meta):
    p = frames["projections"].set_index(["grid", "projection"])
    r = frames["summary"].set_index("grid")

    def bias(key, proj="all"):
        v = p.loc[key, proj]
        return f"{v.bias:+.1f} ± {v.err:.1f}%"

    def change(key, proj="all"):
        v = p.loc[key, proj]
        return f"{v.delta:+.1f} ± {v.delta_err:.1f}"

    def comparison(keys):
        rows = []
        for k in keys:
            t = r.loc[k]
            rows.append(
                [
                    LABEL[k],
                    f"{t.pred:,.0f}",
                    bias(k),
                    bias(k, "central"),
                    bias(k, "forward"),
                    f"{t.X2:.1f} / {int(t.cells)}",
                ]
            )
        return table(
            [
                "ABCD bins",
                "Prediction",
                "Overall bias",
                "Central μ",
                "Forward μ",
                "X² / bins",
            ],
            rows,
        )

    checks = []
    for k in ["h", "balanced", "fine", "fine_eta"]:
        t = r.loc[k]
        checks.append(
            [
                LABEL[k],
                int(t.cells),
                int(t.min_A),
                int(t.min_B),
                bias(k),
                f"{t.finite_bias:+.1f}%",
            ]
        )
    pts = [
        [label, bias("mu", f"pt{i}"), bias("h", f"pt{i}"), change("h", f"pt{i}")]
        for i, label in enumerate(intervals(PT))
    ]
    # Example where the parent yield closes well but its muon spectrum does not.
    native = frames["cells"]
    target = native[
        (native.grid == "h") & (native.eta_lo == 0) & (native.pt_lo == 40)
    ].iloc[0]
    joint = frames["joint"]
    z = joint[(joint.grid == "h") & (joint.transfer_bin == target.transfer_bin)]
    observed = z.groupby(z.muon_bin % 5)[ABCD].sum()
    assert observed.D.sum() == target.D and observed.C.sum() == target.C
    example = []
    for i, t in observed.iterrows():
        example.append(
            [
                intervals(PT)[i],
                f"{t.C:,}",
                f"{t.D:,}",
                f"{100*t.D/(t.D+t.C):.1f}%",
                f"{t.D/t.C:.3f}",
                f"{target.transfer*t.C/t.D:.2f}",
            ]
        )
    ext = [
        [
            LABEL[t.grid],
            "Simple" if t.method == "simple" else "Extended",
            f"{t.bias_pct:+.1f} ± {t.bias_err_pct:.1f}%",
            f"{t.dev_unscaled:.1f} / {t.dof}",
            f"{t.p_unscaled:.2g}",
        ]
        for t in frames["extended"].itertuples()
    ]
    links = " · ".join(f'<a href="{k}.csv">{k.capitalize()} CSV</a>' for k in frames)
    covlinks = " · ".join(f'<a href="cov_{k}.csv">{k}</a>' for k in LABEL)
    page = f"""<!doctype html><html lang="en"><meta charset="utf-8">
<meta name="viewport" content="width=device-width,initial-scale=1">
<title>ABCD closure in parent hadron and muon bins</title>{STYLE}
<main><div class="kicker">CMS SIMULATION &nbsp; / &nbsp; 2016 POSTVFP &nbsp; / &nbsp; 21 DEC 2026</div>
<h1>Can parent hadron kinematics improve isolation × |d<sub>xy</sub>| closure?</h1>
<p class="lead"><strong>Simple ABCD overpredicts direct semileptonic b decays by 27.7% with hadron bins and 7.5% with muon bins.</strong>
The central muon yield improves, but the forward excess nearly doubles. Replacing the muon p<sub>T</sub> with the parent p<sub>T</sub> accounts for almost the entire change.</p>
<p><a href="#spectrum">Muon spectrum</a> · <a href="#example">Inside one parent bin</a> · <a href="#checks">Binning checks</a> · <a href="#extended">Extended ABCD</a> · <a href="#files">Downloads</a> · <a href="../261221_qcd_abcd_b/report.html">Muon origins</a></p>
<h2>Same events, different bins</h2>
<p>All comparisons use the same {meta["selected"]:,} direct semileptonic events, with 197,010 in the isolated, small-|d<sub>xy</sub>| target.
The first two rows use four signed η intervals and five p<sub>T</sub> intervals, combining both charges. The next two rows replace one muon variable at a time. The final rows retain the charge split of the earlier study.</p>
{comparison(["mu","h","heta","hpt","mu_q","h_q"])}
<p>Bias is 100 × (prediction / truth − 1). The central and forward columns always refer to <strong>reconstructed muon</strong> |η| below and above 1.2, respectively.
X² tests closure in the bins of the first column. The 20-bin change in overall bias is <b>{change("h")} percentage points</b>, accounting for shared events.
Replacing η alone shifts the bias by {change("heta")} points. Replacing p<sub>T</sub> alone shifts it by {change("hpt")} points.</p>
{figure("native","Simple ABCD in its own bins for each choice of variables. Labels show prediction / truth and one standard deviation. The two panels group the same events differently.")}
<p>Both tests reject closure. Among 50,000 fixed-margin draws under independence for each grid, none reaches its observed X². In the hadron grid, all ten forward cells overpredict. Some central bins below 80 GeV agree well with unity.</p>
<h2 id="spectrum">Does the prediction reproduce the muon spectrum?</h2>
<p>In each bin h, A and B count nonisolated and isolated muons in the displaced band. At small |d<sub>xy</sub>|, C and D count nonisolated and isolated muons.
To predict a muon bin u we weight each C event by the displaced transfer factor B<sub>h</sub>/A<sub>h</sub> for its bin. The resulting sum over u reproduces the full ABCD prediction exactly. There is no rescaling to the observed total.</p>
{figure("muon","Both predictions evaluated in the same reconstructed muon bins. The uncertainties include the common transfer factor for events in the same parent bin.")}
{table(["Muon pₜ (GeV)","Muon bins","Hadron bins","Change (percentage points)"],pts)}
<h2 id="example">A nearly correct hadron yield can hide a distorted muon spectrum</h2>
<p>Consider one central parent bin, 40 ≤ p<sub>T</sub>(H<sub>b</sub>) &lt; 50 GeV and 0 ≤ η(H<sub>b</sub>) &lt; 1.2.
The displaced transfer B/A is {int(target.B)} / {int(target.A)} = <b>{target.transfer:.3f}</b> for every muon in that bin.
The total prediction / truth is {target.pred_over_truth:.3f} ± {target.ratio_se:.3f}. The required ratio D/C still varies strongly with muon p<sub>T</sub>.</p>
{table(["Muon pₜ (GeV)","C","D","D / (C+D)","D / C","Prediction / truth"],example)}
<p>This explains the poor muon spectrum even for a well-predicted parent bin. The example uses observed counts within a finite parent interval. It cannot isolate the effects of decay kinematics, the surrounding jet or reconstruction.</p>
<h2 id="checks">Binning and finite-count checks</h2>
{table(["Hadron grid","Bins","Min A","Min B","Bias","A+1 check"],checks)}
<p>Parent p<sub>T</sub> boundaries start at zero and include the entire high tail. Internal edges in GeV are 40, 50, 60, 80 for the main test, 42, 47, 53, 62 for approximately equal displaced occupancy, and 38, 42, 45, 48, 51, 54, 58, 63, 73 for the finer test.
The main signed η boundaries are −1.2, 0, 1.2. The finest grid adds ±0.6 and ±1.8.
The A+1 check replaces C × B/A by C × B/(A+1) to assess sensitivity to sparse denominator counts. This change does not restore closure.</p>
<h2 id="extended">Extended ABCD cross-check</h2>
<p>For this comparison only, combine charges and η signs and use two |η| intervals divided at 1.2, with the five p<sub>T</sub> intervals of each object.
The extended prediction is C × R<sub>near</sub>² / R<sub>far</sub>, where R denotes the isolated to nonisolated ratio. The displaced band is split at 0.10 cm.
Only 1,022 events enter the far band and the smallest far count in a parent cell is six. This limits precision and the reliability of the asymptotic Poisson deviance test.</p>
{table(["Binning","Method","Bias","Deviance / bins","Asymptotic p"],ext)}
<p>The extended results do not establish an improvement from using parent kinematics.</p>
<h2 id="files">Selection and numerical results</h2>
<p>Full {meta["sample"]} sample, {meta["events"]:,} events in {meta["nfiles"]:,} files, unit weights.
The <a href="../261221_qcd_abcd_b/report.html">direct semileptonic selection</a> requires a stable generator muon matched to the selected reco muon, an open b hadron as first recorded non-muon parent and a muon neutrino of the expected sign from the same parent. Recorded NanoAOD ancestry can omit intermediate particles.
Generator p<sub>T</sub> and η are taken from that exact mother. All {meta["outside"]:,} events with |η(H<sub>b</sub>)| ≥ 2.4 are retained.
The parent test is a simulation diagnostic and requires generator information.</p>
<p>Muon p<sub>T</sub> edges are 26, 28, 30, 33, 40, 56 GeV, with |η| &lt; 2.4.
Keep m<sub>T</sub> ≥ 40 GeV, relative isolation threshold 0.15, beam-spot |d<sub>xy</sub>| &lt; 0.05 cm for the target and 0.05–0.15 cm for the displaced band.
The prompt, low-mass dimuon, DY-like and quarkonium vetoes are unchanged. No smoothing or fitted correction is applied.</p>
<p>Statistical uncertainties use first-order Poisson propagation from the joint counts in transfer bin, reconstructed muon bin and ABCD region.
Paired differences use the same underlying counts. X² sums squared standardized B residuals conditional on both margins. The null draws sample hypergeometric distributions independently in each cell.</p>
<p>{links} · <a href="provenance.json">Provenance</a></p>
<p>Covariance of prediction / truth, in ratio units, for each scheme &nbsp; {covlinks}</p>
<p>In cells.csv use grid = h for parent kinematics and mu for muon kinematics. The suffix _q retains charge. In projections.csv, pt0–pt4 and et0–et3 follow ascending reconstructed muon edges.
Cell numbers refer to transfer_bin in grid mu_q, also used as muon_bin in joint.csv. In extended.csv A and B denote the near band, Ax and Bx the far band.</p></main></html>"""
    (out / "report.html").write_text(page)
