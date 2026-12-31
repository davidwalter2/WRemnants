"""Plots and interactive table of four-dimensional isolation × dxy closure."""

from pathlib import Path

import matplotlib.pyplot as plt
import matplotlib.ticker as ticker
import mplhep as hep
import numpy as np
from wums import plot_tools
from wremnants.utilities.styles import styles
from .report import plot_writer, PT_LABEL
from .strata import measure_w, W, PT, ETA
from .web import table, figure

hep.style.use(hep.style.ROOT)
AXIS_NAMES = {"ptW": "pₜ(W)", "mt": "mₜ(W)", "none": "No W split"}
SYMBOLS = {"ptW": r"$p_{\mathrm{T}}(W)$", "mt": r"$m_{\mathrm{T}}(W)$"}


def intervals(edges):
    return [
        f"{l:g}–{h:g}" if np.isfinite(h) else f"≥{l:g}"
        for l, h in zip(edges, edges[1:])
    ]


def map_plot(t, var, args, sample="QCD MC"):
    fig, axs = plt.subplots(2, 4, figsize=(17, 8.3), sharex=True, sharey=True)
    fig.subplots_adjust(
        wspace=0.09, hspace=0.21, top=0.82, bottom=0.18, left=0.125, right=0.99
    )
    fig.text(0.125, 0.948, "CMS", weight="bold", size=25)
    fig.text(0.183, 0.948, "Simulation " + args.cmsDecor, style="italic", size=18)
    fig.text(0.99, 0.948, "2016 postVFP    (13 TeV)", size=17, ha="right")
    fig.text(
        0.125,
        0.888,
        sample + "   /   Simple ABCD   /   Labels show prediction ÷ truth",
        size=18,
    )
    for col, label in enumerate(intervals(W[var])):
        for row, q in enumerate([-1, 1]):
            ax = axs[row, col]
            g = t[(t.q == q) & (t.w_bin == col)].sort_values(["eta_lo", "pt_lo"])
            z = g.pull.values.reshape(4, 5)
            r = g.pred_over_truth.values.reshape(4, 5)
            im = ax.imshow(
                z,
                origin="lower",
                interpolation="nearest",
                aspect="auto",
                vmin=-4,
                vmax=4,
                cmap="RdBu_r",
            )
            for (i, j), k in np.ndenumerate(r):
                ax.text(
                    j,
                    i,
                    f"{k:.2f}",
                    ha="center",
                    va="center",
                    fontsize=14,
                    color="white" if abs(z[i, j]) >= 2.25 else "#122433",
                )
            ax.set_xticks(range(5), intervals(PT))
            ax.set_yticks(
                range(4), ["−2.4 to −1.2", "−1.2 to 0", "0 to 1.2", "1.2 to 2.4"]
            )
            for axis in [ax.xaxis, ax.yaxis]:
                axis.set_minor_locator(ticker.NullLocator())
            ax.tick_params(length=0, labelsize=13, pad=6)
            if row == 0:
                ax.set_title(SYMBOLS[var] + "  " + label + " GeV", fontsize=16, pad=10)
            if col == 0:
                ax.set_ylabel(
                    [r"$\mu^-$", r"$\mu^+$"][row] + "   " + styles.axis_labels["eta"],
                    fontsize=18,
                    loc="center",
                )
            if row == 1:
                ax.set_xlabel(PT_LABEL, fontsize=14, loc="center", labelpad=6)
    cax = fig.add_axes([0.286, 0.065, 0.54, 0.022])
    cb = fig.colorbar(im, cax=cax, orientation="horizontal", extend="both")
    cb.ax.tick_params(labelsize=12, length=4)
    cb.ax.xaxis.set_minor_locator(ticker.NullLocator())
    cb.set_label(
        "Signed residual    ·    negative = underprediction, positive = overprediction",
        fontsize=14,
        loc="center",
    )
    return fig


def bias_plot(summary, args):
    fig, axes = plt.subplots(1, 2, figsize=(14, 6.6), sharey=True)
    fig.subplots_adjust(wspace=0.06, top=0.81)
    for ax, var in zip(axes, W):
        data = summary[
            (summary.axis == var)
            & (summary["sample"] == "signal")
            & (summary.w_bin >= 0)
            & (summary.q == 0)
        ]
        ax.axhline(0, color="black", lw=1)
        for i, (region, label, color, marker) in enumerate(
            [
                ("central", r"$|\eta^\mu| < 1.2$", "tab:blue", "o"),
                ("forward", r"$1.2 \leq |\eta^\mu| < 2.4$", "tab:red", "s"),
                ("all", "All " + r"$\eta^\mu$", "black", "D"),
            ]
        ):
            g = data[data.region == region].sort_values("w_bin")
            ax.errorbar(
                g.w_bin + (i - 1) * 0.12,
                g.bias,
                yerr=g.err,
                fmt=marker,
                color=color,
                lw=1.8,
                ms=8,
                capsize=3,
                label=label,
            )
        ax.set_xlim(-0.45, 3.45)
        ax.set_ylim(-42, 53)
        ax.set_xticks(np.arange(4), intervals(W[var]))
        ax.xaxis.set_minor_locator(ticker.NullLocator())
        ax.tick_params(labelsize=16)
        ax.set_xlabel(SYMBOLS[var] + " (GeV)", fontsize=19)
        ax.grid(axis="y", alpha=0.2)
    axes[0].set_ylabel("Prediction / truth − 1  (%)", fontsize=19)
    plot_tools.add_decor(
        axes[0],
        "CMS",
        "Simulation " + args.cmsDecor,
        data=False,
        lumi=None,
        loc=0,
        text_size=15,
        no_energy=True,
    )
    axes[1].set_title(
        "QCD MC  ·  simple ABCD with isolation and "
        + r"$|d_{xy}^{\mathrm{BS}}|$    (13 TeV)",
        fontsize=15,
    )
    axes[0].legend(
        loc="upper center",
        bbox_to_anchor=(1.02, 1.3),
        frameon=False,
        ncols=3,
        fontsize=16,
    )
    return fig


def run(args, outdir):
    out = Path(outdir)
    tables, summary, tests, meta, trends = measure_w(args.infile, out)
    save, provenance = plot_writer(args, out, meta)
    for var in W:
        save(map_plot(tables[var], var, args), "cells_" + var)
    save(bias_plot(summary, args), "eta_vs_W")
    write_report(out, tables, summary, tests, trends, provenance)


def explorer(tables):
    lines = []
    for var in W:
        for t in tables[var].itertuples():
            charge = "μ−" if t.q < 0 else "μ+"
            mark = "over" if t.pull >= 2 else "under" if t.pull <= -2 else ""
            w = intervals(W[var])[t.w_bin]
            lines.append(
                f"""<tr data-axis="{var}" data-w="{t.w_bin}" data-charge="{t.q}" data-eta="{t.eta_lo:g}" data-pt="{t.pt_lo:g}" data-mark="{mark}">
                <td>{charge}</td><td>{t.eta_lo:g} to {t.eta_hi:g}</td><td>{t.pt_lo:g}–{t.pt_hi:g}</td><td>{w}</td>
                <td>{t.A}</td><td>{t.B}</td><td>{t.C}</td><td>{t.D}</td><td>{t.pred:.1f}</td>
                <td class="{mark}">{t.pred_over_truth:.2f} ± {t.ratio_se:.2f}</td><td>{t.pull:+.2f}</td><td>{t.p_exact:.3g}</td></tr>"""
            )

    def select(name, label, options, allbins=True):
        opts = '<option value="">All</option>' if allbins else ""
        opts += "".join(
            f'<option value="{value}">{text}</option>' for value, text in options
        )
        return f'<label>{label}<select id="{name}">{opts}</select></label>'

    fields = [
        select("axis", "W variable", [(k, AXIS_NAMES[k]) for k in W], False),
        select("w", "W bin (GeV)", enumerate(intervals(W["ptW"]))),
        select("charge", "Charge", [(-1, "μ−"), (1, "μ+")]),
        select(
            "eta",
            "Muon η",
            [(f"{x:g}", f"{x:g} to {y:g}") for x, y in zip(ETA, ETA[1:])],
        ),
        select("pt", "Muon pT (GeV)", zip(PT, intervals(PT))),
        select("mark", "Residual", [("under", "≤ −2"), ("over", "≥ +2")]),
    ]
    headings = [
        "μ",
        "Signed η",
        "μ pT",
        "W bin",
        "A",
        "B",
        "C",
        "D",
        "Pred.",
        "Pred. / D",
        "Residual",
        "Exact p",
    ]
    return (
        f"""<div class="controls">{''.join(fields)}</div>
    <p id="count" aria-live="polite"></p><div class="scroll" id="bins">
    <table><thead><tr>{''.join(f'<th>{h}</th>' for h in headings)}</tr></thead>
    <tbody>{''.join(lines)}</tbody></table></div>"""
        + """
    <script>
    const fields = Array.from(document.querySelectorAll("select"));
    const rows = Array.from(document.querySelectorAll("#bins tbody tr"));
    function update(event) {
      if (event && event.target.id === 'axis') {
        const choices = fields[0].value==='ptW' ? ['0–10','10–20','20–30','≥30'] : ['40–45','45–50','50–60','≥60'];
        choices.forEach((s,i)=>fields[1].options[i+1].text=s);
        fields[1].value='';
      }
      let n=0;
      rows.forEach(r=>{
        r.hidden=fields.some(sel=>sel.value && r.dataset[sel.id]!==sel.value);
        if(!r.hidden) n++;
      });
      document.getElementById('count').textContent=n+' of 160 bins shown';
      document.getElementById('bins').scrollTop=0;
    }
    fields.forEach(sel=>sel.addEventListener('change',update));
    update();
    </script>"""
    )


STYLE = """<style>
*{box-sizing:border-box}body{margin:auto;max-width:1210px;padding:30px 4%;font:17px/1.48 system-ui,sans-serif;color:#172e3f}
h1,h2{line-height:1.17;letter-spacing:-.03em}h1{font-size:clamp(30px,3.5vw,44px);margin:.4em 0}
h2{margin:1.4em 0 .5em;border-top:1px solid #c7d4de;padding-top:.9em}
a{color:#075d90}.kicker{font-size:14px;letter-spacing:.07em;font-weight:700;color:#315571}
.lead{font-size:1.16rem}.scroll{overflow:auto;margin:1em 0}table{width:100%;border-spacing:0;font-variant-numeric:tabular-nums;font-size:.94rem}
th,td{text-align:right;white-space:nowrap;padding:9px 12px;border-bottom:1px solid #dbe2e6}
th{background:#e9f1f6;color:#26485e}th:first-child,td:first-child{text-align:left}
#bins{max-height:510px}#bins table{font-size:14px}#bins th{position:sticky;top:0}
#bins td,#bins th{padding:7px}.under{background:#d8edf9}.over{background:#fce1da}
.controls{display:flex;gap:12px;flex-wrap:wrap}label{display:grid;font-size:.86rem;color:#26485e;gap:5px}
select{background:white;padding:5px 10px;border:1px solid #9db1bf;border-radius:4px;color:#172e3f;font-size:1rem}
figure{margin:22px 0}img{width:100%;display:block;max-width:1050px;margin:auto}
figcaption,small,#count{font-size:15px;color:#496174}figcaption{margin-top:.5em}
</style>"""


def write_report(out, tables, summary, tests, trends, meta):
    def entry(var, w=-1, region="all", q=0, sample="signal"):
        return summary[
            (summary.axis == var)
            & (summary.w_bin == w)
            & (summary.region == region)
            & (summary.q == q)
            & (summary["sample"] == sample)
        ].iloc[0]

    def test(var, grid="primary", w=-1):
        return tests[
            (tests.axis == var) & (tests.grid == grid) & (tests.w_bin == w)
        ].iloc[0]

    def bias(*args):
        row = entry(*args)
        return f"{row.bias:+.1f} ± {row.err:.1f}%"

    def pvalue(x):
        return f"{x.p_cond:.3g}" if x.n_ge else "0 / 50k toys"

    by_w = []
    for var, edges in W.items():
        for i, label in enumerate(intervals(edges)):
            r = test(var, w=i)
            by_w.append(
                [
                    AXIS_NAMES[var],
                    label,
                    *[bias(var, i, key) for key in ("all", "central", "forward")],
                    f"{r.X2:.1f}",
                    pvalue(r),
                ]
            )
    by_eta = [
        [
            AXIS_NAMES[var],
            *[bias(var, -1, k) for k in ("all", "central", "forward")],
            f"{entry(var).finite_bias:+.1f}%",
            int(entry(var).n_exact_p05),
        ]
        for var in ("none", "ptW", "mt")
    ]
    by_charge = [
        [
            AXIS_NAMES[var],
            "μ−" if q < 0 else "μ+",
            *[bias(var, -1, key, q) for key in ("all", "central", "forward")],
        ]
        for var in W
        for q in [-1, 1]
    ]
    density = []
    for var in W:
        t = test(var, "native")
        density.append(
            [
                AXIS_NAMES[var],
                f"{t.cells:,}",
                f"{t.informative:,}",
                f"{100*t.D_without_A/t.D:.1f}%",
                f"{100*t.D_usable/t.D:.1f}%",
                f"{t.Z_central:+.1f}",
                f"{t.Z_forward:+.1f}",
            ]
        )
    shifts = [
        [
            AXIS_NAMES[v],
            f'{s["improvement"]:.2f} / 3',
            f'{s["p"]:.3f}',
            " · ".join(f"{x:.3f}" for x in s["relative_K"]),
        ]
        for v, s in trends.items()
    ]
    links = " · ".join(
        f'<a href="{name}">{label}</a>'
        for name, label in [
            ("cells.csv", "All bins"),
            ("summary.csv", "Projected predictions"),
            ("tests.csv", "Closure tests"),
            ("trends.json", "W dependence"),
            ("native_ptW.csv.gz", "Fine pT(W)"),
            ("native_mt.csv.gz", "Fine mT(W)"),
            ("provenance.json", "Provenance"),
        ]
    )
    page = f"""<!doctype html><html lang="en"><meta charset="utf-8">
<meta name="viewport" content="width=device-width,initial-scale=1">
<title>Simple ABCD closure by reconstructed W kinematics</title>
{STYLE}<main><div class="kicker">CMS SIMULATION &nbsp; / &nbsp; 2016 POSTVFP &nbsp; / &nbsp; 21 DEC 2026</div>
<h1>Simple ABCD closure in bins of W kinematics</h1>
<p class="lead"><strong>Neither W variable removes the central–forward discrepancy.</strong>
With either split, isolation × |d<sub>xy</sub>| underpredicts the central QCD yield by about 22% and overpredicts the forward yield by 24–25%.
The effect is present for both charges. The remaining dependence on reconstructed p<sub>T</sub>(W) is stronger than the evidence for an m<sub>T</sub> trend.</p>
<p><a href="#maps">4D maps</a> · <a href="#explore">Inspect individual bins</a> · <a href="#fine">Fine binning</a> · <a href="#files">Downloads</a> · <a href="../261221_qcd_abcd/report.html">Original closure study</a></p>
<p>Every prediction uses the charge, signed η, muon p<sub>T</sub> and W bin of the event. The percentages are
<b>100 × (Σ prediction / Σ truth − 1)</b>, summing after the per-bin ABCD calculation. Errors are statistical only.</p>
{table(["Fourth variable","All η","|η| &lt; 1.2","1.2 ≤ |η| &lt; 2.4","A+1 check","Bins with p &lt; .05"],by_eta)}
<p>The no-split reference uses 40 muon bins. Each W split has 160 bins, all with nonzero counts in all four ABCD regions.
The A+1 column shows the inclusive result with a finite-count diagnostic described below. The individual two-sided Fisher p-values are unadjusted.</p>
{figure("eta_vs_W","Predictions in each W interval are summed over the remaining dimensions. Click any plot for the full PDF.")}
{table(["Axis","GeV","All η","Central","Forward","X² (40 bins)","Conditional p"],by_w)}
<p>For each W variable the combined test of all 160 bins gives X² = {test("ptW").X2:.1f} for p<sub>T</sub>(W) and {test("mt").X2:.1f} for m<sub>T</sub>(W).
None of 50,000 simulated tables under closure reaches either observed statistic. The two partitions reuse the same events.</p>
{table(["Axis","Charge","All η","Central","Forward"],by_charge)}
<h2 id="maps">Every charge, η, muon p<sub>T</sub> and W bin</h2>
<p>The printed value is prediction / truth. Blue denotes underprediction and red overprediction.
Color encodes the signed statistical residual. A large ratio with only a few controls can have a large uncertainty.</p>
{figure("cells_ptW","Reconstructed W transverse momentum. The ratio of 6.00 for a negative muon in the second W interval has just three events in A.")}
{figure("cells_mt","Reconstructed W transverse mass. The central deficit is present on both sides of η = 0.")}
<h2 id="explore">Inspect individual bins</h2>
<p>A and B are displaced muons failing and passing isolation. C and D are the corresponding counts below the impact parameter cut.
Pred. = C × B / A. D is the direct QCD count. All momentum and mass intervals are in GeV.</p>
{explorer(tables)}
<h2>Additional dependence at fixed muon kinematics</h2>
<p>Allow an independent log(truth / prediction) offset for each of the 40 charge–η–p<sub>T</sub> bins. Then add a common W-bin dependence.
The last column gives the fitted change in the required correction relative to the first W bin, in increasing W-bin order.</p>
{table(["Axis","Δ deviance / ndf","p","Relative correction factors"],shifts)}
<p>These are exploratory likelihood-ratio tests with a four-count Poisson likelihood and profiled control rates.
They test a coherent W dependence after accounting for muon kinematics. The fitted offsets are only a diagnostic.
All predictions above are uncorrected simple ABCD.</p>
<h2 id="fine">Can the sample support the native binning?</h2>
<p>The finer grid uses 48 signed η bins, 30 one-GeV muon p<sub>T</sub> bins and two charges.
Reconstructed p<sub>T</sub>(W) has 2 GeV steps through 80 GeV plus overflow. The transverse mass uses the W histmaker edges from 40 to 120 GeV plus overflow.</p>
{table(["Variable","All cells","Informative","D with A=0","D with A≥2, B≥1","Central Z","Forward Z"],density)}
<p>The percentages weight cells by their true signal yield. The fine grid lacks enough displaced controls for a reliable yield prediction.
We retain empty cells in the downloads. A blank ratio has a zero denominator.
The signed Z scores combine isolation residuals within fine cells and still show the opposite biases.
Cells with no variation at fixed margins carry no information. In very sparse bins a sum of squared residuals has little sensitivity to a coherent sign.</p>
<h2>Selection and checks</h2>
<p>Unit-weight <code>{meta["sample"]}</code> with {meta["events"]:,} input events. The cleaned selection matches the previous study,
including the reconstructed low-mass pair veto, prompt generator match veto and removal of DY-like pairs, J/ψ, ψ(2S) and Υ(1S, 2S, 3S) including nonprompt decays.
The main selection keeps m<sub>T</sub> ≥ 40 GeV in all regions. The relative isolation threshold is 0.15.
The beam-spot impact parameter satisfies |d<sub>xy</sub>| &lt; 0.05 cm in the target and 0.05–0.15 cm in the displaced controls.
We reconstruct p<sub>T</sub>(W) from the vector sum of the muon and XY-corrected DeepMETPVRobust.
Each grid contains the same A = 7,673, B = 7,048, C = 316,243 and D = 297,381 events.
All four counts agree in each muon bin after integrating either W variable.</p>
<p>The standard WRemnants simple selector was evaluated with both W observables treated as binning variables.
We checked predictions against C × B / A in every primary bin. Uncertainties use independent Poisson counts with first-order propagation,
which is approximate for small counts. Dividing by A+1 instead of A tests the leading small-denominator bias.
The overall result moves closer to zero while the opposite η biases remain.</p>
<p>Under simple closure the isolated control count B at fixed row and column totals is hypergeometric with population A+B+C+D, isolated total B+D and draws A+B.
The residual is B minus its conditional expectation divided by its conditional standard deviation.
X² sums the squared residuals. Its null distribution uses independent fixed-margin draws in each cell.
The slice p-values use (exceedances + 1) / (toys + 1). The central and forward Z scores divide the sum of the unstandardized residuals by the square root of their summed conditional variances.</p>
<p>Additional checks in the CSVs cover m<sub>T</sub> below 40 GeV and p<sub>T</sub>(W) without the m<sub>T</sub> cut.
The low-mass slices give {bias("mt",0,"all",0,"low")} for 0–20 GeV and {bias("mt",1,"all",0,"low")} for 20–40 GeV.</p>
<h2 id="files">Downloads</h2><p>{links}</p>
<p><small>In the summary, q = 0 sums both charges and w_bin = −1 sums W bins after prediction.
The signal, low and inclusive samples respectively select mT ≥ 40 GeV, mT &lt; 40 GeV and all mT.
The column K is truth / prediction. The signed residual and the plotted ratios use positive signs for overprediction.
Sources are in WRemnants under scripts/studies/qcd_abcd, with scripts/plotting/fakes/closure.py --qcdDifferential.</small></p>
</main></html>"""
    (out / "report.html").write_text(page)
    (out / "00_README.txt").write_text(
        "QCD MC simple isolation x dxy closure in four dimensions. See report.html for the per-bin explorer, W slices and fine binning checks.\n"
    )
