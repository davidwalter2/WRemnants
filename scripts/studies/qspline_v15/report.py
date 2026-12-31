"""Publish tables of conditional response, matched comparisons and held-out coverage."""

import json, os
from pathlib import Path
import numpy as np

out = Path(os.environ["O"])
dest = Path.home() / "public_html/CMS/ZMass/261218_quantile_splines"
names = dict(J="J/ψ", Y="Υ", W="W", Z="Z", combined="Combined μ", K="K±", Pi="π±")
html = [
    """<!doctype html><html lang="en"><meta charset="utf-8"><meta name="viewport" content="width=device-width, initial-scale=1">
<title>NanoAOD v15 track response</title>
<style>body{max-width:1120px;margin:auto;padding:2em;font:16px/1.5 system-ui;color:#172d43}h2{margin-top:2em}p{max-width:85ch}table{font-size:14px;font-variant-numeric:tabular-nums;border-collapse:collapse;white-space:nowrap}td,th{padding:6px 12px;text-align:right}th{background:#183451;color:white}tr:nth-child(even){background:#edf4f6}div{overflow:auto}summary{cursor:pointer;margin:1em 0;color:#00627a}strong{color:#086577}code{overflow-wrap:anywhere}</style>
<strong>CMS simulation · 2016 postVFP · 18 December 2026</strong>
<h1>Track response from 1 to 100 GeV</h1>
<p>Exploratory fits for the Z mass measurement using the <a href="https://github.com/WMass/WRemnants/pull/797">PR 797</a> quantile model. The response is reconstructed over generated signed inverse momentum. A positive shift means lower reconstructed momentum at fixed truth. Fits use unsmeared ideal-geometry CVH tracks.</p>
<h2>Can one response cover all sources?</h2>
<p><strong>W and Z agree in the core. The low-pT samples show measurable differences.</strong> The matched J/ψ median exceeds Υ by 88 ± 10 ppm at 5–8 GeV, while W minus Z is −31 ± 19 ppm at 30–50 GeV. The differences can include skim and reconstruction effects. Repeating the comparison with 0.125 GeV and 0.05 η bins gave 87.5 ± 10.2 ppm at 5–8 GeV. Keep the separate models for transfer checks before using a combined response for a mass fit.</p>
<p>In an initial fit the Υ test sample had 89.16% below the fitted median at 2–3 GeV. The revised Υ fit starts at 3 GeV. The combined fit takes J/ψ from 1 GeV, Υ from 3 GeV and W/Z from 5 GeV. The empirical comparison retains all low-pT tracks to expose selection effects. Reusing the test sample to identify the threshold makes the revised coverage a diagnostic.</p>
<h2>Where each fit is supported</h2>
<p>Each listed range is the intersection across signed η and charge cells of the fitted pT ranges for that pixel class. The model freezes the shape outside each cell’s range. Even inside these intervals a trigger or reconstruction threshold can bias the response. Counts include both classes. Reduced rank counts show how many of 24 pixel cells required a lower rank for positivity.</p>"""
]


def table(head, rows):
    html.append(
        "<div><table><thead><tr>"
        + "".join("<th>" + x + "</th>" for x in head.split("|"))
        + "</tr></thead><tbody>"
    )
    for row in rows:
        html.append("<tr>" + "".join(f"<td>{v}</td>" for v in row) + "</tr>")
    html.append("</tbody></table></div>")


def span(z, c):
    r = z[c + "_prange"]
    l, h = r[:, :, 0].max(), r[:, :, 1].min()
    return f"{l:.1f}–{h:.1f}" if l < h else "none"


def metrics(h):
    n = h.sum()
    return [f"{n:,.0f}"] + [f"{100*v/n:.3f}" for v in [h[:3].sum(), h[2:4].sum(), h[1:5].sum()]]


rows = []
tests = []
details = {}
for k, name in names.items():
    z = np.load(out / (k + ".npz"))
    test = np.load(out / (k + ".test.npy"))
    rows.append(
        [
            name,
            f"{z['counts'].sum():,}",
            f"{test.sum():,.0f}",
            span(z, "pix_indep_r3"),
            span(z, "nopix_indep_r1"),
            (z["pix_indep_r3_rank"] < 3).sum(),
            k + ".npz",
        ]
    )
    for y in [1, 0]:
        tests.append([name, "pixel" if y else "no pixel", *metrics(test[:, y].sum(axis=0))])
    edges = [1, 2, 3, 4, 6, 10, 15, 20, 30, 45, 60, 81, 100]
    details[name] = [
        [f"{l}–{h}", "pixel" if y else "no pixel", *metrics(t[y])]
        for l, h, t in zip(edges, edges[1:], test)
        for y in [1, 0]
        if t[y].sum()
    ]
table("Source|Training|Test|Pixel GeV|No pixel GeV|Reduced rank|Ceph file", rows)
html.append(
    """<h2>Muon compatibility in the overlap</h2>
<p>Each row compares the first sample minus the second for muons with pixel hits. Median differences are in ppm. Width is half the central 68.27% interval. The width column gives 100 times the log width ratio. Tail differences use |q − 1| &gt; 5% and are in percentage points. Errors are delete-one-file jackknife estimates with matching weights fixed. These are descriptive comparisons across selected samples, with correlated slices and no trials correction.</p>
<p>Both samples are standardized to the same generated charge, η (0.1) and pT distribution (0.25 GeV below 10, 0.5 to 25, then 1 GeV). Cells require ten tracks per source. The common weight is proportional to n₁n₂/(n₁+n₂). Rows require at least 1,000 summed common weights. The last columns show average conditional spline differences restricted to joint fitted support and the fraction of the matched weight there. Averages of conditional quantiles can differ from the quantile of a mixture.</p>"""
)
rows = []
for d in json.loads((out / "comparison.json").read_text()):
    fmt = lambda x, i: f"{x:.{[1,3,3][i]}f}"
    rows.append(
        [
            " − ".join(names[s] for s in d["pair"]),
            f"{d['lo']}–{d['hi']}",
            f"{min(d['neff']):,}",
            *[fmt(v, i) + " ± " + fmt(e, i) for i, (v, e) in enumerate(zip(d["delta"], d["err"]))],
            "",
        ]
    )
    rows[-1] = (
        rows[-1][:-1]
        + ([fmt(v, i) for i, v in enumerate(d["pred"])] if d["pred"] else ["—", "—"])
        + [f"{d['support']:.0%}"]
    )
table("Pair|GeV|Min. effective N|Median ppm|Width %|Tails pp|Fit ppm|Fit width %|Support", rows)
html.append(
    """<h2>Held-out quantile coverage</h2><p>Every fifth file was excluded from fitting. Compare the observed fraction below the model median and inside its central intervals with 50%, 68.269% and 95.450%. The test conditions on the observed pixel class and includes frozen endpoints. Quantile thresholds use linear interpolation on a grid of at most 5 MeV. The two-sigma interval contains 95.435% of combined pixel muons, but only 94.93% of pixel tracks from each gun. The largest deficit occurs for kaons without pixel hits. Validate hadron tails separately before using these weights in calibration. Coverage alone cannot validate the density derivatives or mass templates.</p>"""
)
head = "Sample|Class|Tracks|Below median %|Within ±1 %|Within ±2 %"
table(head, tests)
for name, rows in details.items():
    html.append("<details><summary>" + name + " by generated pT</summary>")
    table(head.replace("Sample", "GeV"), rows)
    html.append("</details>")
html.append(
    """<h2>Selection and limitations</h2>
<p>The 558 ROOT files comprise 64 W± and 60 DY→μμ MiNNLO files (v1.0), 46 J/ψ and 68 Υ alignment skim files (v1.2), and 160 files each from the v1.4 block 0 K and π guns. Deterministic random file sampling within each production. No luminosity, generator sign, spectrum, pileup or pixel reweighting. The combined model reflects sample counts. Quarkonium skims, the W/Z selections and gun environments differ.</p>
<p>Use Muon or Track genPartIdx, same charge, correct PDG species, |η gen| &lt; 2.4, |η reco| &lt; 3 and positive ideal CVH pT. Require the appropriate parent after muon copies, including Υ(1S,2S,3S) and Z/γ*. No analysis ID or isolation applied. Matching can truncate far tails. The gun results are conditional on reconstructed matched tracks and do not describe survival, decay or reconstruction efficiencies.</p>
<p>Use the low-rank builder in ZMass/calibration_studies/resolution with 1 GeV bins, 12 signed η bins, independent charges and up to rank 3 with pixels. Sparse no-pixel tracks share rank 1 shapes across charge and η signs in three |η| bands. For pion tracks without pixels the minimum statistical reach for accepting a median was lowered from 1 to 0.625 Gaussian units, since the forward band otherwise had a single usable pT node. For both hadron samples without pixel hits the tail margin is 0.625. The shortest fitted tail reaches 1.125, so the C++ reach parameter is floored at 1.5 and that join is at 0.875, inside the fitted knots. The fraction spline smooths local counts with a prior of 500 tracks at the cell mean. No data calibration or nominal weight change was applied.</p>
<h2>Monotonicity and CPU time</h2><p>The original fit minimizes residuals without a positivity constraint. The shipped table passes a continuous numerical bound on all 192 cells. On each knot rectangle, the derivative is a cubic-in-pT, quartic-in-t tensor polynomial (degrees 3 and 4). Bernstein coefficients bound it over the rectangle. Subdivision tightens bounds near moving tail joins. The lower bounds are 0.00691 with pixels and 0.00778 without. The exponential continuation preserves the sign. This checks ordering in probability, independent of trends with pT.</p>
<p>ROOT C++ point helper, one matched muon per call, 3,000 W inputs at 25–60 GeV, five warm runs on one Slurm CPU. Median μs per muon were 445.0 for PR legacy TFLite, 39.6 for PR quantile, 1.67 for the later native legacy reader, and 8.09 for a study-only variant deferring tail preparation and using the converged Newton step. The two variants agreed to 10⁻⁹ on this input after scaling absolute differences by 1 + |reference|. Timing excludes loading, file I/O, full histmaking, folding and pixel weights.</p>
<p>All seven files passed the continuous derivative check. For 3,000 test inputs per model (q from 0.95 to 1.05), both point weights from the WRemnants C++ helper matched Python within 3.4 × 10⁻¹⁰ using the same scaled difference.</p><p>Models and manifests on SubMIT in <code>"""
    + str(out)
    + """/</code>. Reproduction scripts in <code>WRemnants/scripts/studies/qspline_v15/</code>.</p></html>"""
)
dest.mkdir(parents=True, exist_ok=True)
(dest / "response.html").write_text("\n".join(html))
