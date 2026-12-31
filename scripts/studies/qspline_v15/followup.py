"""Publish the December 2026 diagnostic report alongside plots.py outputs."""

from pathlib import Path
import json, os
import numpy as np

d = Path(os.environ["O"]) / "extension"
web = Path.home() / "public_html/CMS/ZMass/261218_response_followup"
body = [
    """<!doctype html><html lang="en"><meta charset="utf-8"><meta name="viewport" content="width=device-width,initial-scale=1">
<title>Muon and hadron response for the Z mass fit</title>
<style>body{margin:auto;max-width:1050px;padding:3%;font:17px/1.53 system-ui;color:#16304a}
h1,h2{line-height:1.15}h2{margin-top:2em;border-top:2px solid #087469;padding-top:.6em}p{max-width:90ch}a,strong{color:#056960}
figure{margin:1.8em 0}img{width:100%}figcaption{font-size:.92em}div{overflow:auto}table{font-size:15px;border-collapse:collapse;white-space:nowrap;font-variant-numeric:tabular-nums}td,th{text-align:right;padding:.42em .8em}th{background:#16304a;color:white}tr:nth-child(even){background:#eff5f7}code{overflow-wrap:anywhere}</style>
<strong>CMS simulation · 2016 postVFP · 18 December 2026</strong>
<h1>Muon and hadron response for the Z mass fit</h1>
<a href="#reach">Momentum reach</a> · <a href="#pairs">J/ψ and Υ</a> · <a href="#guns">K and π</a> · <a href="#code">Evaluator</a> · <a href="../261218_quantile_splines/response.html">First study</a>
<p>We model the ratio <i>q</i> of reconstructed to generated signed inverse momentum using same-charge matches and unsmeared ideal CVH fits. A higher ratio means lower reconstructed momentum. All momentum bins below refer to generated transverse momentum unless marked reco. These are MC studies for |η| &lt; 2.4.</p>"""
]
add = body.append


def fig(name, text):
    for ext in ["png", "pdf", "log"]:
        assert (web / (name + "." + ext)).stat().st_size > 500
    add(
        f'<figure><a href="{name}.pdf"><img src="{name}.png" alt="{text}"></a><figcaption>{text} · <a href="{name}.pdf">PDF</a> · <a href="{name}.png">PNG</a> · <a href="{name}.log">Log</a></figcaption></figure>'
    )


def table(header, rows):
    add("<div><table><tr>" + "".join(f"<th>{t}</th>" for t in header.split("|")) + "</tr>")
    for row in rows:
        add("<tr>" + "".join(f"<td>{v}</td>" for v in row) + "</tr>")
    add("</table></div>")


def coverage(x):
    return [f"{int(x.sum()):,}"] + [
        f"{100*y/x.sum():.3f}%" for y in [x[:3].sum(), x[2:4].sum(), x[1:5].sum()]
    ]


add(
    """<h2 id="reach">Where can the fits be used?</h2>
<p><strong>For v15 pixel-hit muons the fit spans 3.5–208 GeV across all cells.</strong> Individual cells start as low as 1.5 GeV. The W and Z extension uses 240 files per process above 60 GeV. Above 101 GeV we pool charges and η signs at fixed |η| in training. Test counts remain unpooled. The training sample also includes J/ψ from 1 GeV, Υ from 3 GeV and W/Z from 5 GeV. Thresholds bias the first bins. The nominal fit range alone does not establish precision for a mass fit.</p>
<p>Each row gives the intersection across η and charge. Shapes freeze at individual cell endpoints. Every fifth file was reserved from fitting. The validation set informed model choices, so these tests are diagnostic. The fractions condition on the observed pixel class and include frozen endpoints. Targets are 50%, 68.269% and 95.450%.</p>"""
)
rows = []
for name in ["muon200", "K150", "Pi150", "Kquality", "Piquality"]:
    z = np.load(d / (name + ".npz"))
    t = np.load(d / (name + ".test.npy"))
    for c, y in [("pix", 1), ("nopix", 0)]:
        r = z[next(x for x in z if x.startswith(c + "_") and x.endswith("_prange"))]
        rows.append(
            [
                name,
                ["No pixel", "Pixel"][y],
                f"{r[:,:,0].max():.2f}–{r[:,:,1].min():.2f}",
                *coverage(t[:, y].sum(0)),
            ]
        )
table("Model|Class|Common GeV|Held out|Below median|Central 68%|Central 95%", rows)
add(
    """<p>For pixel-less muons, fitting the median and positive width directly in three |η| bands and estimating a common standardized shape per band reduced central 68% coverage from 79.90% to 68.59%. Only two such tracks were held out at 190–200 GeV. Additional high-pT simulation is needed. The last supported points are 167–173 GeV.</p>"""
)
t = np.load(d / "muon200.test.npy")
edges = np.load(d / "muon200.npz")["test_edges"]
table(
    "Pixel muons, GeV|Held out|Below median|Central 68%|Central 95%",
    [[f"{edges[i]}–{edges[i+1]}", *coverage(t[i, 1])] for i in range(12, 20)],
)
fig(
    "muon_highpt",
    "Pixel-hit muons. Error bars use binomial counting statistics. Sparse bins near 200 GeV limit sensitivity to bias.",
)
add(
    """<p><strong>v9</strong> used generated pT above 9 GeV with a 9–81 GeV histogram. Pixel-hit shapes span 9.5–80.5 GeV. Pixel-less shapes start at 9.5 and end at 55.5–80.5 GeV depending on η and charge. The separate legacy evaluator returns zero outside the open interval (9, 81) GeV.</p>
<p>There is no fixed reco interval. The following check uses one training shard each of W⁺, W⁻ and Z with global medium muons and relative isolation below 0.15. The inputs omit gen pT below 9 GeV, so this cannot establish the low reco boundary. The conventional reco range 26–60 GeV has little endpoint exposure.</p>"""
)
v = np.loadtxt(d / "v9.txt", dtype=int)
table(
    "v9 reco GeV|Muons|Outside shape range|Fraction",
    [
        [f"{a}–{v[i+1,0]}", f"{n:,}", f"{l+h:,}", f"{100*(l+h)/n:.4f}%"]
        for i, (a, n, l, h) in enumerate(v)
        if 20 <= a <= 80
    ],
)
add(
    """<h2 id="pairs">Why J/ψ and Υ differ</h2>
<p><strong>The reconstructed pT threshold explains most of the large shift around 3 GeV.</strong> We repeat the comparison after imposing the same input Muon_pt &gt; 3 GeV cut on each probe. The <a href="https://github.com/cms-sw/cmssw/blob/CMSSW_10_6_X/Alignment/CommonAlignmentProducer/python/ALCARECOTkAlJpsiMuMu_cff.py">J/ψ</a> and <a href="https://github.com/cms-sw/cmssw/blob/CMSSW_10_6_X/Alignment/CommonAlignmentProducer/python/ALCARECOTkAlUpsilonMuMu_cff.py">Υ</a> reference configurations differ in threshold and isolation. These are clues to the selection, not a full reconstruction of the production configuration.</p>
<p>Entries are differences of weighted medians in ppm, J/ψ minus Υ. We match pixel-hit muons in charge, η bins of 0.1 and generated pT bins of 0.025, 0.125 or 0.25 GeV with boundaries at 3.5 and 6 GeV. Each shared cell has at least 10 tracks per source and weight proportional to n₁n₂/(n₁+n₂). Uncertainties use a file jackknife at fixed weights.</p>"""
)
r = sum([json.loads((d / f"origin{i}.json").read_text()) for i in [0, 1]], [])


def point(v):
    return "—" if not v else f"{v[0]:+.0f} ± {v[1]:.0f}"


table(
    "GeV|Baseline|Common cut|Pre-refit|Central|Forward",
    [
        [
            f"{x['lo']}–{x['hi']}",
            *[point(x.get(k)) for k in ["base", "threshold", "raw", "central", "forward"]],
        ]
        for x in r
    ],
)
fig(
    "quarkonium_threshold",
    "Left shows the common probe cut. Right adds a matched partner above 3.25 GeV to that cut.",
)
fig(
    "quarkonium_eta_charge",
    "The residual is concentrated at |η| ≥ 1.2 and has the same sign for both charges.",
)
fig(
    "quarkonium_controls",
    "Matching pileup or hit count separately leaves a residual. The quality check uses high purity, at least ten layers and ΔR below 0.005.",
)
add(
    """<p>The smaller shift above 4 GeV exists before the CVH refit. Additional matching in vertex z, layer count or pixel count also leaves a residual. A pre-skim sample with common isolation and pair selection would help separate selection effects from intrinsic response. Keep the process-specific fits for transfer tests.</p>
<h2 id="guns">Pions and kaons</h2><p>Each overlay uses held-out matched tracks reweighted to the smaller population in each 1 GeV × 0.2 η × charge bin. The core and log-scale tails use different bin widths. We preserve separate particle responses.</p>"""
)
for a, b in [(1, 5), (20, 60), (100, 150)]:
    fig(f"gun_response_{a}_{b}", f"Inclusive charged kaon and pion gun responses at {a}–{b} GeV.")
add(
    """<p>At 1–5 GeV the median layer count is 12 in the core and only 5 for kaons or 6 for pions with |q−1| &gt; 0.10. Such deviations also become more common as the resolution broadens at high momentum. This cut alone does not identify a physical mechanism.</p>
<p><strong>Quality refit</strong> requires high purity, ≥9 tracker layers, relative pT error below 8% and |dxy| below 0.02 cm. The cuts use reconstructed variables. Use these fits only with the same cuts. The fit histogram was widened to 0–2.25 with flow counts retained. Separate validation of efficiency and mass bias is needed. Rates below use the original source populations.</p>"""
)
g = np.load(d / "guns.npz")
table(
    "GeV|Particle|Matched retained|Tail before|Tail after",
    [
        [f"{a}–{b}", s, *[f"{100*v:.2f}%" for v in g[f"summary{k}{j}"][1:4]]]
        for j, (a, b) in enumerate(g["groups"])
        for k, s in [("K", "K"), ("Pi", "π")]
    ],
)
fig(
    "gun_selection",
    "Tail rate and retained fraction. Selection reduces the tail at a cost in matched tracks.",
)
fig(
    "gun_tail_coverage",
    "Coverage of the fitted 95.45% interval. Refitting selected tracks helps at high pT. Low-pT overcoverage remains.",
)
add(
    f"""<h2 id="code">Evaluator and reproducibility</h2>
<p>A short polynomial correction joins Q to each exponential tail through the third derivative in Gaussian level t. Its derivative is bounded so that Q′ stays at least 20% of the positive slope at the junction. Beyond the transition the original exponential is exact. A Bernstein coefficient check tests the spline core separately. General unconstrained fits have no automatic monotonicity guarantee.</p>
<p>The optimized point helper skips unused tail work and uses safeguarded Newton iterations with analytic inversion beyond the transition. Five warm C++ runs on 3,000 W inputs at 25–60 GeV gave medians of 8.13 μs per muon versus 40.00 for <a href="https://github.com/WMass/WRemnants/pull/797">PR 797</a>, 1.67 for native legacy and 451.32 for original TFLite. Timing excludes loading, folding and histogram production. Native legacy is already preferred when legacy is selected. The new join changes some tail weights. The 99th percentile scaled change was below 6 × 10⁻¹¹ but the maximum reached 0.149. Check mass templates before deployment.</p>
<p>Models and diagnostics on SubMIT are under <code>{d}</code>. Use <code>muon200.npz</code> for the revised muon fit. The intermediate <code>combined200.npz</code> has a biased pixel-less component. Reproduction scripts are in <code>WRemnants/scripts/studies/qspline_v15</code>.</p></html>"""
)
(web / "response.html").write_text("\n".join(body))
