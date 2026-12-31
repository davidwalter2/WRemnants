"""Publish held-out pooled and mixture comparisons."""

from pathlib import Path
import numpy as np
import os

d = Path(os.environ["O"]) / "extension"
web = Path.home() / "public_html/CMS/ZMass/261218_response_followup"
html = [
    """<!doctype html><html lang="en"><meta charset="utf-8">
<meta name="viewport" content="width=device-width,initial-scale=1">
<title>Pixel hits and v15 response</title>
<style>body{font:17px/1.5 system-ui;max-width:960px;margin:auto;padding:3%;color:#19314a}a,strong{color:#006658}
div{overflow:auto}table{font-size:15px;border-collapse:collapse;font-variant-numeric:tabular-nums;white-space:nowrap}td,th{text-align:right;padding:.4em .7em}th{background:#19314a;color:white}tr:nth-child(even){background:#eef5f8}code{overflow-wrap:anywhere}</style>
<strong>CMS simulation · 2016 postVFP · 18 December 2026</strong>
<h1>Does v15 need a separate pixel-less response?</h1>
<p><a href="response.html">Extended response study</a> · <a href="https://github.com/WMass/WRemnants/pull/797">PR 797</a></p>
<p>The inclusive model fits the full muon population in one component, including tracks without pixel hits. The two-component model fits each group separately and combines their densities with a fitted fraction. Both use the same training files, signed η and charge categories, high-pT pooling and C³ evaluator. Every fifth file was held out of training. Model choices used earlier validation results.</p>
<h2>Fraction with no valid pixel hits</h2>
<p>Compare W and Z in the same generated pT range and |η| &lt; 2.4. The v9 check uses one training shard per process and the v15 check uses matched ideal CVH muons. These unweighted samples differ in selection and production. They do not isolate the effect of changing the hit-quality requirement.</p>"""
]


def table(head, rows):
    html.append("<div><table><tr>" + "".join(f"<th>{s}</th>" for s in head.split("|")) + "</tr>")
    for row in rows:
        html.append("<tr>" + "".join(f"<td>{s}</td>" for s in row) + "</tr>")
    html.append("</table></div>")


def pct(n, N):
    return f"{100*n/N:.4f}%"


rates = np.load(d / "pixel_rates.npz")
table(
    "Sample|Gen pT (GeV)|Zero hits|All|Fraction",
    [
        [k, tag, f"{v[:,0].sum():,}", f"{v.sum():,}", pct(v[:, 0].sum(), v.sum())]
        for k, a in rates.items()
        for tag, v in zip(["10–26", "26–60"], a)
    ],
)
r = np.load(d / "pixel_test.npy")
assert r.shape == (2, 8, 2, 2, 6) and np.all(r[0, ..., 0] == r[1, ..., 0])
assert r[0, ..., 0].sum() == 10431597
names = ["Mixture", "Inclusive"]


def measures(a):
    return [f"{a[0]:,}"] + [pct(v, a[0]) for v in a[1:5]]


html.append(
    """<h2>Closure without a pixel requirement</h2>
<p>We evaluate both CDFs at the measured inverse-momentum ratio for every held-out track. Neither evaluation uses the individual pixel label. For a calibrated model the expected fractions are 50%, 68.269%, 95.450% and 0.270% respectively. The last column gives the two-sided tail probability outside three Gaussian standard deviations.</p>"""
)
table(
    "Gen pT (GeV)|Model|Muons|Below median|Central 68%|Central 95%|Beyond 3σ",
    [
        [tag, names[j], *measures(x)]
        for tag, g in zip(
            ["All", "1–3", "3–5", "5–10", "10–26", "26–60", "60–100", "100–200", "200–210"],
            [r.sum((1, 2, 3)), *r.sum((2, 3)).transpose(1, 0, 2)],
        )
        for j, x in enumerate(g)
    ],
)
html.append(
    """<h2>What is hidden by the inclusive average?</h2>
<p>Only the following diagnostic uses the observed pixel label. The first row evaluates the dedicated pixel-less model on its own class. The other rows use the single fit. The pooled shape is too narrow for the remaining pixel-less population. Use separate components when the analysis needs a response conditional on pixel hits or a posterior pixel probability.</p>"""
)
v = np.load(d / "muon200.test.npy").sum(0)[0]
rows = [
    [
        "Dedicated",
        "Zero",
        f"{v.sum():,}",
        pct(v[:3].sum(), v.sum()),
        pct(v[2:4].sum(), v.sum()),
        pct(v[1:5].sum(), v.sum()),
    ]
]
for i, a in enumerate(r[1].sum((0, 2))):
    rows.append(["Inclusive", ["Zero", "≥1"][i], *measures(a)[:4]])
table("Model|Pixel hits|Muons|Below median|Central 68%|Central 95%", rows)
a = r[1].sum((0, 2))
html.append(
    f"""<p>Pixel-less tracks represent {pct(a[0,0],a[:,0].sum())} of all muons, {pct(a[0,4],a[:,4].sum())} of the inclusive model’s 3σ tails and {pct(a[0,5],a[:,5].sum())} of tracks with |q−1| &gt; 10%. The ratio q is reconstructed over generated signed inverse momentum.</p>
<p>The one-component trial file is <code>{d}/inclusive200.npz</code>. Its two coefficient slots are identical for compatibility. Use <code>pix_only=True</code> to evaluate it once. It is unsuitable for pixel probability corrections. The two-component model is <code>muon200.npz</code>. These coverage checks do not validate scale and resolution templates or mass bias.</p></html>"""
)
(web / "pixels.html").write_text("\n".join(html))
print(a, r.sum((1, 2, 3)))
