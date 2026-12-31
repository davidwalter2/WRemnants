"""Analysis note and numerical summary for the mW fake closure plots."""

from html import escape

S, E = "simple", "extended1D"
DX = "dxy_500_1000_1500"
NOTE = "https://cms-alcm.web.cern.ch/notes/CMS-AN-2020-012/AN2020_012_v11.pdf"


def table(headers, rows):
    head = "".join(f"<th>{h}</th>" for h in headers)
    lines = "".join(
        "<tr>" + "".join(f"<td>{x}</td>" for x in line) + "</tr>" for line in rows
    )
    return f'<div class="scroll"><table><thead><tr>{head}</tr></thead><tbody>{lines}</tbody></table></div>'


def point(r, precision=4):
    return f'{r["K"]:.{precision}f} ± {r["err"]:.{precision}f}'


def offset(r, scale=1):
    k = r["K"]
    return f'{100*(scale/k-1):+.1f} ± {100*scale*r["err"]/k**2:.1f}%'


def figure(name, caption):
    return f"""<figure><a href="{name}.pdf"><img src="{name}.png" alt="{escape(caption)}"></a>
    <figcaption>{caption} <a href="{name}.pdf">PDF</a> · <a href="{name}.log">Log</a></figcaption></figure>"""


def write_report(out, meta, get, project, smoothed, shifts, sources):
    before = []
    for stage, label in [
        ("raw", "Inclusive, as in the note"),
        ("pairOnly", "Remove DY-like and quarkonium pairs only"),
        ("promptVeto", "Standard prompt veto only"),
        ("clean", "Prompt veto plus pair removal"),
        ("current", "Current selection, before pair removal"),
        ("final", "Current selection, after pair removal"),
    ]:
        s, e = [get("mt", m, 24, stage) for m in (S, E)]
        before.append([label, f'{s["D"]:,}', point(s), point(e)])
    mt_table = table(["Selection", "Truth D", "K simple", "K extended 1D"], before)
    deltas = [
        next(
            x
            for x in shifts
            if x["before"] == "current"
            and x["after"] == "final"
            and x["axis"] == "mt"
            and x["neta"] == 24
            and x["method"] == m
        )
        for m in (S, E)
    ]
    delta = [f'{x["delta_K"]:+.5f} ± {x["sd"]:.5f}' for x in deltas]
    simple, ext = [get("mt", m, 24) for m in (S, E)]
    smooth = next(r for r in smoothed if r["stage"] == "final" and r["method"] == E)
    corrected = [offset(r, 0.85) for r in project("mt", E, 24, "pt")]

    def mc(source, reco=True):
        return next(
            r["D"] for r in sources if r["source"] == source and r["reco_veto"] == reco
        )

    summary = []
    for axis, label in [
        ("mt", "Isolation × m<sub>T</sub>"),
        (DX, "Isolation × |d<sub>xy</sub>|"),
    ]:
        for m, method in [(S, "simple"), (E, "extended 1D")]:
            r = get(axis, m)
            summary.append(
                [
                    f"{label}, {method}",
                    point(r, 3),
                    offset(r),
                    f'{r["dev_shape"]:.1f} / {r["dof_shape"]}',
                    f'{r["p_shape"]:.2g}',
                ]
            )
    match = table(["Method", "K", "Raw bias", "Shape G² / ndf", "p"], summary)
    eta_rows = []
    for axis, m, label, scale in [
        (DX, S, "Simple d<sub>xy</sub>", 1),
        (DX, E, "Extended d<sub>xy</sub>", 1),
        ("mt", E, "Extended m<sub>T</sub> × 0.85", 0.85),
    ]:
        eta_rows.append(
            [label, *[offset(r, scale) for r in project(axis, m, 2, "eta")]]
        )
    eta_table = table(
        ["Prediction bias", "|η| &lt; 1.2", "1.2 ≤ |η| &lt; 2.4"], eta_rows
    )
    source_table = table(
        ["Generator tag in D", "Before reco veto", "After reco veto"],
        [
            (tag, f"{mc(tag,False):,}", f"{mc(tag):,}")
            for tag in [
                "DY-like",
                "DY-like surviving prompt veto",
                "J/psi",
                "psi(2S)",
                "Upsilon(1S)",
                "Upsilon(2S)",
                "Upsilon(3S)",
                "onia union",
                "onia with b ancestor",
                "all excluded after prompt veto",
            ]
        ],
    )
    scan = table(
        ["Target / split / outer edge (cm)", "K simple", "K extended 1D"],
        [
            (label, point(get(name, S), 3), point(get(name, E), 3))
            for label, name in [
                ("0.05 / 0.10 / 0.15, beam spot", DX),
                ("0.05 / 0.075 / 0.15, beam spot", "dxy_500_750_1500"),
                ("0.05 / 0.10 / 0.15, primary vertex", "pv_500_1000_1500"),
                ("0.01 / 0.02 / 0.03, beam spot", "dxy_100_200_300"),
            ]
        ],
    )
    downloads = " · ".join(
        f'<a href="{file}">{label}</a>'
        for file, label in [
            ("closure.csv", "Closure and tests"),
            ("paired.csv", "Paired shifts"),
            ("cells.csv", "Bin counts"),
            ("projections.csv", "Projections"),
            ("sources.csv", "Source counts"),
            ("smoothed.csv", "Smoothed estimates"),
            ("provenance.json", "Provenance"),
        ]
    )
    text = f"""<!doctype html><html lang="en"><meta charset="utf-8">
<meta name="viewport" content="width=device-width,initial-scale=1">
<title>QCD closure in the W mass selection</title>
<style>
*{{box-sizing:border-box}}body{{margin:auto;max-width:1120px;padding:32px 4%;font:17px/1.5 system-ui,sans-serif;color:#182b3a}}
a{{color:#105f94}}h1,h2{{letter-spacing:-.025em;line-height:1.18}}h1{{font-size:clamp(30px,4vw,48px);margin:.35em 0}}
h2{{margin:1.35em 0 .5em;border-top:1px solid #c7d4de;padding-top:1em}}.lead{{font-size:1.13rem}}
.kicker,th{{color:#26516a}}.kicker{{font-size:.83rem;font-weight:700;letter-spacing:.07em}}
.scroll{{overflow:auto;margin:1em 0}}table{{border-collapse:collapse;width:100%;font-size:.94rem;font-variant-numeric:tabular-nums}}
th,td{{text-align:right;padding:.52em .8em;white-space:nowrap;border-bottom:1px solid #d6e0e7}}
th{{background:#eaf1f6}}td:first-child,th:first-child{{text-align:left;white-space:normal;min-width:12em}}
figure{{margin:10px 0}}img{{max-width:100%;display:block;margin:auto}}figcaption,.notes{{color:#40586a;font-size:.93rem}}
.grid{{display:grid;grid-template-columns:repeat(auto-fit,minmax(min(375px,100%),1fr));gap:24px}}summary{{cursor:pointer;font-weight:650}}
details{{padding:.85em 0;border-top:1px solid #c7d4de}}.box{{background:#f1f7f9;border-left:4px solid #278187;padding:14px 20px}}
code{{overflow-wrap:anywhere;font-size:.9em}}sub{{line-height:0}}</style>
<main>
<div class="kicker">CMS SIMULATION &nbsp; / &nbsp; 2016 POSTVFP &nbsp; / &nbsp; 21 DEC 2026</div>
<h1>QCD closure in the W mass selection</h1>
<p class="lead">Removing low-mass DY-like pairs and all five quarkonia leaves the extended m<sub>T</sub> correction almost unchanged.
The simple d<sub>xy</sub> prediction gets the total yield right because large errors at central and forward η cancel.</p>
<p class="box"><strong>Keep isolation × m<sub>T</sub> with the extended 1D correction for now.</strong>
The factor 0.85 leaves a {offset(ext,.85)} total bias in the binned check and {offset(smooth,.85)} with full smoothing.
A p<sub>T</sub> trend remains. Switching to d<sub>xy</sub> would introduce a strong η dependence and a much smaller control sample.</p>
<p><b>K = truth / unscaled prediction</b> is the factor needed for closure. K below one means overprediction.
Bias is (prediction / truth − 1) × 100%, including a scale only where indicated. Errors are statistical, for unit-weight QCD MC.</p>
<h2>How much did the exclusions change m<sub>T</sub> closure?</h2>
<p>The inclusive rerun reproduces the rounded 0.82 and 0.85 of <a href="{NOTE}#page=142">AN 2020/012 v11, §6.4.2 and Fig. 103</a>.
These are sums of bin-by-bin predictions in 24 bins of |η| and five p<sub>T</sub> bins with both charges combined.</p>
{mt_table}
<p>The first four rows omit the reconstructed low-mass dimuon veto. The last two include it and the standard prompt-muon veto.
With both held fixed, excluding the overlaps changes K by <b>{delta[0]}</b> for simple ABCD and <b>{delta[1]}</b> for extended 1D.
The paired errors account for shared events. Raw predictions are high by {offset(simple)} and {offset(ext)} respectively.</p>
<div class="grid">
{figure("mt_before_after","Inclusive and cleaned samples correspond to the first and last rows. The dashed line marks 0.85.")}
{figure("corrected_pt","The two curves differ only by the extra generator exclusions. The correction fixes most of the total bias.")}
</div>
<p>After multiplying the extended estimate by 0.85, the binned bias goes from <b>{corrected[0]}</b> at 26–28 GeV
to <b>{corrected[-1]}</b> at 40–56 GeV. The 120-cell shape test with a floating normalization gives
G² = {ext["dev_shape"]:.1f} for 119 degrees of freedom (p = {ext["p_shape"]:.2f}).
Allowing one normalization per p<sub>T</sub> bin improves G² by {ext["dev_pt"]:.1f} for four extra parameters
(p = {ext["p_pt"]:.2g}). This more focused check detects a coherent trend.</p>
<p>With the framework’s full cubic Chebyshev smoothing in 48 signed η × 30 p<sub>T</sub> × 2 charge bins,
K for extended 1D is <b>{point(smooth)}</b>. The uncertainty comes from 500 Poisson resamples with refitting.
The smoother assigns zero weight to {smooth["zero_control_cells"]} empty input cells out of 14,400. This check uses the fine binning and smoothing together.</p>
<h2>Does d<sub>xy</sub> improve the prediction?</h2>
<p>The two constructions target the very same {ext["D"]:,} isolated muons with m<sub>T</sub> ≥ 40 GeV and
|d<sub>xy</sub><sup>BS</sup>| &lt; 0.05 cm. All d<sub>xy</sub> sidebands retain high m<sub>T</sub>. The comparison below uses
two |η| intervals split at 1.2 and the same five p<sub>T</sub> bins for both methods.</p>
{match}
{eta_table}
<p>Simple d<sub>xy</sub> fails the shape test even after fitting a common scale. Extended d<sub>xy</sub> has less power
to resolve a failure. It uses only {get(DX,E)["Bx"]:,} isolated and {get(DX,E)["Ax"]:,} nonisolated muons in its far control region.
A targeted test allowing separate central and forward scales improves its G² by {get(DX,E)["dev_eta"]:.1f} for one extra parameter
(p = {get(DX,E)["p_eta"]:.3f}). These shape tests are exploratory and correlated.</p>
<div class="grid">
{figure("sidebands_eta","Three equal |η| bins resolve the cancellation. Both methods use the same 15 cells.")}
{figure("sidebands_pt","Five pT bins with two |η| bins. Integrating over η hides the largest dxy discrepancies.")}
</div>
<div class="grid">
{figure("dxy_central_forward","Filled markers show central muons. Open markers show forward muons in the same pT bins.")}
<div><h3>Where the cancellation comes from</h3><p>For simple d<sub>xy</sub> ABCD, central muons have a smaller isolated-to-nonisolated ratio in the displaced control sample than in the target. Forward muons show the opposite pattern.</p>
<p>With the current selection before the extra generator exclusions, the d<sub>xy</sub> totals give K = {point(get(DX,S,2,"current"),3)} for simple and {point(get(DX,E,2,"current"),3)} for extended 1D. The exclusions barely change those values.</p></div></div>
<h2>Sideband sensitivity</h2>
<div class="grid"><div>{figure("dxy_boundaries","The shaded column uses the nominal 0.5–1.0 and 1.0–1.5 mm sidebands. Points share events.")}</div>
<div><p>With the outer limit fixed, moving the split changes only extended 1D. The extended result is statistically imprecise and sensitive to this choice.
The primary-vertex check uses the same skim with the companion veto still defined relative to the beam spot.
The last row tightens the target to 0.01 cm, so it changes the signal region.</p>
<p>Fine binning makes ratios of small counts unstable. At 24 |η| bins at least one far isolated cell is empty, so extended d<sub>xy</sub>
is undefined. Simple d<sub>xy</sub> gives K = {point(get(DX,S,24),3)} there.
The leading finite-count correction shifts this to {get(DX,S,24)["finiteK"]:.3f}. With two |η| bins it shifts simple K to
{get(DX,S)["finiteK"]:.3f} and extended K to {get(DX,E)["finiteK"]:.3f}.</p></div></div>
{scan}
<h2>What was removed?</h2>
<p>After the reco veto the standard prompt match already rejects {mc("DY-like")-mc("DY-like surviving prompt veto"):,} of {mc("DY-like"):,} tagged DY-like events in D.
The extra exclusions remove {mc("all excluded after prompt veto"):,} events, mostly J/ψ.
Individual tags may overlap. The union after the prompt veto sets the actual change.</p>
{source_table}
<p>The main test removes quarkonia of all origins, including those from b hadrons. Keeping pairs with an identified b-hadron ancestor
gives K = {point(get("mt",S,24,"keepB"))} and {point(get("mt",E,24,"keepB"))}. This distinction matters if separate MC covers only prompt production.
Requiring a tagged daughter within ΔR &lt; 0.3 of the selected muon gives {get("mt",E,24,"legDR")["K"]:.4f} for extended 1D.</p>
<details><summary>Selection, matching and statistical definitions</summary>
<p>{meta["events"]:,} events from {meta["nfiles"]:,} files of <code>{meta["sample"]}</code> were processed with weight one,
without pileup, trigger, identification or generator weights. Standard 2016 postVFP single-muon HLT and matching,
global medium-ID muon, standalone cuts, additional-muon and electron vetoes, MET filters, nominal resolution smearing
and XY-corrected DeepMETPVRobust are used. No fractional CVH veto leakage is added.
The 15 GeV veto on other muons keeps its 0.05 cm cut when admitting displaced candidates. Nominal candidates have priority.
The current reco veto rejects loose opposite-sign companions with p<sub>T</sub> &gt; 3 GeV, |η| &lt; 2.4,
|Δz| &lt; 0.2 cm, ΔR &lt; 1 and mass below 12 GeV. The prompt-only row reproduces all six unweighted region counts
in the archived 260811_qcdClosure input.</p>
<p>Standard QCD prompt matching rejects a status-1 prompt or direct prompt-τ daughter muon within ΔR &lt; 0.3.
The additional event veto tests opposite-sign stable muons with a common parent after skipping muon copies.
The five onium PDG IDs are 443, 100443, 553, 100553 and 200553. The DY proxy requires a pair mass below 50 GeV
and a photon or Z parent, or two prompt daughters of a shared quark or gluon where the shower photon was pruned.
The latter accounts for the DY-like tags here. This proxy identifies overlap within Pythia QCD. It cannot determine the DY cross section.</p>
<p>Muon p<sub>T</sub> edges are 26, 28, 30, 33, 40 and 56 GeV. Isolation passes for vertex-agnostic relative PF isolation in ΔR = 0.4 below 0.15.
The isolated and nonisolated counts are (B<sub>x</sub>, A<sub>x</sub>) in the far band, (B, A) in the near band and (D, C) in the target band.
The far and near m<sub>T</sub> bands are 0–20 and 20–40 GeV, with |d<sub>xy</sub><sup>BS</sup>| &lt; 0.05 cm.
For d<sub>xy</sub> their order reverses, with 0.10–0.15 cm far and 0.05–0.10 cm near.
Per cell, simple P = C(B + B<sub>x</sub>)/(A + A<sub>x</sub>) and extended P = C(B/A)² A<sub>x</sub>/B<sub>x</sub>.
Sum P and D separately before dividing. Only the explicitly labelled m<sub>T</sub> predictions use the 0.85 factor.</p>
<p>Statistical errors use independent Poisson counts and first-order propagation. Before/after differences retain covariance.
The shape statistic G² is the Poisson likelihood-ratio deviance against the saturated model with one common K profiled.
The p-values use the asymptotic χ² approximation. The fitted common K and the ratio of totals can differ if the shapes disagree.
For the finite-count diagnostic, the simple denominator gains one. In extended 1D, B² is replaced by B(B−1) and
A²B<sub>x</sub> by (A+1)(A+2)(B<sub>x</sub>+1). The main numbers use the unmodified framework selectors.</p></details>
<h2>Numerical results</h2><p>{downloads}</p>
<p class="notes">CSV axis tags encode the target cut, split and outer edge in μm. The <code>current</code> and <code>final</code> rows are the before and after pair-removal comparison.
Sources are under <code>scripts/studies/qcd_abcd/</code> in WRemnants with <code>scripts/plotting/fakes/closure.py --qcdStudy</code>.
This study tests QCD MC closure only. A data control-region test with prompt subtraction and displaced-muon efficiency checks
would be needed before adopting a new background model.</p></main></html>"""
    (out / "report.html").write_text(text)
    (out / "00_README.txt").write_text(
        "QCD MC closure for mW, 2016 postVFP, unweighted. Open report.html for the selections, comparisons and tables.\n"
        "K = truth / unscaled prediction. The nominal dxy test uses the same signal region as mT.\n"
    )
