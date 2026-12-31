"""Render the v9 MC-statistics audit with mass differences only."""

from pathlib import Path
from html import escape
import csv
import json
import sys

root = Path("/ceph/submit/data/user/d/david_w/WMassAnalysis/rabbit_results/261221_v9PointDebias")
out = Path(sys.argv[1])
out.mkdir(exist_ok=True, parents=True)
fits = {
    str(p.parent.relative_to(root)): json.loads(p.read_text()) for p in root.glob("*/*/summary.json")
}
validation = json.loads((root / "validation.json").read_text())
cell_changes = json.loads((root / "cell_check.json").read_text())
assert cell_changes == [277, 277]
cells = {p.parent.name: json.loads(p.read_text()) for p in root.glob("*/cell_audit.json")}
for pair, v in validation.items():
    assert not any(x for k, x in v.items() if k.startswith("h"))
    assert all(v["changed_other" + str(i)][1] == 0 for i in range(3))
for value in cells.values():
    assert abs(value["loss_difference"]) < 1e-5

# Never give a mass for a failed minimization.
failures = {p.parent.name:json.loads(p.read_text()) for p in root.glob("post-shared/*/failure.json")}
assert failures["off"]["last_loss"] < -1e6 and failures["off"]["failed_cholesky"]
assert failures["off_check"]["failed_cholesky"]
assert len(fits) == 37, f"Expected 37 accepted fits, found {len(fits)}"
guard_defs = {
    "off": [0, 0, 0],
    "min3": [3, 0, 0],
    "min30": [30, 0, 0],
    "standard": [30, 0.5, 0.1],
    "bound": [0, 0.5, 0.1],
}
for k, v in fits.items():
    assert v["cov"] == "valid" and -1e-7 <= v["edm"] < 1e-5, (k, v["edm"], v["cov"])
    if v["guard"] != "ordinary":
        assert v["protections"] == guard_defs[k.split("/")[1]], k
    assert v["weights"] == [1.0]


def delta(a, b):
    assert fits[a]["poi"] == fits[b]["poi"]
    return fits[a]["mass"] - fits[b]["mass"]


def diff(a, b, precision=3):
    return f"{delta(a,b):+.{precision}f}"


def pr(value):
    return f"{value:+.2f}"


def peak(k, label):
    pair = fits[k]["max"][label]
    return pr(pair[1]) if pair else "—"


def table(cols, rows):
    return (
        '<div class="scroll"><table><thead><tr>'
        + "".join(f"<th>{escape(c)}</th>" for c in cols)
        + "</tr></thead><tbody>"
        + "".join("<tr>" + "".join(f"<td>{escape(str(x))}</td>" for x in row) + "</tr>" for row in rows)
        + "</tbody></table></div>"
    )


def overview(case, label):
    x = case + "/standard"
    return [
        label,
        diff(case + "/off", x, 4),
        diff(case + "/min30", x, 4) if case + "/min30" in fits else "—",
        f'{fits[x]["sigma"]:.3f}',
        f'{fits[x]["impacts"]["resolutionCrctn"]:.3f}',
        peak(case + "/off", "resolution"),
        peak(x, "resolution"),
    ]


def comparison(tag, label):
    a, b = [tag + "_" + t + "/" for t in ("folded", "point")]
    return [label] + [
        diff(a + m, b + m, 4) if a + m in fits else "—"
        for m in ("ordinary", "off", "min30", "standard")
    ]


def controls(case, label):
    a, b = case + "/off", case + "/standard"
    if a == "post-shared/off":
        return [label, "Failed", "—", peak(b,"fake"), "—", peak(b,"resolution")]
    return [
        label,
        diff(a, b),
        peak(a, "fake"),
        peak(b, "fake"),
        peak(a, "resolution"),
        peak(b, "resolution"),
    ]


def cellrow(cs, label):
    r = cells[cs]["leaders"][0]
    return [
        label,
        r["process"],
        r["region"],
        f'{r["eta_lo"]:.1f}',
        r["pt_lo"],
        pr(r["charge"])[:2],
        f'{r["kstat"]:.2f}',
        f'{r["nll_increase_sharing_this_cell"]:.3f}',
        r["leading_terms"][0]["name"].replace(
            "Resolution_correction_smearing_variation", "resolution "
        ),
    ]


def ratio(tag, key, label):
    a, b = validation[tag][key]
    return [label, f"{a:.3f}", f"{b:.3f}", f"{a/b:.2f}×"]


def postrow(guard, label):
    k = "post/" + guard
    return [
        label,
        diff(k, "post/standard"),
        peak(k, "fake"),
        peak(k, "resolution"),
        peak(k, "scale"),
        f'{fits[k]["sigma"]:.3f}',
    ]


def lowrow(case, label):
    return [
        label,
        diff(case + "/off", "post/off"),
        diff(case + "/off", "post/standard"),
        peak(case + "/off", "resolution"),
    ]


# Every exported difference has an explicit reference on the same dataset.
def reference(k):
    case = k.split("/")[0]
    if case.startswith("post-") and case not in ("post-shared", "post-response", "post-other"):
        return "post/standard"
    if case.endswith("_folded"):
        case = case.replace("_folded", "_point")
    return case + "/standard"


with (out / "fit_checks.csv").open("w") as stream:
    writer = csv.writer(stream)
    writer.writerow(
        [
            "sample",
            "treatment",
            "reference",
            "delta_mass_MeV",
            "curvature_sigma_MeV",
            "global_resolution_MeV",
            "global_scale_MeV",
            "largest_constrained",
            "pull",
            "largest_resolution",
            "resolution_pull",
            "nonprompt_pull",
            "eff_iso_pull",
            "EDM",
            "covariance",
            "optimizer_status",
            "launcher_exit",
            "precondition_scope",
        ]
    )
    for k, v in sorted(fits.items()):
        ref = reference(k)
        writer.writerow(
            [
                *k.split("/"),
                ref,
                round(delta(k, ref), 6),
                round(v["sigma"], 6),
                round(v["impacts"]["resolutionCrctn"], 6),
                round(v["impacts"]["scaleCrctn"], 6),
                *v["max"]["all"],
                *v["max"]["resolution"],
                peak(k, "fake"),
                peak(k, "iso"),
                v["edm"],
                v["cov"],
                v["status"],
                v.get("launcher_status", 0),
                v.get("scope"),
            ]
        )

css = """
*{box-sizing:border-box}body{margin:0;color:#18283c;background:#f4f7fa;font:16px/1.55 system-ui,sans-serif}
main{max-width:1110px;margin:0 auto;padding:28px 4vw 65px;background:white}
h1{font-size:clamp(1.8rem,4vw,2.7rem);line-height:1.15;letter-spacing:-.03em;margin:12px 0 18px}
h2{margin-top:1.8em;font-size:1.36rem;line-height:1.25} .flag{color:#00655e;font-size:.84rem;font-weight:700;letter-spacing:.08em}
.lead{padding:15px 19px;border-left:4px solid #08796c;background:#eef8f5}
p{max-width:93ch} .scroll{overflow-x:auto;margin:14px 0 21px} table{font-size:.9rem;line-height:1.35;text-align:right;width:100%;border-collapse:collapse;font-variant-numeric:tabular-nums}
thead{background:#183955;color:white}th,td{padding:10px;vertical-align:middle} th{font-weight:550}
td:first-child,th:first-child{text-align:left}td:first-child{min-width:145px}tr{border-bottom:1px solid #dde4ec}
tbody tr:nth-child(even){background:#f3f6f9}tbody tr:hover{background:#e4f3ef}
a{color:#076092} .small{font-size:.9rem;color:#374e65}code{overflow-wrap:anywhere}
@media print{body{background:white}main{padding:0}.scroll{overflow:visible}table{font-size:8pt}h2,thead{break-after:avoid}table{break-inside:avoid}}
"""
html = f"""<!doctype html><html lang="en"><meta charset="utf-8">
<meta name="viewport" content="width=device-width,initial-scale=1">
<title>v9 response weights and two-fold MC debiasing</title><style>{css}</style>
<main><div class="flag">CMS W MASS STUDIES &nbsp; / &nbsp; 21 DEC 2026 &nbsp; / &nbsp; NANOAOD v9</div>
<h1>Do point weights still need MC-statistics protections?</h1>
<p class="lead"><b>Keep the protections for the simultaneous W fit.</b>
After removing the efficiency parameters, the post-veto point-weight fit moves by
<b>{diff('post/off','post/standard')} MeV</b> when the fit-time protections are removed.
The effective-count cut alone leaves {diff('post/min30','post/standard')} MeV.
On matched W events, folding reduces the sensitivity from {diff("gen_point/off","gen_point/standard")} to {diff("gen_folded/off","gen_folded/standard")} MeV.
Z dileptons are much less sensitive.</p>
<p><b>Practical choice.</b> Point weights with the full protections are viable for the W fit. Retain folding for W cross-checks because it reduces sensitivity to the low-count exclusion. In Z dileptons the point weights suffice for the debiasing test. A single MC partition cannot establish a bias, a preferred central mass or uncertainty coverage.
<a href="fit_checks.csv">Download the fit checks</a>.</p>
<h2>Change from removing the fit-time protections</h2>
<p>Each row uses its own protected fit as the reference. “Cut only” means an effective-count threshold of 30. A positive difference means a larger fitted mass. All muon-efficiency parameters are removed here. Mass shifts, curvature uncertainties and global resolution impacts are in MeV. The last two columns give the signed largest resolution pull in units of the prior width.</p>
{table(["Input","Off − protected","Cut only − protected","Protected σ","Resolution impact","Pull off","Pull protected"],[overview(c,l) for c,l in [
("post","W post-veto · point"),("gen_point","W matched · point"),("gen_folded","W matched · folded"),
("clean_point","W reduced backgrounds · point"),("clean_folded","W reduced backgrounds · folded"),
("z_point","Z dilepton · point"),("z_folded","Z dilepton · folded")]])}
<h2>Folding minus point weights</h2>
<p>Every pair has exactly equal observed data, nominal yields, nominal folds, sums of weights and squared weights, nuisance names and constraints. The full and split response coefficients outside the scale, closure and resolution groups match exactly. The ordinary fits have MC statistical nuisance parameters and no jackknife correction.</p>
{table(["Matched sample","Ordinary","Off","Cut only","Protected"],[comparison("gen","W · generalized folding"),comparison("clean","W · earlier pT folding"),comparison("z","Z · generalized folding")])}
<p>In the matched W study, the folded-minus-point mass difference changes from {diff("gen_folded/ordinary","gen_point/ordinary")} MeV before debiasing to {diff("gen_folded/standard","gen_point/standard")} MeV with protected debiasing. Repeated independent partitions or a closure test with a known mass would help determine the residual bias of each method.</p>
<p class="small">The matched W inputs use the 13 December production before the low-mass background refresh. The earlier W control excludes quarkonia and DY below 10 GeV and uses the earlier pT folding. The post-veto study combines the December 13 selection with refreshed low-mass DY and Υ. A matching folded tensor for that refresh was unavailable. Z uses the dilepton mass and |η| analysis, without an ABCD model.</p>
<h2>Separating the three protections on the refreshed W sample</h2>
{table(["Treatment","ΔmW vs protected","Nonprompt pull","Resolution pull","Scale pull","σ (MeV)"],[postrow(g,l) for g,l in [("ordinary","Ordinary likelihood"),("off","All three off"),("min3","Effective count ≥ 3"),("min30","Effective count ≥ 30"),("bound","Taper and deviation limit"),("standard","All three on")]])}
<p>With the efficiency parameters removed, the nonprompt systematic <code>FakeParam0var0</code> already pulls by {peak("post/ordinary","fake")}σ before debiasing. This is a constrained nuisance, separate from the 1,920 free ABCD coefficients. A fit without efficiency uncertainties is a stress test.</p>
"""
html += f"""
<h2>Which split variations matter?</h2>
<p>For the first three rows, the same efficiency parameters are removed. All four input tensors keep the nominal MC split. Each pull column reports the signed largest pull in its group. Sharing means giving both halves the full-sample log response for those coefficients while retaining the underlying nuisance and its prior. Each difference compares two guard settings within the same model.</p>
{table(["Post-veto point weights","Off − protected (MeV)","Nonprompt off","Nonprompt protected","Resolution off","Resolution protected"],[controls(c,l) for c,l in [
("post","All remaining variations split"),("post-response","Only 289 response variations split"),("post-other","289 response variations shared"),("post-shared","Efficiencies retained and shared")]])}
<p>The 289 variations comprise 144 scale, 73 closure and 72 resolution terms. The refits are nonlinear and their shifts need not add. Sharing the efficiency terms in the last row models elimination of their independent half-template noise. Other sources of efficiency mismodelling can remain.</p>
<p><b>Failure with shared efficiency responses.</b> Both unprotected runs hit the 150-iteration limit and failed Cholesky factorization. With the full preconditioner, the objective fell to {failures["off"]["last_loss"]:,.0f} and resolution mode 0 reached {failures["off"]["pulls"]["Resolution_correction_smearing_variation0"]:+.1f}σ. With the same preconditioning as the protected run, the last pulls included {failures["off_check"]["pulls"]["Resolution_correction_smearing_variation0"]:+.2f}σ in resolution mode 0 and {max(failures["off_check"]["pulls"].values()):+.2f}σ in a low-mass DY scale variation. The runaway values depend on the minimization path and have no interpretation as measurements.</p>
<p>With the count cut alone, <code>effStat_iso_eta47pt5qall</code> goes from +12.24σ in the <a href="../261216_lowMassVetoFits/checks/report.html">original fit</a> to +0.34σ with the efficiency response shared. The largest remaining isolation-statistical pull is {peak('post-shared/min30','iso')}σ. The mass difference from the protected shared-efficiency fit is {diff('post-shared/min30','post-shared/standard')} MeV.</p>
<h2>A sparse Z background in the W sidebands</h2>
<p>At the unprotected minima I replayed the two-fold objective, then replaced the split variation coefficients for just one process in one bin by their full-sample values. The nominal split and parameters stayed fixed. Each row shows the largest increase in negative log likelihood (NLL) from this change. A large increase identifies a strong preference of the unprotected objective for a fluctuating split. These diagnostics are local to each minimum.</p>
{table(["W sample","Process","Region","η low","pT low (GeV)","Charge","Effective MC","ΔNLL","Leading coefficient"],[cellrow(c,l) for c,l in [
("post","Post-veto point"),("gen_point","Matched point"),("gen_folded","Matched folded"),("pre","Pre-veto point")]])}
<p>The two point fits with the veto select the same positive-muon Ax bin with η from 0.2 to 0.3 and pT from 50 to 51 GeV. The post-veto Z component has 6.68 effective events. Both halves exceed the writer threshold of three. At the unprotected minimum, the two rescaled Z yields are 277.24 and 0.43 versus the full prediction of 66.84. The numbers are fitted contributions to this bin, with all other processes omitted.</p>
<p>I refitted after sharing selected coefficients with all three fit-time protections off. In the single-bin test, 277 of the 289 coefficients changed in each half. I verified all other coefficients, nominal halves and full templates were identical. The bin was selected after inspecting these data.</p>
{table(["Shared across halves","ΔmW vs off","ΔmW vs protected","Largest resolution pull"],[lowrow(c,l) for c,l in [
("post-cell","289 response terms in that Z bin alone"),("post-res0low","Resolution mode 0 in cells below 30"),("post-reslow","289 response terms in cells below 30")]])}
<h2>Earlier pre-veto stress test</h2>
<p>This independent check uses the 9 December point-weight production, with no efficiency nuisances, quarkonia or DY below 10 GeV. The pixel treatment also differs. Compare only rows of this table with one another.</p>
{table(["Treatment","ΔmW vs protected","Largest constrained pull","Nuisance","Largest resolution pull"],[[l,diff("pre/"+g,"pre/standard"),peak("pre/"+g,"all"),fits["pre/"+g]["max"]["all"][0],peak("pre/"+g,"resolution")] for g,l in [("off","All three off"),("min30","Count cut only"),("standard","Protected")]])}
<p>A small EDM and a positive-definite local covariance can coexist with extreme pulls. The two most influential cells in the unprotected fit are Z backgrounds in region C, with effective counts of 10.91 and 37.05. Their leading fold-exponent differences come from resolution variations. The second passes the count threshold of 30.</p>
<h2>MC noise of the signal response</h2>
<p>For each variation, take the norm of half the difference of the two fold log responses and divide by the norm of the full log response. The squared norms are weighted by the nominal yield of W signal in W fits and Z signal in Z fits. Rows give medians over 72 resolution or 144 scale variations. This diagnostic does not include backgrounds.</p>
{table(["Signal and variation","Point","Folded","Point / folded"],[ratio(*r) for r in [
("gen","resolutionCrctn_all","W resolution · all six regions"),("gen","resolutionCrctn_sr","W resolution · signal region D"),
("gen","resolutionCrctn_sb","W resolution · five sidebands"),("gen","scaleCrctn_all","W scale · all six regions"),
("z","resolutionCrctn_all","Z resolution"),("z","scaleCrctn_all","Z scale")]])}
<h2>Methods and checks</h2>
<ul>
<li>Response folding integrates the muon response during template production. Splitting MC in two estimates the statistical bias of the templates. These are independent operations.</li>
<li>The protected setting removes (bin, process) templates with effective count (Σw)²/Σw² below 30 from the split, shares coefficients for fold-deviation norms above 0.1, and tapers the remaining exponent differences with κ = 0.5. The cut alone changes the nominal and varied splits in those cells. The refreshed W fit excludes 28,302 cells with 0.0474% of the yield and shares 44 additional cells.</li>
<li>“Off” sets the three fit-time values to zero. The input writer already shares a variation for poorly populated halves below three effective events. The subtracted half-sample losses can dominate the jackknife objective for large split log responses. The taper bounds the exponent difference, while the count cut alone cannot guarantee this.</li>
<li>The W fit uses 18,432 bins and SmoothExtendedABCDIsoMT with cubic polynomials. Z uses 350 bins in the dilepton analysis. Except for the shared-efficiency control, the muon_eff_all group was removed from the tensors and parameter lists before fitting, including 3,688 terms in the refreshed W case, 3,658 in the earlier W pairs and 3,127 in Z. Central scale factors remain applied.</li>
<li>Rabbit first minimizes the ordinary likelihood. Spectral preconditioning was used for W with the parameter selections recorded in the CSV. All {len(fits)} retained fits have finite symmetric covariance with a matching diagonal and successful Cholesky factorization. The largest |EDM| is {max(abs(v["edm"]) for v in fits.values()):.3g}. The four objective replays reproduce the logged values within 10⁻⁵. The CSV records optimizer stops at numerical precision. A launcher edit caused {sum(v.get("launcher_status",0)==127 for v in fits.values())} jobs to return code 127 after Rabbit wrote the results. Fit outputs were checked independently.</li>
<li>Curvature errors and global impacts serve as diagnostics. They do not include the sandwich correction for the noisy estimating equation. These December 9–16 v9 templates predate the C³ tail transition in <a href="https://github.com/WMass/WRemnants/pull/797">PR 797</a>.</li>
</ul>
<p class="small">Fit environment WRemnants 464905d6 and Rabbit c4a2b2e8. Study scripts in <code>scripts/studies/v9_point_debias</code>. All absolute fitted mass values remain private.</p>
</main></html>"""
(out / "report.html").write_text(html)
