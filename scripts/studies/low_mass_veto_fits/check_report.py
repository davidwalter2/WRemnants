"""Build a public diagnostic report using fit differences, with no absolute W masses."""
import argparse
import csv
import hashlib
import json
import re
import shutil
from pathlib import Path

from wums import output_tools
from report import table, write_csv
from snapshots import inspect

POI = "massShiftW100MeV"
CONTROLS = {
    "noFake": "Direct DY only",
    "noZ": "Nonprompt response only",
    "weakMask": "Omit residuals below 1σ",
}


def read(path):
    return json.loads(path.read_text())


def render(base):
    check = base / "checks"
    fits = read(check / "refits.json")
    reference = {r["fit"]: r for r in fits if r["test"] == "off"}
    controls = {(r["fit"], r["test"]): r for r in fits if r["test"] in CONTROLS}
    assert {"pre_sr_debiased", "post_sr_debiased", "pre_abcd_debiased"} == set(reference)
    k30 = {r["fit"]: r for r in fits if r["test"] == "min30"}
    assert {"pre_abcd_debiased", "post_abcd_debiased"} == set(k30)
    with (base / "plots/comparison.csv").open() as f:
        comparison = next(row for row in csv.DictReader(f)
                          if row["region"] == "abcd" and row["treatment"] == "debiased")
    paired = float(comparison["delta_mW_MeV"])
    suspect = k30["post_abcd_debiased"]
    assert abs(suspect["max_signed_pull"]) > 10
    assert all(r["covariance"] == "valid" for r in fits)
    post = read(check / "probe/post_v2.json")
    point = post["unprotected"]
    assert abs(point["loss_minus_replay"]) < 2e-9
    threshold = read(check / "probe/post_min30.json")["min30"]
    assert abs(threshold["loss_minus_replay"]) < 2e-9
    assert suspect["max_pull_name"] == threshold["largest_constrained"]
    candidate = threshold["largest_nll_increases"][0]
    assert candidate["process"] == "W" and candidate["bin"] == 18431
    assert candidate["deviation"] and not candidate["min30"]
    failed = inspect(base, check / "fits/off/post_abcd_debiased/fitresults_snapshot.hdf5")
    log = (check / "logs/off_7.log").read_text()
    assert "Non-positive Hessian" in log and "150 iterations recorded" in log
    last_loss = float(re.findall(r"Iteration [0-9]+: loss ([-.0-9e+]+)", log)[-1])
    assert last_loss < 0 and abs(failed["pull"]) > 20
    replay = read(check / "replay/summary.json")
    tensor = read(check / "tensor/dy_tensor.json")
    bad = replay["fine"]["bad_cells"][0]
    assert replay["max_abs_logk_difference_production"] < 1e-8
    assert replay["max_abs_logk_change_common_mask"] == 0
    assert all(replay[k]["union_and_below_one_sigma"] == 9 for k in ("fine", "inclusive"))
    assert all(replay[k]["union_bad_cells"] == 1 for k in ("fine", "inclusive"))
    assert all(replay[k]["mask_changes"] == 0 for k in ("fine", "inclusive"))
    denom = tensor["sr_group_MeV"]
    leading = tensor["highest_impacts"][:2]
    frac = sum(r["sr_MeV"]**2 for r in leading)/denom**2
    assert abs(denom - controls["post_sr_inflated", "noFake"]["reference_DY_MeV"]) < 1e-6
    rows = []
    for tag in ("pre_sr_debiased", "post_sr_debiased", "pre_abcd_debiased"):
        r = reference[tag]
        sample, region, _ = r["fit"].split("_")
        caption = "Pre-veto" if sample == "pre" else "Post-veto"
        rows.append([caption, region.upper(), "Off",
                     f'{r["delta_mW_MeV"]:+.5f}', f'{r["reference_sigma_MeV"]:.4f}',
                     f'{r["sigma_MeV"]:.4f}', f'{abs(r["max_signed_pull"]):.2f}σ', f'{r["EDM"]:.2e}'])
    rows.append(["Post-veto", "ABCD", "Off", "Runaway", "—", "—", f'{abs(failed["pull"]):.2f}σ', "—"])
    for sample, caption in [("pre", "Pre-veto"), ("post", "Post-veto")]:
        r = k30[f"{sample}_abcd_debiased"]
        rows.append([caption, "ABCD", "Min 30 only", f'{r["delta_mW_MeV"]:+.5f}',
                     f'{r["reference_sigma_MeV"]:.4f}', f'{r["sigma_MeV"]:.4f}',
                     f'{abs(r["max_signed_pull"]):.2f}σ', f'{r["EDM"]:.2e}'])
    guard_table = table(["Selection", "Fit", "Test", "Δm<sub>W</sub>", "σ original",
                         "σ test", "Max |pull|", "EDM"], rows)
    cells = []
    for label, snapshot, count in [("Off", point, 4), ("Min 30 only", threshold, 2)]:
        for r in snapshot["largest_nll_increases"][:count]:
            assert r["region"] == "C"
            cells.append([label, r["process"], f'{r["eta_lo"]:.1f} to {r["eta_lo"]+0.1:.1f}',
                          f'{r["pt_lo"]}–{r["pt_lo"]+1}', f'{r["charge"]:+d}', f'{r["kstat"]:.2f}',
                          f'{r["half_prediction"][0]:,.1f}', f'{r["half_prediction"][1]:,.1f}',
                          f'{r["nll_increase_sharing_this_cell"]:.2f}'])
    bins = table(["Test", "Process", "η", "p<sub>T</sub> (GeV)", "Charge",
                  "Effective MC", "Half 1", "Half 2", "Δ loss"], cells)
    rows = []
    changes = []
    for kind, label, suffix in [("inflated", "Inflated", ""), ("debiased", "Debiased", "_debiased")]:
        key = f"post_sr_{kind}"
        c = controls[key, "noFake"]
        weak = controls[key, "weakMask"]
        changes.append(weak["DY_MeV"] - weak["reference_DY_MeV"])
        rows.append([label, "Full SR", f'{c["reference_DY_MeV"]:.5f}', "0", f'{c["reference_sigma_MeV"]:.4f}',
                     '<a href="../report.html">Original report</a>'])
        for variant, title in CONTROLS.items():
            r = controls[key, variant]
            stem = f"pulls_and_global_impacts_{POI}_{variant}{suffix}"
            links = ' · '.join(f'<a href="{stem}.{ext}">{ext.upper()}</a>' for ext in ("pdf","png","log"))
            rows.append([label, title, f'{r["DY_MeV"]:.5f}', f'{r["delta_mW_MeV"]:+.5f}',
                         f'{r["sigma_MeV"]:.4f}', links])
    refits = table(["MC stat", "Low-mass DY scale response", "DY impact", "Δm<sub>W</sub>", "σ fit", "Plots"], rows)
    rows = []
    for r in leading:
        lo, hi = re.search(r"_PtV(\d+)_(\d+)helicity_-1_SymAvg", r["nuisance"]).groups()
        rows.append([f"{lo}–{hi}", *[f'{r[k]:+.3f}' for k in ("sr_Z_MeV", "sr_Fake_MeV", "sr_MeV", "abcd_MeV")],
                     f'{r["sr_constraint"]:.3f}', f'{r["abcd_constraint"]:.3f}'])
    split = table(["Boson p<sub>T</sub> (GeV)", "SR direct DY", "SR nonprompt", "SR total", "ABCD total",
                   "SR σ/σ prior", "ABCD σ/σ prior"], rows)
    return f"""<!doctype html><html lang="en"><meta charset="utf-8">
<meta name="viewport" content="width=device-width,initial-scale=1">
<title>MC statistical safeguards and low-mass DY scales</title>
<style>
body{{max-width:1080px;margin:2.5rem auto;padding:0 1rem;color:#182b3d;font:16px/1.52 system-ui,sans-serif}}
h1,h2,h3{{line-height:1.25}}h2{{margin-top:2.1rem}}p{{max-width:100ch}}a,strong{{color:#005d86}}
div{{overflow-x:auto}}table{{width:100%;border-collapse:collapse;font-size:.92rem;font-variant-numeric:tabular-nums}}
td,th{{text-align:right;white-space:nowrap;padding:.56rem .64rem;border-bottom:1px solid #d3dde4}}
th:first-child{{text-align:left}}thead{{background:#e6f0f6}}tbody tr:nth-child(even){{background:#f5f8fa}}
section{{background:#eff6f9;padding:.3rem 1rem;border-left:4px solid #005d86}}
</style><main><header>CMS · Work in progress · <a href="../report.html">Original comparison</a></header>
<h1>MC statistical safeguards and low-mass DY scales</h1>
<section><p><strong>The post-veto ABCD fit ran away with all three safeguards off.</strong>
Keeping only the minimum effective MC count of 30 allowed a large isolation-efficiency pull in the post-veto fit.
Both signal-region (SR) fits converged without runtime safeguards with mass changes below 0.001 MeV.</p>
<p><strong>The negative sideband bin does not explain the SR impact.</strong> The stricter sideband mask
changed the grouped impact by {changes[0]:+.5f} MeV with inflated MC statistics and {changes[1]:+.5f} MeV
with debiasing. Direct DY and the response of the nonprompt prediction reinforce
each other for both leading variations.</p></section>
<p><a href="refits.csv">Refits</a> · <a href="dy_tensor.csv">All 198 DY nuisance impacts</a> ·
<a href="variations.csv">Raw sideband checks</a> · <a href="probe.json">ABCD replay without safeguards</a> ·
<a href="probe-threshold.json">Threshold-only replay</a> ·
<a href="checks.log">Provenance</a></p>
<h2>Runtime safeguards in two-fold fits</h2>
<p>Each test uses the same input tensor and observed data as its original fit. All mass differences
and uncertainties are in MeV. Δm<sub>W</sub> means test minus original within the same selection.
The original SR minimum effective count was 3. ABCD used 30, a fold bound of 0.5 and a maximum
deviation of 0.1. Off sets all three to zero. Min 30 only removes the split between folds for
processes in bins with fewer than 30 effective MC events, retaining their full nominal yields.
The input writer’s handling of low-count and negative individual folds remains the same throughout.</p>
{guard_table}
<p>The original post-minus-pre ABCD mass shift was <strong>{paired:+.3f} MeV</strong>.
The threshold-only post-veto fit reached a numerical minimum with an isolation-efficiency pull of
{suspect["max_signed_pull"]:+.2f}σ compared with {suspect["reference_pull_same_nuisance"]:+.2f}σ
with all safeguards. Treat its shift as a diagnostic and keep the full safeguards
for the comparison. These tests use one observed dataset
and one fold assignment. They do not establish whether both additional settings are individually necessary.</p>
<p>Each reported minimum has a finite, symmetric, positive-definite covariance. EDM estimates the distance
to the minimum. Rabbit treats optimizer code 2 (no further predicted improvement) as diagnostic.
The curvature uncertainties use the original prescription and omit finite-template score noise.
The failed fit reached the 150-iteration cap with a last logged loss of {last_loss:,.0f}, a largest pull
of {abs(failed["pull"]):.1f}σ and a non-positive Hessian. Its mass is excluded.</p>
<p>In both the original and threshold-only post-veto ABCD fits, Rabbit computed the split
contrast in batches after the full calculation exceeded GPU memory. This occurred after
minimization and the EDM calculation.</p>
<h3>Where the ABCD instability appeared</h3>
<p>With safeguards off, the inclusive low-mass DY helicity −1 scale nuisance reached
{point["largest_pull"]:.1f}σ at iteration {point["iteration"]}. With the threshold alone, the
isolation-efficiency nuisance <code>{threshold["largest_constrained"]}</code> reached
{threshold["largest_pull"]:.1f}σ at iteration {threshold["iteration"]}. Replaying the likelihood
at both post-veto points reproduced each logged loss within 2 × 10<sup>−9</sup>.
The table ranks individual changes at each point, all in region C (nonisolated, m<sub>T</sub> ≥ 40 GeV).
For one process in one bin, both folds use the full-sample systematic response while keeping
their own nominal yields. Δ loss gives the increase in the objective at fixed parameters.
These changes need not add linearly.</p>
{bins}
<p>The half-sample yields are rescaled to full luminosity and evaluated at the unstable points
before profiling the MC statistical nuisance. With safeguards off, the largest effects are in Z templates
with few effective MC events. The count threshold covers those bins. It misses the W term in the last
positive-muon bin, which has {candidate["kstat"]:.0f} effective events. Its fold deviation norm
of {max(candidate["deviation_norm"]):.3f} exceeds the original 0.1 cutoff. The original settings share
the full-sample response between the folds there. These numbers diagnose the instability and do
not represent physical postfit yields.</p>
<h2>SR template checks</h2>
<p>Replaying 99 low-mass DY scale pairs (198 up/down templates) before smoothing found one nonpositive residual among
15,360 sideband cells. A positive muon at η 0.7–0.8 and p<sub>T</sub> 54–55 GeV, isolated with
m<sub>T</sub> 20–40 GeV, gave 478 observations minus 494.44 predicted prompt events,
or {bad["nominal"]:.2f} ± {bad["error"]:.2f} events. Its varied yields ranged from {bad["low"]:.2f} to
{bad["high"]:.2f} events. No cell changed sign.</p>
<p>The warning <code>invalid value encountered in log</code> in <code>histselections.py</code> is
reproducible. NumPy evaluates the logarithm before <code>where</code> selects the valid bins.
The smoother gives invalid bins zero weight. All varied nonprompt predictions in the SR were
finite and positive. Fixing the mask across all
variations changed the responses by exactly zero. The replay reproduced the original nonprompt
log responses to {replay["max_abs_logk_difference_production"]:.2g}.</p>
<h3>Post-veto SR refits</h3>
<p>These diagnostic fits retain all nominal yields and priors. Direct DY only removes scale propagation
through the nonprompt estimate. Nonprompt response only removes the direct Z-process scale variation.
The stricter mask derives the nonprompt scale response while omitting the nine sideband residuals
below one nominal standard deviation. We checked the original nonprompt responses in the full sample
and both folds before applying that replacement. Δm<sub>W</sub> is relative to the full post-veto SR fit
with the same MC statistical treatment. DY impact is the grouped global impact in MeV.</p>
{refits}
<h3>Signed global impacts at the original inflated-MC minimum</h3>
<p>The two leading helicity −1 symmetric-average variations account for {frac:.1%} of the SR DY scale
impact squared. The table splits the signed impact into direct and propagated terms at the same fitted point.
The separate refits above allow every parameter to readjust.</p>
{split}
<p>Across the 198 nuisance columns, the direct and nonprompt contribution vectors have norms of
{tensor["sr_Z_norm_MeV"]:.3f} and {tensor["sr_Fake_norm_MeV"]:.3f} MeV. The contribution from the
entire η and charge slice containing the negative bin has norm
{tensor["sr_Fake_norm_nonpositive_eta_charge_curves_MeV"]:.3f} MeV through the nonprompt prediction.
The largest single SR bin contributes a norm of {tensor["sr_largest_bin_norm_MeV"]:.3f} MeV including both
processes at this fitted point. The direct DY scale responses agree bin by bin between SR and the
corresponding ABCD bins. The two leading nuisances are more tightly constrained by the simultaneous
fit, as shown by the ratios of postfit to prior uncertainties.</p>
</main></html>"""


def build(args):
    base = args.base
    check = base / "checks"
    stage = check / "plots"
    html = render(base)
    results = read(check / "refits.json")
    for row in results:
        row["assessment"] = ("extreme pull" if row["fit"] == "post_abcd_debiased"
                             else "control fit" if row["test"] in CONTROLS else "stable")
    failure = inspect(base, check / "fits/off/post_abcd_debiased/fitresults_snapshot.hdf5")
    results.append(dict(fit=failure["fit"], test="off", assessment="runaway",
                        max_pull_name=failure["largest"], max_signed_pull=failure["pull"],
                        optimizer_status=1, iterations=150, covariance="non-positive Hessian",
                        min_kstat=0, fold_bound=0, max_deviation=0))
    write_csv(stage / "refits.csv", results)
    for src, name in [(check / "tensor/dy_tensor.csv", "dy_tensor.csv"),
                      (check / "replay/variations.csv", "variations.csv")]:
        shutil.copyfile(src, stage / name)
    for src, test, out in [("post_v2", "unprotected", "probe.json"),
                           ("post_min30", "min30", "probe-threshold.json")]:
        probe = read(check / f"probe/{src}.json")
        probe.pop("tensor")
        for key in ("protected", test):
            probe[key].pop("path")
        (stage / out).write_text(json.dumps(probe, indent=2, allow_nan=False) + "\n")
    info = {"study_scripts": {p.name: hashlib.sha256(p.read_bytes()).hexdigest()
                             for p in sorted(Path(__file__).parent.iterdir()) if p.suffix in (".sh", ".py")}}
    output_tools.write_logfile(stage, "checks", args=argparse.Namespace(base=str(base)), wd=Path.cwd(), meta_info=info)
    (stage / "report.html").write_text(html.replace('href="../report.html"', 'href="../../plots/report.html"'),
                                       encoding="utf-8")


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("base", type=Path)
    build(parser.parse_args())
