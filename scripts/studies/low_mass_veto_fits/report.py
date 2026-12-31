"""Compare eight W mass fits, publishing only mass differences and uncertainties."""

import argparse
import csv
import hashlib
import json
import math
import subprocess
from html import escape
from pathlib import Path

import h5py
import numpy as np
from scipy.linalg import cholesky
from scipy.stats import chi2

from rabbit import io_tools
from wums import output_tools

DEFAULT_FITS = "/ceph/submit/data/user/d/david_w/WMassAnalysis/261216_lowMassVetoFits/fits"
POI = "massShiftW100MeV"
MEV = 100
REGIONS = {"sr": "SR only", "abcd": "Extended ABCD"}
METHODS = {"inflated": "Inflated", "debiased": "De-biased"}
GROUPS = {
    "stat": "Data statistics",
    "binByBinStat": "MC statistics",
    "Fake": "Nonprompt background",
    "QCDscaleZmumuLowMassMiNNLO": "Low-mass DY scales",
    "CMS_Quarkonia": "Quarkonia",
    "upsilon_unfolded": "Υ spectrum",
    "upsilon_iso_sf": "Υ isolation",
    "muonCalibration": "Muon calibration",
    "theory": "Theory",
}


def covariance_status(result):
    """Check the full reported covariance, limiting temporary array sizes."""
    if "cov" not in result:
        return "missing"
    cov = result["cov"].get().values()
    var = result["parms"].get().variances()
    if cov.shape != (len(var), len(var)):
        return "wrong shape"
    if not np.allclose(cov.diagonal(), var, rtol=1e-6, atol=1e-12):
        return "variance mismatch"
    for i in range(0, len(var), 256):
        rows = slice(i, i + 256)
        if not np.isfinite(cov[rows]).all():
            return "nonfinite"
        if not np.allclose(cov[rows], cov.T[rows], rtol=1e-6, atol=1e-10):
            return "asymmetric"
    try:
        cholesky(cov, check_finite=False)
    except np.linalg.LinAlgError:
        return "not positive definite"
    return "valid"


def read_fit(path):
    with h5py.File(path, "r") as h5:
        if "results" not in h5:
            raise ValueError(f"No data fit in {path}")
        result, meta = io_tools.get_fitresult(h5, meta=True)
        fit = meta["meta_info"]["args"]
        setup = meta["meta_info_input"]["meta_info"]["args"]
        param = result["parms"].get()[{"parms": POI}]
        values, labels = io_tools.read_impacts_poi(
            result, POI, grouped=True, impact_type="global", add_total=False
        )
        impacts = {str(k): abs(float(v)) * MEV for k, v in zip(labels, values)}
        status = result.get("minimizer_status", {})
        dof = int(result["ndfsat"])
        # Rabbit uses a modified reference distribution for the k-fold objective.
        if fit["mcStatDebias"] == "kfold":
            p = result.get("mcstat_gof_pvalue")
            q = result.get("mcstat_gof_q")
        else:
            q = 2 * result["nllvalreduced"]
            p = chi2.sf(q, dof)
        info = {
            "sigma_MeV": MEV * math.sqrt(param.variance) if param.variance > 0 else None,
            "edm": float(result["edmval"]),
            "covariance": covariance_status(result),
            "optimizer_success": status.get("success"),
            "optimizer_code": status.get("status"),
            "optimizer_message": status.get("message"),
            "gof_statistic": q,
            "ndfsat": dof,
            "gof_pvalue": p,
            "covMode": fit["covMode"],
            "binByBinStatScaleForMW": setup["binByBinStatScaleForMW"],
            "mcStatDebias": fit["mcStatDebias"],
            "mcStatDebiasCov": fit["mcStatDebiasCov"] if fit["mcStatDebias"] != "none" else "",
            "mcStatFoldMinKstat": fit["mcStatFoldMinKstat"],
            "mcStatFoldBound": fit["mcStatFoldBound"],
            "mcStatFoldMaxDeviation": fit["mcStatFoldMaxDeviation"],
            "muonResponseFolded": setup["muonResponseFolded"],
        }
        # Keep the fitted parameter out of every exported record.
        return float(param.value), info, impacts


def compare(fits_dir):
    comparisons, details, grouped = [], [], []
    for region in REGIONS:
        for method in METHODS:
            pair = dict(region=region, treatment=method)
            summary = pair.copy()
            mass, impacts = {}, {}
            for sample in ("pre", "post"):
                tag = f"{sample}_{region}_{method}"
                print(f"Checking {tag}", flush=True)
                mass[sample], info, impacts[sample] = read_fit(
                    fits_dir / tag / "fitresults.hdf5"
                )
                details.append(dict(**pair, selection=sample, **info))
                for key in ("sigma_MeV", "edm", "covariance", "optimizer_code"):
                    summary[f"{sample}_{key}"] = info[key]

            summary["delta_mW_MeV"] = MEV * (mass["post"] - mass["pre"])
            pre, post = summary["pre_sigma_MeV"], summary["post_sigma_MeV"]
            summary["delta_sigma_MeV"] = post - pre if pre and post else None
            for group in GROUPS:
                for sample in impacts:
                    summary[f"{sample}_{group}_MeV"] = impacts[sample].get(group)
            comparisons.append(summary)
            for group in sorted(impacts["pre"].keys() | impacts["post"].keys()):
                before = impacts["pre"].get(group)
                after = impacts["post"].get(group)
                grouped.append(
                    dict(
                        **pair,
                        group=group,
                        pre_MeV=before,
                        post_MeV=after,
                        delta_MeV=after - before if None not in (before, after) else None,
                    )
                )
    return comparisons, details, grouped


def write_csv(path, rows):
    with path.open("w", encoding="utf-8", newline="") as stream:
        writer = csv.DictWriter(stream, fieldnames=rows[0])
        writer.writeheader()
        writer.writerows(rows)


def fmt(x, spec=".2f"):
    return format(x, spec) if x is not None and math.isfinite(x) else "—"


def table(headers, rows):
    head = "".join(f"<th scope='col'>{h}</th>" for h in headers)
    body = "".join(
        f"<tr><th scope='row'>{first}</th>"
        + "".join(f"<td>{v}</td>" for v in rest)
        + "</tr>"
        for first, *rest in rows
    )
    return f"<div><table><thead><tr>{head}</tr></thead><tbody>{body}</tbody></table></div>"


def plot_links(folder, basename):
    return " · ".join(
        f'<a href="{folder}/{basename}.{ext}">{ext.upper()}</a>'
        for ext in ("pdf", "png")
    )


def plot_grid(suffix=""):
    figures = []
    for region, title in REGIONS.items():
        for method, label in METHODS.items():
            stem = f"{region}_{method}/global_impacts_grouped_{POI}{suffix}"
            name = f"{title} · {label} MC statistics"
            figures.append(
                f'<figure><figcaption>{name}</figcaption><a href="{stem}.pdf">'
                f'<img alt="Global impacts for {name}" src="{stem}.png"></a></figure>'
            )
    return '<section class="plots">' + "".join(figures) + "</section>"


def render(comparisons, details, sources, counts):
    summary, checks, extra = [], [], []
    for c in comparisons:
        folder = f"{c['region']}_{c['treatment']}"
        extra.append([
            REGIONS[c["region"]], METHODS[c["treatment"]],
            plot_links(folder, f"global_impacts_grouped_{POI}_backgrounds"),
            plot_links(folder, f"pulls_and_global_impacts_{POI}_lowMass"),
        ])
        summary.append(
            [
                REGIONS[c["region"]],
                METHODS[c["treatment"]],
                f'<strong>{fmt(c["delta_mW_MeV"], "+.2f")}</strong>',
                fmt(c["pre_sigma_MeV"], ".3f"),
                fmt(c["post_sigma_MeV"], ".3f"),
                fmt(c["delta_sigma_MeV"], "+.3f"),
                plot_links(folder, f"global_impacts_grouped_{POI}"),
                plot_links(folder, f"pulls_and_global_impacts_{POI}"),
            ]
        )
    for d in details:
        status = d["optimizer_success"]
        optimizer = "—" if status is None else "success" if status else "warning"
        if d["optimizer_code"] is not None:
            optimizer += f' ({d["optimizer_code"]})'
        checks.append(
            [
                REGIONS[d["region"]],
                METHODS[d["treatment"]],
                "Pre-veto" if d["selection"] == "pre" else "Veto",
                fmt(d["edm"], ".2e"),
                d["covariance"],
                f'<span title="{escape(str(d["optimizer_message"]))}">{optimizer}</span>',
                "&gt;99.99%" if (d["gof_pvalue"] or 0) > 0.9999 else fmt(d["gof_pvalue"], ".2%"),
            ]
        )
    impact_rows = [
        [title]
        + [
            f'{fmt(c[f"pre_{key}_MeV"])} → {fmt(c[f"post_{key}_MeV"])}'
            for c in comparisons
        ]
        for key, title in GROUPS.items()
    ]
    impact_headers = ["Group"] + [
        f'{REGIONS[c["region"]]}<br>{METHODS[c["treatment"]]}' for c in comparisons
    ]
    names = {
        "Zmumu0p2to2": "DY, 0.2–2 GeV",
        "Zmumu2to10": "DY, 2–10 GeV",
        **{f"Upsilon{i}SToMuMu": f"Υ({i}S)" for i in range(1, 4)},
    }
    yields = [
        [names[key.split("_")[0]], f'{s["files"]:,}', f'{s["events"]:,}',
         f'{s["sr"]:,.1f}', f'{s["abcd"]:,.1f}']
        for key, s in sources["samples"].items()
    ]
    observed = []
    for region, title in REGIONS.items():
        pre, post = (counts[sample, region]["inflated"]["observed"] for sample in ("pre", "post"))
        observed.append([title, f"{pre:,.0f}", f"{post:,.0f}", f"{pre-post:,.0f}", f"{1-post/pre:.3%}"])
    return f"""<!doctype html>
<html lang="en"><meta charset="utf-8"><meta name="viewport" content="width=device-width,initial-scale=1">
<title>W mass fits with the low-mass dimuon veto</title>
<style>
body {{max-width:1110px;margin:3rem auto;padding:0 1.2rem;color:#182b3d;font:16px/1.5 system-ui,sans-serif}}
h1,h2 {{line-height:1.2}} h2 {{margin-top:2rem}} p {{max-width:97ch}} a {{color:#005d93}}
div {{overflow-x:auto}} table {{width:100%;border-collapse:collapse;font-size:.93rem;font-variant-numeric:tabular-nums}}
td,th {{text-align:right;white-space:nowrap;padding:.55rem .7rem;border-bottom:1px solid #d3dde4}}
th:first-child {{text-align:left}} thead {{background:#e6f0f6}} tbody tr:nth-child(even) {{background:#f5f8fa}}
strong {{color:#005d72}} nav {{margin:1.5rem 0}} footer {{margin:2rem 0;color:#4c6375}}
.plots {{display:grid;grid-template-columns:repeat(auto-fit,minmax(min(100%,460px),1fr));gap:1.3rem;margin:1.3rem 0}}
figure {{margin:0;border-top:2px solid #bfd3de}} figure img {{width:100%;display:block}}
figcaption {{padding:.7rem 0;font-weight:600;color:#005d72}} summary {{cursor:pointer;color:#005d93}}
</style>
<main><header>CMS · Work in progress</header>
<h1>W mass fits with the low-mass dimuon veto</h1>
<p>The reference uses the pre-veto selection without Drell–Yan (DY) below 10 GeV or Υ states.
The new selection applies the veto and includes both low-mass DY slices and Υ(1S), Υ(2S) and Υ(3S).</p>
<p>The veto rejects opposite-sign pairs with reconstructed dimuon mass below 12 GeV and ΔR &lt; 1.
The second muon must pass loose identification, have p<sub>T</sub> &gt; 3 GeV and |η| &lt; 2.4,
and satisfy |Δd<sub>z</sub>| &lt; 0.2 cm relative to the selected muon.</p>
<p>The shifts include the change in selection, the added backgrounds and a change in how the
pixel multiplicity weights depend on the muon response. These fits cannot separate their contributions.</p>
<nav><a href="comparison.csv">Comparison CSV</a> · <a href="fits.csv">Fit diagnostics CSV</a> ·
<a href="impacts.csv">All grouped impacts CSV</a> · <a href="report.log">Provenance</a></nav>
<h2>Mass shifts and uncertainties in MeV</h2>
<p>Δ means veto minus pre-veto. Each σ is the uncertainty of one fit.
The two fits share events, so their uncertainties do not give an uncertainty on the shift without the correlation.</p>
{table(["Region", "MC statistics", "Δm<sub>W</sub>", "σ pre-veto", "σ veto", "Δσ", "Group impacts", "Pulls &amp; impacts"], summary)}
<h2>Global impacts in MeV</h2>
<p>Each table entry shows pre-veto → veto. A dash marks a missing group.
Groups can overlap. The quarkonia group includes the Υ spectrum and isolation uncertainties.
In Rabbit plots the filled bars show the veto fits and the outlines show pre-veto.
The numbers in parentheses give the reference impacts, with 0.00 for absent groups.</p>
{table(impact_headers, impact_rows)}
<details><summary>View the four grouped impact plots</summary>{plot_grid()}</details>
<h2>Low-mass backgrounds</h2>
<p>The background plots compare the two selections. The nuisance plots show the 50 largest global impacts
among parameters introduced for low-mass DY and Υ. Those parameters exist only in the veto fits.
The scale labels give the boson p<sub>T</sub> interval in GeV, helicity index and variation type.</p>
{table(["Region", "MC statistics", "Background impacts", "DY and Υ pulls &amp; impacts"], extra)}
{plot_grid("_backgrounds")}
<h2>Selected events</h2>
<p>Both productions use {sources["lumi_fb"]:.3f} fb⁻¹. The signal region has relative isolation below 0.15 and
transverse mass at least 40 GeV. The simultaneous fit includes that signal region.</p>
{table(["Data", "Pre-veto", "Veto", "Removed", "Fraction removed"], observed)}
<p>The last two columns below give the nominal simulated yields after the veto, scaled to the data luminosity
before the fit. The 2–10 GeV sample includes 46 files added since the December 13 production.</p>
{table(["Sample", "Files", "Simulated events", "SR yield", "Six-region yield"], yields)}
<h2>Fit diagnostics</h2>
{table(["Region", "MC statistics", "Selection", "EDM", "Covariance", "Optimizer", "Fit p-value"], checks)}
<p>EDM estimates the distance to the minimum. A valid covariance is finite, symmetric and positive definite
and its diagonal agrees with the reported parameter variances. The optimizer column shows Rabbit’s
termination code. With the default tolerances Rabbit can reach numerical precision and report code 2
when the optimizer cannot find a further improvement. De-biased p-values use Rabbit’s k-fold reference distribution.</p>
<h2>Inputs and fit settings</h2>
<p>All fits use point weights. The pre-veto histograms come from the 9 December 2026 production
<code>5768bb336</code>. The veto histograms come from the 13 December production <code>808ecfa5</code>
with five simulated samples reprocessed on dev <code>464905d6</code> (two DY slices and three Υ states).
All eight fits use this dev revision with Rabbit <code>c4a2b2e8</code>.</p>
<p>The inflated fits use a factor of 1.26 for MC statistics. The two-fold fits use 1.0 and quote
the de-biased curvature uncertainty. This omits the additional score variance from finite templates
and may underestimate the uncertainty.</p>
<p>The signal region (SR) uses Fisher information and a k-fold minimum effective count of 3.
The simultaneous extended ABCD fit uses all six regions, observed curvature, a minimum count of 30,
a fold bound of 0.5 and a maximum deviation of 0.1.</p>
</main></html>
"""


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--fits-dir", default=DEFAULT_FITS)
    parser.add_argument("--outdir", required=True)
    args = parser.parse_args()
    out = Path(args.outdir)
    fits = Path(args.fits_dir)
    sources = json.loads((fits.parent / "hist/post.json").read_text())
    counts = {
        (sample, region): json.loads((fits.parent / f"inputs/{sample}_{region}.json").read_text())
        for sample in ("pre", "post") for region in REGIONS
    }
    comparisons, details, grouped = compare(fits)
    out.mkdir(parents=True, exist_ok=True)
    write_csv(out / "comparison.csv", comparisons)
    write_csv(out / "fits.csv", details)
    write_csv(out / "impacts.csv", grouped)
    provenance = {
        "histograms": sources,
        "scripts_sha256": {
            f.name: hashlib.sha256(f.read_bytes()).hexdigest()
            for f in sorted(Path(__file__).parent.iterdir()) if f.suffix in (".py", ".sh")
        },
        "revisions": {
            name: subprocess.check_output(["git", "-C", name, "rev-parse", "HEAD"], text=True).strip()
            for name in ("rabbit", "narf", "wums", "wremnants-data/data")
        },
    }
    output_tools.write_logfile(out, "report", args=args, wd=Path.cwd(), meta_info=provenance)
    (out / "report.html").write_text(render(comparisons, details, sources, counts), encoding="utf-8")


if __name__ == "__main__":
    main()
