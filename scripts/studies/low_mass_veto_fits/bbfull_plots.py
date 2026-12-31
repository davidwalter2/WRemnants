"""Build the BB-full impact summary and publish figures with their provenance logs."""
import argparse
import csv
import json
from pathlib import Path
import shutil

from publish import Links, PUBLIC, STAGE

TOPIC = "261217_lowMassVetoBBFull"
STUDY = STAGE.parents[1] / TOPIC
PUBLIC_DIR = PUBLIC.parent / TOPIC
POI = "massShiftW100MeV"
MODELS = {"bblite": "BB-lite, gamma", "bbgamma": "BB-full, gamma", "bbfull": "BB-full, Gaussian"}
METHODS = {"inflated": "Inflated", "debiased": "Debiased"}


def links(folder, stem, title):
    root = f"{folder}/{stem}_{POI}"
    return (f'<a href="{root}.pdf">{title} PDF</a> · <a href="{root}.png">PNG</a>')


def figure(variant, method, pair, caption):
    prefix = f"{variant}_{method}"
    folder = f"{prefix}_{pair}"
    stem = f"global_impacts_grouped_{POI}"
    more = links(folder, "pulls_and_global_impacts", "Pulls")
    if pair == "model":
        extra = f"{folder}/pulls_and_global_impacts_{POI}_lowMass"
        more += f' · <a href="{extra}.pdf">Low masses PDF</a> · <a href="{extra}.png">PNG</a>'
    return f"""<figure><figcaption>{caption}</figcaption>
<a href="{folder}/{stem}.pdf"><img loading="lazy" alt="{caption}" src="{folder}/{stem}.png"></a>
<p>{links(folder, "global_impacts_grouped", "Groups")} · {more}</p></figure>"""


def instability(diag, fits):
    tests = {}
    for model in ("bbgamma", "bbfull"):
        path, = diag.glob(f"endpoints_{model}_*.json")
        vals = json.loads(path.read_text())
        tests[model] = {name: vals["excursion"][name]["loss"] - vals["lite"][name]["loss"]
                        for name in ("inflated", "fixed_Y", "unit_scale")}
        delta = tests[model]
        assert delta["inflated"] < 0 < min(delta["fixed_Y"], delta["unit_scale"])
        if model == "bbgamma":
            assert vals["excursion"]["inflated"]["negative"] == 0
            ratio = vals["excursion"]["inflated"]["after_Y"] / vals["lite"]["inflated"]["after_Y"]
    gamma = tests["bbgamma"]
    warm = ""
    if (diag / "gamma_unit_start.csv").exists():
        with (diag / "gamma_unit_start.csv").open() as stream:
            initial, = csv.DictReader(stream)
        final = fits["bbgamma", "debiased", "post"]
        def rates(values):
            return ", ".join(f'{float(values[f"pull_{j}S"]):+.2f}σ' for j in (1, 2, 3))
        warm = f"""<p>At scale 1.0, the ordinary gamma fit used to initialize the two-fold fit
gave Υ(1S), Υ(2S), Υ(3S) rate pulls of {rates(initial)}. After debiasing they were
{rates(final)}. The first triplet is an intermediate fit with a looser stopping tolerance.</p>"""
    return f"""<h2>Why the inflated BB-full shifts are excluded</h2>
<p>With the post-veto templates both constraint choices drove all three Υ rate parameters
above +10σ. Both Gaussian runs reached the 55-minute limit without converging, one from
the default starting point and one from the BB-lite solution.
The Gaussian profile produced some negative Υ contributions even though every bin total was
positive. Gamma kept all process factors positive. The total profiled Υ yield at the saved
gamma point was {ratio:.1f} times its value at the BB-lite starting parameters.</p>
<p>We compared those two points in the gamma BB-full likelihood, profiling the MC factors
at each point while holding the other parameters fixed. With the 1.26 scale, the large-Υ
point lowered the negative log likelihood by {-gamma['inflated']:.0f}. With scale 1.0 it
raised it by {gamma['unit_scale']:.0f}. Fixing just the Υ MC factors to one at scale 1.26 also
reversed the preference. These checks use saved points during minimization. They do not
measure a mass shift or a likelihood-ratio significance.</p>{warm}"""


def build():
    diag = STUDY / "diagnostics"
    with (diag / "comparison.csv").open() as stream:
        results = {(r["variant"], r["treatment"]): r for r in csv.DictReader(stream)}
    with (diag / "fits.csv").open() as stream:
        fits = {(r["variant"], r["treatment"], r["sample"]): r for r in csv.DictReader(stream)}
    rows, figures, preplots = [], [], []
    for kind, label in METHODS.items():
        for model, name in MODELS.items():
            sample = results[model, kind]
            pre = fits[model, kind, "pre"]
            cells = [label, name, f'{float(pre["sigma_MeV"]):.3f}']
            if sample["post_status"] == "extreme upsilon pulls":
                assert kind == "inflated" and model != "bblite"
                cells.extend(["Extreme pulls" if model == "bbgamma" else "Timed out", "—", "—", "—"])
                preplots.append(figure(model, kind, "premodel", name + " vs BB-lite"))
            else:
                assert sample["post_status"] == "checked"
                post = fits[model, kind, "post"]
                cells.extend([f'{float(post["sigma_MeV"]):.3f}', f'{float(sample["delta_mW_MeV"]):+.3f}',
                              f'{float(post["mcStat"]):.3f}', f'{float(sample["post_DY_MeV"]):.3f}'])
                if model != "bblite":
                    figures.append(f"<h3>{label} · {name}</h3><section>" +
                                   figure(model, kind, "selection", "Post-veto vs pre-veto") +
                                   figure(model, kind, "model", "Post-veto vs BB-lite") + "</section>")
            rows.append("<tr>" + "".join(f"<td>{c}</td>" for c in cells) + "</tr>")
    assert len(preplots) == len(figures) == 2
    gamma = results["bbgamma", "debiased"]
    lite = results["bblite", "debiased"]
    dpre = [float(fits[m, "inflated", "pre"]["delta_from_lite_MeV"]) for m in ("bbgamma", "bbfull")]
    with (diag / "diagnostic_gamma.csv").open() as stream:
        diagnostic, = csv.DictReader(stream)
    assert diagnostic["covariance"] == "valid" and abs(float(diagnostic["edm"])) < 1e-5
    bad_shift = (float(results["bblite", "inflated"]["delta_mW_MeV"])
                 + float(diagnostic["delta_from_lite_MeV"]) - dpre[0])
    profile = json.loads((diag / "bbgamma/post_abcd_inflated.json").read_text())
    upsilon = [profile["upsilon_pulls"][f"CMS_Upsilon{i}S"] for i in (1, 2, 3)]
    assert min(upsilon) > 10 and profile["n_nonpositive"] == 0
    html = f"""<!doctype html><html lang="en"><meta charset="utf-8">
<meta name="viewport" content="width=device-width,initial-scale=1">
<title>Extended ABCD with per-process MC statistics</title>
<style>
body{{max-width:1170px;margin:2.4rem auto;padding:0 1rem;color:#182b3d;font:16px/1.5 system-ui,sans-serif}}
h1,h2,h3{{line-height:1.22}}h2,h3{{margin:2rem 0 .7rem}}p{{max-width:102ch}}a,strong{{color:#005d86}}
section{{display:grid;grid-template-columns:repeat(auto-fit,minmax(min(100%,480px),1fr));gap:1rem}}
figure{{margin:0;border:1px solid #d3dde4}}figcaption,figure p{{padding:.7rem 1rem;margin:0}}
img{{width:100%;height:auto;display:block}}footer{{margin:2rem 0;color:#42617b}}
div{{overflow-x:auto}}table{{width:100%;border-collapse:collapse;font-variant-numeric:tabular-nums}}
th,td{{text-align:right;white-space:nowrap;padding:.55rem .7rem;border-bottom:1px solid #d3dde4}}
td:nth-child(-n+2),th:nth-child(-n+2){{text-align:left}}thead,figcaption{{background:#e6f0f6}}
tbody tr:nth-child(even){{background:#f5f8fa}}
</style><main><header>CMS · Work in progress · W mass</header>
<h1>Extended ABCD with per-process MC statistics</h1>
<p><strong>With debiasing, the post-minus-pre mass shift is {float(gamma["delta_mW_MeV"]):+.2f} MeV
for gamma BB-full and {float(lite["delta_mW_MeV"]):+.2f} MeV for BB-lite.</strong>
Both inflated BB-full fits give extreme post-veto Υ pulls.</p>
<p>All fits use observed curvature. BB-lite profiles a common MC statistical factor per bin.
BB-full profiles a factor per process and bin. Gamma keeps the constraint family of the original
BB-lite fits. Rabbit marks gamma BB-full as experimental and defaults to multiplicative Gaussian
constraints for BB-full.</p>
<h2>Low-mass veto comparison</h2>
<p>All numbers are in MeV. Δm<sub>W</sub> is post-veto minus pre-veto for the same statistical
model. The post-veto selection adds DY below 10 GeV and Υ(1S,2S,3S). The two histogram productions
also differ in pixel response. Both use point weights. The σ columns give individual fit
uncertainties. The last two columns show post-veto grouped global impacts.</p>
<div><table><thead><tr><th>MC statistics</th><th>Model</th><th>σ pre</th>
<th>σ post</th><th>Δm<sub>W</sub></th><th>MC stat.</th><th>Low-mass DY scales</th></tr></thead><tbody>{''.join(rows)}</tbody></table></div>
<p>Inflated fits use a 1.26 scale factor. The two-fold fits use 1.0, the sandwich covariance,
a minimum effective count of 30, a fold bound of 0.5 and a maximum deviation of 0.1. The BB-lite
sandwich uncertainties were recalculated at the original fitted points. The pre-veto gamma
BB-full covariance was computed in a second pass at the saved minimum after a GPU memory
error. The MC statistical column combines the simulation statistics and <code>mcStatDebias</code>
terms in quadrature for debiased fits. For the results shown,
EDM was below 10<sup>−5</sup> and the reported covariance was positive definite. These
checks establish numerical stability at the fitted point. Coverage has not been tested.</p>
{instability(diag, fits)}
<h2>Impact comparisons</h2>
<p>Filled bars show BB-full. Outlines show the reference named above each plot.
Numbers in parentheses give the reference impacts.
Select an image for the PDF. The pulls plots list the leading individual nuisances.</p>
{''.join(figures)}
<h3>Inflated · Pre-veto only</h3>
<p>Relative to BB-lite the pre-veto mass changes by {dpre[0]:+.3f} MeV with gamma and
{dpre[1]:+.3f} MeV with Gaussian constraints.</p><section>{''.join(preplots)}</section>
<h3>Diagnostic only · Inflated gamma BB-full</h3>
<p>The post-veto gamma fit reached a minimum with positive-definite covariance and
EDM {float(diagnostic["edm"]):.2g}. Its Υ(1S), Υ(2S) and Υ(3S) background rate pulls were
{upsilon[0]:+.1f}σ, {upsilon[1]:+.1f}σ and {upsilon[2]:+.1f}σ. The corresponding
{bad_shift:+.2f} MeV shift is excluded from the comparison above.</p>
<section>{figure("bbgamma", "inflated", "selection", "Diagnostic · Post-veto vs pre-veto")}
{figure("bbgamma", "inflated", "model", "Diagnostic · Post-veto vs BB-lite")}</section>
<footer>WRemnants 464905d6 · Rabbit c4a2b2e8 · SmoothExtendedABCDIsoMT</footer></main></html>"""
    plots = STUDY / "plots"
    targets = Links()
    targets.feed(html)
    assert len(targets.files) == 38
    for name in sorted(targets.files):
        assert not name.is_absolute() and ".." not in name.parts
        source = plots / name
        magic = {".png": b"\x89PNG", ".pdf": b"%PDF"}[name.suffix]
        assert source.read_bytes().startswith(magic)
        assert "command" in source.with_suffix(".log").read_text()
    (plots / "report.html").write_text(html, encoding="utf-8")
    logs = {name.with_suffix(".log") for name in targets.files}
    return sorted(targets.files | logs) + [Path("report.html")]


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--publish", action="store_true")
    files = build()
    if parser.parse_args().publish:
        for name in files:
            src, dst = STUDY / "plots" / name, PUBLIC_DIR / name
            dst.parent.mkdir(parents=True, exist_ok=True)
            shutil.copyfile(src, dst)
            if dst.read_bytes() != src.read_bytes():
                raise IOError(dst)
        print("Published", len(files), "files to", PUBLIC_DIR)
