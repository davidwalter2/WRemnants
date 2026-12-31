"""Stage the short report and six plots. Keep detailed diagnostics and logs on Ceph."""
from pathlib import Path
import shutil


CHECKS = Path("/ceph/submit/data/user/d/david_w/WMassAnalysis/261216_lowMassVetoFits/checks")


def build():
    plots = CHECKS / "plots"
    out = CHECKS / "share"
    out.mkdir(exist_ok=True)
    sections = []
    for variant, title, description in [
        ("weakMask", "Stricter sideband mask",
         "Omit data-minus-prompt residuals below one standard deviation when deriving the nonprompt scale response."),
        ("noFake", "Direct DY response only",
         "Keep the direct DY scale variation and switch off its propagation through the nonprompt estimate."),
        ("noZ", "Nonprompt response only",
         "Keep the variation propagated through the nonprompt estimate and switch off the direct DY scale variation."),
    ]:
        figures = []
        for suffix, label in [("", "Inflated MC statistics"), ("_debiased", "Debiased MC statistics")]:
            stem = f"pulls_and_global_impacts_massShiftW100MeV_{variant}{suffix}"
            if "command" not in (plots / f"{stem}.log").read_text():
                raise ValueError(f"Missing source provenance for {stem}")
            for ext in ("pdf", "png"):
                name = f"{stem}.{ext}"
                shutil.copyfile(plots / name, out / name)
            figures.append(f"""<figure><figcaption><b>{label}</b>
<a href="{stem}.pdf">PDF</a> · <a href="{stem}.png">PNG</a></figcaption>
<img loading="lazy" width="640" height="569" src="{stem}.png" alt="{title}, {label}"></figure>""")
        sections.append(f'<h3>{title}</h3><p>{description}</p><div>{"".join(figures)}</div>')
    html = f"""<!doctype html><html lang="en"><meta charset="utf-8">
<meta name="viewport" content="width=device-width, initial-scale=1">
<title>Low-mass DY scale impacts and MC statistical safeguards</title>
<style>
body{{max-width:1240px;margin:2.5rem auto;padding:0 1rem;color:#182b3d;font:16px/1.55 system-ui,sans-serif}}
h1,h2,h3{{line-height:1.22}}h2,h3{{margin:1.8rem 0 .6rem}}p{{max-width:98ch}}a,strong{{color:#005d86}}
div{{display:grid;grid-template-columns:repeat(auto-fit,minmax(min(100%,480px),1fr));gap:1rem}}
figure{{margin:0;border:1px solid #d3dde4}}figcaption{{padding:.65rem 1rem;background:#eff6f9}}
b{{margin-right:1rem}}img{{width:100%;height:auto;display:block}}footer{{margin:2rem 0;color:#42617b}}
</style><main><header>CMS · Work in progress · <a href="../report.html">Original comparison</a></header>
<h1>Low-mass DY scale impacts and MC statistical safeguards</h1>
<h2>Does negative sideband subtraction explain the SR impact?</h2>
<p><strong>No evidence for that explanation.</strong> One sideband bin was negative throughout
the low-mass DY scale variations. The smoother assigned it zero weight. Even the stricter mask
changed the grouped mass impact by less than 0.0001 MeV with either treatment of MC statistics.</p>
<p>The direct DY response accounts for most of the effect. For both leading scales, the change
in the nonprompt estimate reinforces the direct contribution. The two helicity −1 variations for
boson transverse momenta of 27–40 and above 40 GeV account for 74% of the squared group impact
with inflated MC statistics. The simultaneous fit constrains these variations more tightly.</p>
<h2>Are the runtime safeguards needed?</h2>
<p><strong>Keep the original safeguards for extended ABCD.</strong> The post-veto debiased fit ran
away with all three off. A threshold of 30 effective MC events alone still allowed an extreme
isolation-efficiency pull. The pre-veto fit converged without runtime safeguards. Both SR fits
moved by less than 0.001 MeV. The checks used the original tensors, including the safeguards
applied when writing them.</p>
<h2>Post-veto SR control fits</h2>
<p>Each control retains the nominal yields and priors. Filled bars show the control fit and
outlines show the full SR result. Numbers in parentheses refer to the full SR fit.
The plots show the 18 leading low-mass DY scale variations.</p>
{"".join(sections)}
<footer>WRemnants 464905d6 · Rabbit c4a2b2e8 · Global impacts in MeV</footer></main></html>"""
    (out / "report.html").write_text(html, encoding="utf-8")


if __name__ == "__main__":
    build()
