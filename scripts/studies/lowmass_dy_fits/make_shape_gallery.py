#!/usr/bin/env python3
"""Make labeled six-region galleries from existing prefit/postfit scientific plots.

Writes regions.html and regions.log, retaining the inherited directory browser.
Requires every expected PDF and PNG to exist; does not regenerate any figure.
"""
import argparse
import datetime
import html
import json
import shlex
import subprocess
import sys
from pathlib import Path

REPO = Path(__file__).resolve().parents[3]
REGIONS = [
    ("Bx", 0, 0, "Isolated, relative isolation < 0.15; 0 ≤ mT < 20 GeV"),
    ("B", 0, 1, "Isolated, relative isolation < 0.15; 20 ≤ mT < 40 GeV"),
    ("D (signal region)", 0, 2, "Isolated, relative isolation < 0.15; mT ≥ 40 GeV"),
    ("Ax", 1, 0, "Non-isolated, relative isolation ≥ 0.15 with no upper limit; 0 ≤ mT < 20 GeV"),
    ("A", 1, 1, "Non-isolated, relative isolation ≥ 0.15 with no upper limit; 20 ≤ mT < 40 GeV"),
    ("C", 1, 2, "Non-isolated, relative isolation ≥ 0.15 with no upper limit; mT ≥ 40 GeV"),
]


def names(stage, iso, mt):
    stem = f"{stage}_pt_ch0_Select_relIso{iso}mt{mt}etasum"
    return {"sum": stem + "chargesum", "minus": stem + "_charge_0", "plus": stem + "_charge_1"}


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--outdir", type=Path,
                        default=Path("/home/submit/david_w/public_html/WMass/261115_mw_lowMassDY"))
    args = parser.parse_args()
    specs = [("simultaneousFit_withDY2to10", "With DY 2–10 GeV", "simultaneousFit_withoutDY2to10"),
             ("simultaneousFit_withoutDY2to10", "Without DY 2–10 GeV", "simultaneousFit_withDY2to10")]
    expected = []
    for folder, _, _ in specs:
        for _, iso, mt, _ in REGIONS:
            for stage in ["prefit", "postfit"]:
                for stem in names(stage, iso, mt).values():
                    for ext in ["png", "pdf"]:
                        expected.append(args.outdir / folder / f"{stem}.{ext}")
    missing = [str(p) for p in expected if not p.is_file()]
    if missing:
        raise FileNotFoundError("Shape plots are not complete:\n" + "\n".join(missing))
    for folder, title, other in specs:
        body = [f"<h1>Six-region p<sub>T</sub> distributions: {html.escape(title)}</h1>",
                "<p>Simultaneous extended-ABCD fit; MC statistical uncertainties ×1.26 for all simulated processes. "
                "Each row shows the charge-summed prefit and postfit stacks. Charge-separated PNG/PDF files "
                "are linked below each panel. All plots integrate |η| < 2.4 and cover 26 ≤ p<sub>T</sub> < 56 GeV.</p>",
                '<p><a href="../report.html">Comparison report</a> · <a href="./">All files</a> · '
                f'<a href="../{other}/regions.html">Other sample gallery</a></p>',
                '<p>The ratio axis is Data/Prediction. Its prefit range is 0.9–1.1; postfit is '
                '0.99–1.01 in the signal region and 0.95–1.05 in the sidebands. '
                'The grey band shows the propagated prediction uncertainty.</p>']
        for region, iso, mt, description in REGIONS:
            body += [f'<section id="region-{region.split()[0]}">',
                     f"<h2>{html.escape(region)}</h2><p>{html.escape(description)}</p>", '<div class="panels">']
            for stage in ["prefit", "postfit"]:
                stems = names(stage, iso, mt)
                body += [f'<figure><h3>{stage.capitalize()}</h3>',
                         f'<a href="{stems["sum"]}.pdf"><img src="{stems["sum"]}.png" '
                         f'alt="{html.escape(region)} {stage}, charge sum" loading="lazy"></a>',
                         '<figcaption>Charge sum: '
                         f'<a href="{stems["sum"]}.pdf">PDF</a> · <a href="{stems["sum"]}.png">PNG</a><br>'
                         f'μ−: <a href="{stems["minus"]}.pdf">PDF</a> · <a href="{stems["minus"]}.png">PNG</a> &nbsp; '
                         f'μ+: <a href="{stems["plus"]}.pdf">PDF</a> · <a href="{stems["plus"]}.png">PNG</a>'
                         '</figcaption></figure>']
            body += ['</div></section>']
        document = ('<!doctype html><html lang="en"><head><meta charset="utf-8">'
                    '<meta name="viewport" content="width=device-width,initial-scale=1">'
                    f'<title>Six-region distributions: {html.escape(title)}</title>'
                    '<style>body{font:16px system-ui,sans-serif;max-width:1400px;margin:2em auto;padding:0 1em;color:#222}'
                    'a{color:#075c97}.panels{display:grid;grid-template-columns:repeat(2,minmax(0,1fr));gap:1em}'
                    'figure{margin:0}img{display:block;width:100%;height:auto}figcaption{line-height:1.7}'
                    'section{margin-top:2.5em;border-top:1px solid #ccc}h2{margin-bottom:.2em}h3{margin:.4em 0}'
                    '@media(max-width:750px){.panels{grid-template-columns:1fr}}</style></head><body>'
                    + "\n".join(body) + '</body></html>\n')
        destination = args.outdir / folder
        (destination / "regions.html").write_text(document)
        git_hash = subprocess.check_output(["git", "-C", str(REPO), "rev-parse", "HEAD"], text=True).strip()
        log = dict(time=datetime.datetime.now(datetime.timezone.utc).isoformat(),
                   command=shlex.join(sys.argv), source=str(Path(__file__).resolve()), git_hash=git_hash,
                   figures=[p.name for p in expected if p.parent == destination])
        (destination / "regions.log").write_text(json.dumps(log, indent=2) + "\n")
        print(destination / "regions.html")


if __name__ == "__main__":
    main()
