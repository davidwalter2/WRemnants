"""Tabulate before/after sigma_UL spectra from the observed Rabbit fit diagnostics."""

import argparse
import csv
from pathlib import Path

import h5py
import numpy as np


def read_fit(path):
    with h5py.File(path) as fit:
        h = fit["helicity_pb"][:]
        ul = np.arange(h.size).reshape(h.shape)[..., 0].ravel()
        cov = fit["helicity_covariance_pb2"][:][np.ix_(ul, ul)]
        return (list(fit["states"].asstr()[:]), fit["gen_pt_edges"][:], fit["gen_absy_edges"][:],
                fit["dy_gen_mass_edges_GeV"][:], fit["detector_cells"][:], fit["observed"][:],
                h[..., 0], cov)


def edge(x):
    return f"{x:g}" if np.isfinite(x) else "∞"


def html_table(headers, rows):
    return ("<table><thead><tr>" + "".join(f"<th>{h}</th>" for h in headers)
            + "</tr></thead><tbody>" + "".join(
                "<tr>" + "".join(f"<td>{v}</td>" for v in row) + "</tr>" for row in rows)
            + "</tbody></table>")


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("baseline", type=Path)
    parser.add_argument("calibrated", type=Path)
    parser.add_argument("outdir", type=Path)
    args = parser.parse_args()
    old = read_fit(args.baseline)
    new = read_fit(args.calibrated)
    for lhs, rhs in zip(old[:6], new[:6]):
        np.testing.assert_array_equal(lhs, rhs)
    states, pt, y, dy_mass, _, counts = old[:6]
    values, covs = zip(old[6:], new[6:])
    errors = [np.sqrt(np.diag(c)).reshape(v.shape) for v, c in zip(values, covs)]
    before, after = values
    delta = 100 * (after / before - 1)
    names = {"Y1S": "Υ(1S)", "Y2S": "Υ(2S)", "Y3S": "Υ(3S)", "DY": "DY"}
    args.outdir.mkdir(parents=True, exist_ok=True)
    with (args.outdir / "sigmaUL_cells.csv").open("w", newline="") as fp:
        writer = csv.writer(fp)
        writer.writerow(["process", "pt_low_GeV", "pt_high_GeV", "abs_y_low", "abs_y_high",
                         "before_pb", "before_error_pb", "after_pb", "after_error_pb", "change_percent",
                         "before_pb_per_GeV_per_abs_y", "before_error_pb_per_GeV_per_abs_y",
                         "after_pb_per_GeV_per_abs_y", "after_error_pb_per_GeV_per_abs_y"])
        for s, p, r in np.ndindex(before.shape):
            rates = [before[s, p, r], errors[0][s, p, r], after[s, p, r], errors[1][s, p, r]]
            area = (pt[p + 1] - pt[p]) * (y[r + 1] - y[r])
            density = [v / area for v in rates] if np.isfinite(area) else [""] * 4
            writer.writerow([states[s], pt[p], pt[p + 1], y[r], y[r + 1],
                             *rates, delta[s, p, r], *density])

    indices = np.arange(before.size).reshape(before.shape)
    totals = []
    above = pt[:-1] >= 20
    if 20 not in pt:
        raise ValueError("A 20 GeV bin boundary is required for this projection")
    for s, state in enumerate(states):
        selected = indices[s, above].ravel()
        sums = [v[s, above].sum() for v in values]
        uncertainties = [np.sqrt(c[np.ix_(selected, selected)].sum()) for c in covs]
        totals.append([names[state], *(f"{v:.2f} ± {e:.2f}" for v, e in zip(sums, uncertainties)),
                       f"{100 * (sums[1] / sums[0] - 1):+.2f}%"])
    projections = 100 * (after.sum(axis=2) / before.sum(axis=2) - 1)
    over_y = [[f"{edge(lo)}–{edge(hi)}", *(f"{d:+.2f}%" for d in projections[:, i])]
              for i, (lo, hi) in enumerate(zip(pt[:-1], pt[1:]))]
    figures = []
    for state in states:
        stem = f"sigmaUL_{state}"
        figures.append(f'<h3>{names[state]}</h3><a href="{stem}.pdf"><img src="{stem}.png" '
                       f'alt="Before and after mass calibration for {names[state]}"></a>'
                       f'<p><a href="{stem}.pdf">PDF</a> · <a href="{stem}.log">Figure provenance</a></p>')
    html = f"""<!doctype html><html lang="en"><meta charset="utf-8">
<meta name="viewport" content="width=device-width, initial-scale=1">
<title>Unfolded dimuon cross sections before and after mass calibration</title>
<style>body{{max-width:1100px;margin:2rem auto;padding:0 1rem;font:16px/1.5 system-ui,sans-serif;color:#18242e}}
table{{border-collapse:collapse;font-variant-numeric:tabular-nums}}td,th{{padding:.3em .7em;text-align:right;border-bottom:1px solid #ccc}}
th:first-child,td:first-child{{text-align:left}} img{{width:100%;height:auto}} a{{color:#205788}}</style>
<h1>Unfolded dimuon cross sections before and after mass calibration</h1>
<p>Both observed fits use the same {int(counts.sum()):,} dimuon candidates from the production preceding the
Muon_highPurity requirement. The second fit incorporates the ad-hoc dimuon mass scale and resolution corrections
and profiles their uncertainties. All p<sub>T</sub> and |Y| bins here refer to the pre-FSR boson.
The Υ cross sections include the dimuon branching fraction. DY covers {edge(dy_mass[0])}–{edge(dy_mass[-1])} GeV in pre-FSR mass.</p>
<h2>Integrated cross sections for p<sub>T</sub> ≥ 20 GeV and |Y| &lt; {edge(y[-1])}</h2>
{html_table(["Process", "Before [pb]", "After [pb]", "Change"], totals)}
<p>Each uncertainty uses its fit’s full postfit covariance across the summed bins. Both fits use the same data.
The uncertainty on their difference would require the cross-covariance between fits.</p>
<h2>Change in each p<sub>T</sub> bin summed over rapidity</h2>
{html_table(["p<sub>T</sub> [GeV]", *[names[s] for s in states]], over_y)}
<p>The change is 100 × (after / before − 1) using the summed cross sections.
In the 8–10 GeV mass slice the DY simulation has a 10 GeV underlying-Born p<sub>T</sub> cut.
The lowest DY bin therefore covers the phase space represented in that production.</p>
<h2>Spectra by rapidity and process</h2>
<p><a href="sigmaUL_cells.csv">Download all generator bins (CSV)</a>. The table gives bin-integrated σ<sub>UL</sub>
in pb and total postfit uncertainties. For finite bins it also gives d²σ/(dp<sub>T</sub> d|Y|),
averaged over the bin. The last p<sub>T</sub> bin is open.</p>
{''.join(figures)}</html>"""
    (args.outdir / "rate_changes.html").write_text(html, encoding="utf-8")


if __name__ == "__main__":
    main()
