"""Expected precision and template statistics for splitting the middle folded azimuth bands."""

import argparse
import csv
import hashlib
import json
from collections import defaultdict
from pathlib import Path

import h5py
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.ticker import NullLocator
import mplhep as hep
import numpy as np
from wums import output_tools, plot_tools

from compare_upsilon_cos_bins import split_response_diagnostic
from plot_upsilon_unfolding import REPO, source_diff


POLAR = (4, 6, 8)
COMPONENTS = ("UL", "0", "1", "2")
TITLES = ("σUL", "A₀", "A₁", "A₂")
STATES = ("Y1S", "Y2S", "Y3S")


def load_rows(path):
    with path.open() as f:
        return list(csv.DictReader(f))


def interval(lo, hi):
    return f"{lo:g}–{hi:g}" if np.isfinite(hi) else f"≥{lo:g}"


def table(head, rows):
    titles = "".join(f"<th>{v}</th>" for v in head)
    body = "".join("<tr>" + "".join(f"<td>{v}</td>" for v in row) + "</tr>" for row in rows)
    return f"<div class='scroll'><table><thead><tr>{titles}</tr></thead><tbody>{body}</tbody></table></div>"


def expected_gain_plot(out, n, gains, pt_labels, vmax, meta, args):
    fig, axes = plt.subplots(1, 4, figsize=(12.8, 3.4), sharey=True)
    fig.subplots_adjust(left=.083, right=.90, top=.74, bottom=.25, wspace=.18)
    math_titles = (r"$\sigma_{\mathrm{UL}}$", r"$A_0$", r"$A_1$", r"$A_2$")
    for j, (ax, title) in enumerate(zip(axes, math_titles)):
        gain = gains[n][j]
        im = ax.imshow(gain, cmap="RdBu", vmin=-vmax, vmax=vmax, aspect="auto", interpolation="nearest")
        for (iy, ix), value in np.ndenumerate(gain):
            ax.text(ix, iy, f"{value:.1f}", va="center", ha="center", fontsize=10,
                    color=("white" if abs(value) > .68 * vmax else "#172735"))
        ax.set_xticks(range(len(pt_labels)), pt_labels, fontsize=9.5)
        ax.set_yticks(range(3), ["Υ(1S)", "Υ(2S)", "Υ(3S)"], fontsize=11)
        ax.tick_params(length=0, top=False, right=False)
        ax.xaxis.set_minor_locator(NullLocator())
        ax.yaxis.set_minor_locator(NullLocator())
        ax.set_title(title, fontsize=15)
    cax = fig.add_axes([.92, .25, .015, .49])
    fig.colorbar(im, cax=cax).ax.tick_params(labelsize=9)
    fig.text(.083, .93, f"Expected uncertainty reduction (%)   ·   {n} polar quantiles per azimuth band",
             fontsize=15, weight="bold")
    fig.text(.49, .065, "Pre-FSR Υ transverse momentum [GeV]", ha="center", fontsize=12)
    name = f"expected_precision_c{n}"
    plot_tools.save_pdf_and_png(str(out), name, fig)
    output_tools.write_logfile(str(out), name, args=args, wd=str(REPO), meta_info=meta)
    plt.close(fig)


def power_sections(layouts, angular_rows):
    h = ["""<h2>Effective statistics of the predicted detector yields</h2>
    <p>μ is the sum of the luminosity-scaled nominal Υ and DY event weights, including
    out-of-fiducial signal feed-in. V<sub>MC</sub> is the sum of their squared weights.
    The effective number of MC events is N<sub>eff</sub> = μ²/V<sub>MC</sub>.
    Ten effective events correspond to a relative template statistical uncertainty of 31.6%.
    Each threshold below is applied to a bin of reconstructed p<sub>T</sub>, mass and the two angles.</p>"""]
    rows = []
    for d in sorted(layouts, key=lambda d: (d["ncos"], d["nphi"])):
        m = d["metrics"]
        rows.append([d["ncos"], d["nphi"], f'{d["total_bins"]:,}', f'{m["mc_neff"]["minimum"]:.2f}',
                     m["mc_neff"]["below_10"], f'{m["expected_yield"]["minimum"]:.2f}',
                     m["expected_yield"]["below_10"], f'{m["combined"]["minimum"]:.2f}', m["combined"]["below_10"]])
    h.append(table(["Polar bins", "φ bands", "Detector bins", "Min N<sub>eff</sub>", "N<sub>eff</sub> &lt; 10",
                    "Min μ", "μ &lt; 10", "Min combined", "Combined &lt; 10"], rows))
    h.append("""<p>The combined column gives μ²/(μ + V<sub>MC</sub>). It includes the Poisson variance of
    an expected dataset as well as finite template statistics. All three measures here use simulation.</p>""")
    edges = layouts[0]
    def edge_list(which):
        return ", ".join("∞" if e is None else f"{e:g}" for e in edges[which])
    h.append(f"""<h2>Momentum and rapidity bins</h2><p>The reconstructed p<sub>T</sub> edges in GeV are
    {edge_list("reco_pt_edges")}. The pre-FSR generator p<sub>T</sub> edges in GeV are {edge_list("gen_pt_edges")}.
    The final interval is open-ended at each level. All three resonances share one |Y| &lt; 1.4 bin.
    The 19 reconstructed p<sub>T</sub> bins cross ten 0.2 GeV mass slices from 8.8 to 10.8 GeV.</p>""")
    h.append("""<h2>Locations below threshold</h2><p>Q1 is the lowest signed cos θ* quantile
    in the specified φ band. Each row groups only quantiles that meet the indicated condition.</p>""")
    for field, title in (("mc_neff", "MC effective count"), ("expected_yield", "Expected event yield"),
                         ("combined", "Combined expected counting power")):
        groups = defaultdict(list)
        for r in angular_rows:
            if float(r[field]) < 10:
                key = tuple(int(r[k]) for k in ("ncos", "nphi")) + tuple(
                    float(r[k]) for k in ("mass_low", "mass_high", "pt_low", "pt_high", "phi_low", "phi_high"))
                groups[key].append((int(r["cos_quantile"]), float(r[field])))
        h.append(f"<details{' open' if field != 'combined' else ''}><summary>{title} below ten</summary>")
        rows = []
        for (nc, nf, ml, mh, pl, ph, fl, fh), values in sorted(groups.items()):
            vals = [v for q, v in values]
            rows.append([nc, nf, interval(ml, mh), interval(pl, ph), interval(fl, fh),
                         ", ".join(str(q) for q, v in sorted(values)), f"{min(vals):.2f}–{max(vals):.2f}"])
        h.append(table(["Polar bins", "φ bands", "Mass (GeV)", "Reco p<sub>T</sub> (GeV)", "|φ*|/π",
                        "Polar quantiles", "Value"], rows) if rows else "<p>Every detector bin passes.</p>")
        h.append("</details>")
    return h


def main():
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("barrel")
    p.add_argument("outdir")
    args = p.parse_args()
    base, out = Path(args.barrel), Path(args.outdir)
    out.mkdir(parents=True, exist_ok=True)
    fit_path = base / "phi_split_scan/asimov_precision.csv"
    power_path = base / "phi_split_study/expected_power.json"
    layout_stats = json.loads(power_path.read_text())["layouts"]
    fits = load_rows(fit_path)
    angle_rows = load_rows(power_path.parent / "expected_angular_bins.csv")
    pt = sorted({(float(r["pt_low_GeV"]), float(r["pt_high_GeV"])) for r in fits})
    labels = [interval(*pair) for pair in pt]
    hep.style.use(hep.style.ROOT)
    gains, rho, split = {}, {}, {}
    heldout = []
    split_summary = {}
    for n in POLAR:
        fits_n = {(r["basis"], r["component"], r["state"], float(r["pt_low_GeV"])): r
                  for r in fits if int(r["ncos"]) == n}
        def values(basis, comp, field):
            return np.array([[float(fits_n[basis, comp, state, lo][field]) for lo, hi in pt] for state in STATES])
        gains[n] = np.stack([100 * (1 - values("coefficients", c, "error_ratio")) for c in COMPONENTS])
        rho[n] = [values("helicity", "2", "rho_UL_phi4"), values("helicity", "2", "rho_UL_phi6")]
        old = base / ("phi_folded" if n == 4 else f"phi_folded_c{n}")
        new = base / f"phi_split_c{n}"
        first, second = (split_response_diagnostic(f) for f in (old, new))
        with h5py.File(old / "angular_map.hdf5") as oldmap, h5py.File(new / "angular_map.hdf5") as newmap:
            np.testing.assert_array_equal(oldmap["cells"], newmap["cells"])
            heldout.append([n, *(f'{np.median(m["heldout_fractional_rms"][:]):.2%}' for m in (oldmap, newmap))])
        split[n] = 100 * (1 - second["error_pb"] / first["error_pb"])
        split_summary[n] = dict(helicity_gain_percent=split[n].tolist(),
                                rho4=first["rho_UL_H2"].tolist(), rho6=second["rho_UL_H2"].tolist())
    (fit_path.parent / "cross_half_precision.json").write_text(json.dumps(split_summary, indent=2, allow_nan=False)+"\n")
    meta = {"git_diff": source_diff([Path(__file__)]),
            "input_sha256": {str(path): hashlib.sha256(path.read_bytes()).hexdigest() for path in (fit_path, power_path)}}
    vmax = max(5, 5 * np.ceil(max(np.abs(a).max() for a in gains.values()) / 5))
    for n in POLAR:
        expected_gain_plot(out, n, gains, labels, vmax, meta, args)
    h = ["""<!doctype html><html lang="en"><meta charset="utf-8"><meta name="viewport" content="width=device-width">
    <title>Expected Υ unfolding precision with six azimuth bands</title><style>
    body{font:16px/1.5 system-ui,sans-serif;max-width:72em;margin:2em auto;padding:0 1em;color:#192f41}
    h1,h2,h3{line-height:1.2}h2{margin-top:1.7em}table{border-collapse:collapse}
    th,td{padding:.3em .65em;text-align:right;border-bottom:1px solid #cad4db;font-variant-numeric:tabular-nums}
    thead{background:#eef4f6}img{max-width:100%;height:auto}.scroll{overflow:auto}a{color:#145a85}
    summary{cursor:pointer;font-weight:600}details{margin:.8em 0}</style><main>
    <h1>Expected Υ unfolding precision with six azimuth bands</h1>
    <p>Barrel |Y| &lt; 1.4, 2016 post-VFP, 16.8068 fb⁻¹. The nominal Asimov comparison splits
    the two middle intervals of reconstructed Collins–Soper |φ*|/π at ⅜ and ⅝.
    The new edges are 0, ¼, ⅜, ½, ⅝, ¾, 1. Each configuration trains its signed cos θ*
    quantiles within each azimuth band on the same combined nominal Υ and DY MC mixture.
    The detector p<sub>T</sub> edges were fixed in the preceding study using a minimum observed count
    per p<sub>T</sub>–mass cell. This comparison uses the nominal expected yields. The simultaneous linearized fit
    floats all 48 pre-FSR helicity cross sections and profiles the nominal template statistical
    uncertainties, with the same fixed background model in both configurations.</p>
    <h2>Gains from splitting the middle bands</h2><p>Each number is the percentage reduction
    in the marginalized expected standard error, 100 × (1 − six-band error / four-band error).
    A positive value means improved precision. The table gives the median over the three
    resonances and three generator p<sub>T</sub> bins above 20 GeV. The figures give each bin.</p>"""]
    use = [i for i, (lo, hi) in enumerate(pt) if lo >= 20]
    h.append(table(["Polar bins", *TITLES, "Median ρ(σUL,H₂), 4φ", "Median ρ(σUL,H₂), 6φ"],
                   ([n, *(f"{np.median(g[:, use]):.1f}%" for g in gains[n]),
                     *(f"{np.median(r[:, use]):.3f}" for r in rho[n])] for n in POLAR)))
    h.append("""<p>The H₂ template is proportional to (1 − cos²θ*) cos(2φ*).
    The new boundaries separate the regions near its azimuthal minimum at |φ*|/π = ½
    from the regions near its zeros at ¼ and ¾. This supplies an extra shape constraint
    where the reconstructed sample has most of its expected events.</p>""")
    for n in POLAR:
        stem = f"expected_precision_c{n}"
        h.append(f'<p><a href="{stem}.pdf"><img src="{stem}.png" alt="Expected precision gains for {n} polar quantiles"></a></p>')
    h.append("""<h3>Independent signal MC halves</h3><p>The following table repeats the comparison using
    the symmetrized cross-product of the two signal MC halves for the response derivatives in the Fisher matrix.
    It suppresses apparent information from uncorrelated fluctuations in those derivatives.
    The numbers are median percentage reductions for helicity cross-section errors above 20 GeV.</p>""")
    h.append(table(["Polar bins", "H<sub>UL</sub>", "H₀", "H₁", "H₂"],
                   ([n, *(f"{np.median(split[n][:, use, i]):.1f}%" for i in range(4))] for n in POLAR)))
    fractions = defaultdict(float)
    for r in angle_rows:
        if int(r["nphi"]) == 6 and int(r["ncos"]) == 6 and float(r["pt_low"]) >= 20:
            fractions[(float(r["phi_low"]), float(r["phi_high"]))] += float(r["expected_yield"])
    total = sum(fractions.values())
    h.append("<h3>Nominal populations at reconstructed p<sub>T</sub> ≥ 20 GeV</h3>")
    h.append(table(["|φ*|/π", *[interval(*b) for b in sorted(fractions)]],
                   [["Expected share", *(f"{fractions[b]/total:.2%}" for b in sorted(fractions))]]))
    h.append("""<p>For a check of the polar quantiles, we train on one half of the MC and fill them
    using the other half. Each polar-bin yield is divided by the mean within its φ band.
    The table gives the median over the 190 physical cells of the RMS deviation from one.</p>""")
    h.append(table(["Polar bins", "Four φ bands", "Six φ bands"], heldout))
    h.extend(power_sections(layout_stats, angle_rows))
    (out / "expected_phi_split.html").write_text("\n".join(h + ["</main></html>"]))


if __name__ == "__main__":
    main()
