"""Expected statistics, migrations and fitted pT correlations for the 1:2 barrel Υ grid."""

import argparse
import csv
from hashlib import sha256
import json
from pathlib import Path

import h5py
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.ticker import NullLocator
import mplhep as hep
import numpy as np
from wums import output_tools, plot_tools

from plot_upsilon_unfolding import REPO, source_diff
from report_upsilon_phi_split import interval, table


def save(out, name, fig, args, inputs):
    plot_tools.save_pdf_and_png(str(out), name, fig)
    output_tools.write_logfile(str(out), name, args=args, wd=str(REPO), meta_info={
        "input_sha256": {str(p): sha256(p.read_bytes()).hexdigest() for p in inputs},
        "git_diff": source_diff([Path(__file__)]),
    })
    plt.close(fig)


def style_heatmap(ax):
    ax.xaxis.set_minor_locator(NullLocator())
    ax.yaxis.set_minor_locator(NullLocator())
    ax.tick_params(which="both", length=0, top=False, right=False, labelsize=10)


def migrations_plot(out, fractions, gen_edges, reco_edges, args, inputs):
    fig, ax = plt.subplots(figsize=(12, 5.4), layout="constrained")
    gen = [interval(a, b) for a, b in zip(gen_edges[:-1], gen_edges[1:])]
    reco = [interval(a, b) for a, b in zip(reco_edges[:-1], reco_edges[1:])]
    im = ax.imshow(fractions * 100, vmin=0, vmax=100, cmap="Blues", aspect="auto")
    for (g, r), val in np.ndenumerate(fractions * 100):
        if val >= .5:
            ax.text(r, g, f"{val:.0f}", ha="center", va="center", color="white" if val > 58 else "#172d42",
                    fontsize=10)
    ax.set_xticks(range(len(reco)), reco, rotation=35, ha="right", rotation_mode="anchor")
    ax.set_yticks(range(len(gen)), gen)
    ax.set_xlabel(r"Reconstructed dimuon $p_{\mathrm{T}}$ [GeV]", fontsize=13)
    ax.set_ylabel(r"Pre-FSR $\Upsilon(1S)$ $p_{\mathrm{T}}$ [GeV]", fontsize=13)
    ax.set_title("Migration of selected Υ(1S) signal", loc="left", fontsize=16)
    style_heatmap(ax)
    fig.colorbar(im, ax=ax, shrink=.82).set_label("Fraction of selected truth row [%]", fontsize=12)
    save(out, "selected_pt_migration", fig, args, inputs)


def neighbor_plot(out, corr, edges, args, inputs):
    fig, axs = plt.subplots(2, 2, figsize=(11.6, 5.9), sharex=True, sharey=True)
    fig.subplots_adjust(left=.09, right=.89, top=.85, bottom=.15, wspace=.12, hspace=.4)
    npt = len(edges) - 1
    ids = np.arange(3*npt*4).reshape(3, npt, 4)
    values = corr[ids[:, :-1, :], ids[:, 1:, :]]
    limit = max(.1, np.ceil(10*np.abs(values).max()) / 10)
    for k, (ax, title) in enumerate(zip(axs.flat, (r"$\sigma_{\mathrm{UL}}$", r"$A_0$", r"$A_1$", r"$A_2$"))):
        a = values[..., k]
        im = ax.imshow(a, aspect="auto", cmap="RdBu", vmin=-limit, vmax=limit)
        for (s, b), rho in np.ndenumerate(a):
            ax.text(b, s, f"{rho:.2f}", ha="center", va="center",
                    color="white" if abs(rho) > .64*limit else "#172d42", fontsize=9.5)
        ax.set_xticks(range(npt-1), [f"{v:g}" for v in edges[1:-1]])
        ax.set_yticks(range(3), ["Υ(1S)", "Υ(2S)", "Υ(3S)"])
        ax.set_title(title, fontsize=15)
        style_heatmap(ax)
    fig.colorbar(im, cax=fig.add_axes([.91, .2, .014, .56])).set_label("Correlation", fontsize=12)
    fig.text(.09, .94, "Expected correlation between neighboring generator bins", fontsize=16, weight="bold")
    fig.text(.49, .035, "Common pre-FSR transverse-momentum edge [GeV]", ha="center", fontsize=12)
    save(out, "neighbor_pt_correlations", fig, args, inputs)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("fit")
    parser.add_argument("study")
    args = parser.parse_args()
    fit, study = Path(args.fit), Path(args.study)
    out = study / "plots"
    out.mkdir(parents=True, exist_ok=True)
    hep.style.use(hep.style.ROOT)
    response = fit / "barrel_response.hdf5"
    spectrum = study / "signal_migration.npz"
    covariance = study / "expected_covariances.hdf5"
    model = json.loads((study / "expected_fit_checks.json").read_text())["new"]
    power = json.loads((study / "expected_power.json").read_text())["layouts"][0]
    with np.load(spectrum) as f:
        ge, re = f["gen_edges"], f["reco_edges"]
        selected, produced = f["selected_pb"], f["generated_pb"]
        fine_prod, fine_sel = f["fine_generated_pb"], f["fine_selected_pb"].sum(axis=2)
        below13 = f["fine_gen_edges"][1:] <= 13
    with h5py.File(response) as f:
        np.testing.assert_array_equal(ge, f["gen_pt_edges"][:])
        np.testing.assert_array_equal(re, np.unique(f["detector_cells"][:, 3:5]))
        np.testing.assert_allclose(produced, f["reference_ul_pb"][:], rtol=1e-12)
        derivative = f["response_per_pb"][:]
        signal = produced[:, :, None] * (derivative[:, :, 0, :] + (2/3)*derivative[:, :, 1, :])
        folded = signal.reshape(3, len(ge)-1, len(re)-1, -1).sum(axis=3)
        np.testing.assert_allclose(folded, selected, rtol=1e-11, atol=1e-10)
    with h5py.File(covariance) as f:
        np.testing.assert_array_equal(ge, f["new/gen_pt_edges"][:])
        corr = f["new/coefficients/correlation"][:]
        errors = np.sqrt(f["new/coefficients/covariance"][:].diagonal()).reshape(*produced.shape, 4)
    fractions = selected / selected.sum(axis=2, keepdims=True)
    migrations_plot(out, fractions[0], ge, re, args, [spectrum, response])
    neighbor_plot(out, corr, ge, args, [covariance])
    names = ("Υ(1S)", "Υ(2S)", "Υ(3S)")
    minbin = power["metrics"]["mc_neff"]["minimum_bin"]
    checks = model["coefficients"]["pt_ge_20"]
    worst = checks["worst_cross_pt"]
    def display_bin(entry):
        hi = np.inf if entry["pt_high"] is None else entry["pt_high"]
        return f'{entry["state"]} {entry["component"]} ({interval(entry["pt_low"],hi)} GeV)'
    h = ["""<!doctype html><html lang="en"><meta charset="utf-8"><meta name="viewport" content="width=device-width">
    <title>Υ unfolding with nine generator pT bins</title><style>
    body{font:16px/1.5 system-ui,sans-serif;max-width:72em;margin:2em auto;padding:0 1em;color:#192f41}
    h1,h2{line-height:1.2}h2{margin-top:1.7em}table{border-collapse:collapse}
    td,th{padding:.3em .65em;text-align:right;border-bottom:1px solid #cbd4db;font-variant-numeric:tabular-nums}
    thead{background:#eef4f6}img{max-width:100%;height:auto}.scroll{overflow:auto}a{color:#145a85}</style>
    <main><h1>Υ unfolding with nine generator p<sub>T</sub> bins</h1>
    <p>2016 post-VFP barrel, |Y| &lt; 1.4, 16.8068 fb⁻¹. The measured channel has 16 reconstructed p<sub>T</sub>
    bins, 10 dimuon mass bins (8.8–10.8 GeV), six folded |φ*|/π intervals (0, ¼, ⅜, ½, ⅝, ¾, 1)
    and six conditional signed cos θ* quantiles. The angular boundaries were retrained on nominal Υ + DY
    MC in each new detector cell. Three masked generator channels each contain nine p<sub>T</sub> bins
    and four helicity cross sections. The comparison uses nominal Asimov fits with fixed DY and
    profiled template statistics.</p>"""]
    def edges(e):
        return ", ".join(f"{x:g}" if np.isfinite(x) else "∞" for x in e)
    h.append(table(["Level", "p<sub>T</sub> edges (GeV)"],
                   [["Detector", edges(re)], ["Pre-FSR generator", edges(ge)]]))
    h.append(f"""<h2>Statistical power</h2><p>All {model["ndetector"]:,} measured bins pass ten effective MC
    events. The smallest effective count is {power["metrics"]["mc_neff"]["minimum"]:.2f}. The minimum
    expected yield is {power["metrics"]["expected_yield"]["minimum"]:.2f} events, and the minimum
    of μ²/(μ + V<sub>MC</sub>) is {power["metrics"]["combined"]["minimum"]:.2f}.
    All three minima occur at p<sub>T</sub> {interval(minbin["pt_low"], minbin["pt_high"])} GeV,
    mass {interval(minbin["mass_low"], minbin["mass_high"])} GeV, |φ*|/π from {minbin["phi_low"]:g}
    to {minbin["phi_high"]:g}, polar quantile {int(minbin["cos_quantile"])} (lowest signed cos θ*).
    N<sub>eff</sub> = μ²/V<sub>MC</sub> uses the total nominal prediction and the sum of squared MC weights.</p>
    <h2>Correlations and precision</h2><p>The whitened response has rank {model["rank"]} of {model["nparams"]}.
    Rabbit recovered the nominal and injected Asimov inputs. At pre-FSR p<sub>T</sub> ≥ 20 GeV,
    the largest absolute correlation across different p<sub>T</sub> bins in the rate and angular-coefficient basis
    is ρ = {worst["rho"]:.3f} between {display_bin(worst["first"])} and {display_bin(worst["second"])}.
    The figure gives the correlation across each edge for the same resonance and observable.</p>
    <a href="neighbor_pt_correlations.pdf"><img src="neighbor_pt_correlations.png" alt="Adjacent-pT correlations by resonance and angular coefficient"></a>""")
    h.append("<p>The table gives the expected relative rate uncertainty and absolute angular-coefficient uncertainties "
             "for the new bins. Each interval spans the three resonances.</p>")
    def span(vals, fmt):
        return f"{min(vals):{fmt}}–{max(vals):{fmt}}"
    rows = []
    for g, (lo, hi) in enumerate(zip(ge[:-1], ge[1:])):
        rows.append([interval(lo, hi), span(errors[:,g,0] / produced[:,g], ".2%"), *[
            span(errors[:,g,k], ".4f") for k in (1,2,3)]])
    h.append(table(["Gen p<sub>T</sub> (GeV)", "δσUL / σUL", "δA₀", "δA₁", "δA₂"], rows))
    with (study / "expected_common.csv").open() as f:
        common = list(csv.DictReader(f))
    h.append("""<p>To compare with the previous four-bin fit we sum the helicity cross sections
    and their full covariance over common intervals, then form the angular coefficients.
    The entries are new / previous expected errors, spanning the three resonances.</p>""")
    rows = []
    for lo, hi in ((20,26), (26,np.inf), (20,np.inf)):
        rows.append([interval(lo, hi), *[span([float(r["error_ratio"]) for r in common if float(r["pt_low"]) == lo
            and float(r["pt_high"]) == hi and r["component"] == k], ".3f") for k in ("UL", "A0", "A1", "A2")]])
    h.append(table(["Gen p<sub>T</sub> (GeV)", "σUL", "A₀", "A₁", "A₂"], rows))
    h.append("""<h2>Acceptance of the 0–20 GeV truth bin</h2>
    <p>The first parameter covers the full interval with one set of helicity cross sections. Its response averages
    over the nominal p<sub>T</sub> spectrum within that interval. The unfiltered truth sample provides the
    production fractions, and the matched detector simulation provides the selected fractions. The two fractions
    have separate denominators, both restricted to truth p<sub>T</sub> 0–20 GeV and |Y| &lt; 1.4.</p>""")
    prod_frac = fine_prod[:, below13].sum(axis=1) / produced[:,0]
    sel_frac = fine_sel[:, below13].sum(axis=1) / selected[:,0].sum(axis=1)
    h.append(table(["Resonance", "Produced below 13 GeV", "Selected from below 13 GeV", "Selected / produced, 0–20 GeV"],
                   ([n, f"{prod_frac[s]:.2%}", f"{sel_frac[s]:.3%}", f"{selected[s,0].sum()/produced[s,0]:.2%}"]
                    for s,n in enumerate(names))))
    h.append("""<p>The fit therefore constrains the first bin through the 13–20 GeV part of its spectrum.
    Interpreting the reported rate and angular coefficients over 0–20 GeV requires the simulated relation
    between the low- and high-efficiency regions. The quoted Asimov errors condition on this relation.</p>
    <h2>Migration of selected signal</h2><p>Each row sums to 100% before rounding. Colors include all
    selected events in the row. Labels show entries of at least 0.5%. The table gives the percentage retained
    inside the matching reconstructed p<sub>T</sub> interval for each resonance, conditional on selection.</p>
    <a href="selected_pt_migration.pdf"><img src="selected_pt_migration.png" alt="Selected Υ(1S) pT migration matrix"></a>""")
    retain = []
    for g, (lo, hi) in enumerate(zip(ge[:-1], ge[1:])):
        matching = (re[:-1] >= lo) & (re[1:] <= hi)
        retain.append([interval(lo, hi), *(f"{v:.1%}" for v in fractions[:,g,:][:,matching].sum(axis=1))])
    h.append(table(["Gen p<sub>T</sub> (GeV)", *names], retain))
    (out / "expected_pt_grid.html").write_text("\n".join(h + ["</main></html>"]))


if __name__ == "__main__":
    main()
