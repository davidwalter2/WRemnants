"""Compare the joint observed Upsilon fit with and without DY vacuum polarization."""

import argparse
import hashlib
from html import escape
import json
from pathlib import Path

import h5py
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import mplhep as hep
import numpy as np
from wums import ioutils, output_tools, plot_tools

from plot_upsilon_unfolding import REPO, source_diff


DY = ("DY2to10", "DY10to50")
STAGES = ("prefit", "postfit")
PLOT = "dy_vp_reco_mass"
SUMMARY = "dy_vp_summary"


def table(headers, rows):
    head = "".join(f"<th>{escape(value)}</th>" for value in headers)
    body = "".join("<tr>" + "".join(f"<td>{escape(value)}</td>" for value in row) + "</tr>" for row in rows)
    return f'<div class="scroll"><table><thead><tr>{head}</tr></thead><tbody>{body}</tbody></table></div>'


def check_common_inputs(before, after):
    """Require the same measured data, binning, signal response and non-DY templates."""
    processes = json.loads(before.attrs["processes"])
    np.testing.assert_array_equal(processes, json.loads(after.attrs["processes"]))
    for key in ("map_sha256", "n_phi_bins", "n_costheta_bins"):
        np.testing.assert_equal(before.attrs[key], after.attrs[key], err_msg=key)
    checked = []
    for key, dataset in before.items():
        if key in ("nominal_pb", "sumw2_pb2", "detector_systematics_pb"):
            continue
        if key == "response_per_pb":
            np.testing.assert_equal(dataset.shape, after[key].shape)
            for i in range(len(dataset)):
                np.testing.assert_array_equal(dataset[i], after[key][i], err_msg=key)
        else:
            np.testing.assert_array_equal(dataset[:], after[key][:], err_msg=key)
        checked.append(key)
    for key in ("nominal_pb", "sumw2_pb2"):
        for i, proc in enumerate(processes):
            if proc not in DY:
                np.testing.assert_array_equal(before[key][i], after[key][i], err_msg=f"{key}/{proc}")
        checked.append("non-DY " + key)
    syst = "detector_systematics_pb"
    np.testing.assert_equal(set(before[syst]), set(after[syst]))
    for proc, variations in before[syst].items():
        np.testing.assert_equal(set(variations), set(after[syst][proc]))
        if proc not in DY:
            for name, delta in variations.items():
                np.testing.assert_array_equal(delta[:], after[syst][proc][name][:], err_msg=f"{proc}/{name}")
    return checked + ["non-DY detector systematics"]


def load_fit(directory, response):
    diagnostics = json.loads((directory / "masked_observed.json").read_text())["tests"]["observed"]
    cells = response["detector_cells"][:]
    with h5py.File(directory / "angular_map.hdf5") as angular:
        edges = angular["mass_edges"][:]
        np.testing.assert_array_equal(cells, angular["cells"][:])
    with h5py.File(directory / "upsilon_masked.hdf5") as card:
        lumi = float(card["upsilon"].attrs["luminosity_pb_inverse"])
    pre = response["nominal_pb"][:] * lumi
    np.testing.assert_equal(response.attrs["n_phi_bins"] * response.attrs["n_costheta_bins"], 36)
    np.testing.assert_equal(pre.shape[1], 36 * len(cells))
    names = json.loads(response.attrs["processes"])
    with h5py.File(directory / "barrel_observed.hdf5") as fit:
        np.testing.assert_array_equal(fit["detector_cells"][:], cells)
        np.testing.assert_array_equal(fit["observed"][:], response["data"][:])
        np.testing.assert_allclose(pre.sum(axis=0), fit["prefit"][:], atol=1e-8)
        post = fit["postfit_by_process"][:]
        post_names = fit["processes"].asstr()[:].tolist()
        np.testing.assert_equal(sorted(post_names), sorted(names))
        np.testing.assert_allclose(post.sum(axis=0), fit["postfit"][:], atol=1e-8)
        constraint = float(fit["nuisance_constraint_deviance"][()])
        np.testing.assert_allclose(fit["deviance"][:].sum() + constraint, diagnostics["deviance"], rtol=1e-8)
    # Remove the two angular axes. Every remaining column corresponds to one detector cell.
    dy = np.stack([a[[n.index(proc) for proc in DY]].reshape(len(DY), len(cells), 36).sum(axis=2)
                   for a, n in ((pre, names), (post, post_names))])
    for i, stage in enumerate(STAGES):
        np.testing.assert_allclose(dy[i].sum(), diagnostics["dy_continuum"][stage + "_events"], rtol=1e-8)
    fit_summary = {k: diagnostics[k] for k in ("deviance", "ndof", "edm", "n_profiled_nuisances",
                                               "nuisance_constraint_deviance", "min_reco_mean", "dy_continuum")}
    fit_summary["n_free_helicities"] = int(np.size(diagnostics["helicity_pb"]))
    with h5py.File(directory / "fitresults_observed.hdf5") as native:
        result = ioutils.pickle_load_h5py(native["results"])
        np.testing.assert_allclose(result["edmval"], fit_summary["edm"])
        fit_summary["minimizer"] = result.get("minimizer_status", {})
    pulls = {v["name"]: v for v in diagnostics["nuisance_pulls"]}
    return lumi, edges, dy, fit_summary, pulls


def summarize(before_dir, after_dir):
    with h5py.File(before_dir / "barrel_response.hdf5") as before, h5py.File(after_dir / "barrel_response.hdf5") as after:
        checks = check_common_inputs(before, after)
        closure = before_dir.resolve() == after_dir.resolve()
        vp = json.loads(after.attrs["dy_vacuum_polarization"]) if "dy_vacuum_polarization" in after.attrs else None
        if not closure and ("dy_vacuum_polarization" in before.attrs or not vp):
            raise ValueError("The comparison requires an uncorrected baseline and a VP-tagged corrected response")
        cells = before["detector_cells"][:]
        y_edges = before["detector_absy_edges"][:]
        np.testing.assert_equal(len(y_edges), 4)
        observed = int(before["data"][:].sum())
        lumi, mass_edges, raw, fit_before, pulls_before = load_fit(before_dir, before)
        lumi_after, edges_after, vp_dy, fit_after, pulls_after = load_fit(after_dir, after)
    np.testing.assert_equal(lumi, lumi_after)
    np.testing.assert_array_equal(mass_edges, edges_after)
    np.testing.assert_equal(fit_before["ndof"], fit_after["ndof"])
    np.testing.assert_equal(set(pulls_before), set(pulls_after))
    runs = {"before": raw, "after": vp_dy}
    groups = []
    # Cell columns: category, |Y| lower/upper edges, pT lower/upper edges, mass index.
    m = cells[:, 5].astype(int)
    np.testing.assert_array_equal(m, cells[:, 5])
    np.testing.assert_array_equal(np.unique(m), np.arange(len(mass_edges) - 1))
    pair = cells[:, 1:3]
    np.testing.assert_array_equal(np.unique(pair, axis=0), np.column_stack((y_edges[:-1], y_edges[1:])))
    for lo, hi in zip(y_edges[:-1], y_edges[1:]):
        select = (pair[:, 0] == lo) & (pair[:, 1] == hi)
        group = {"abs_y": [float(lo), float(hi)]}
        for name, values in runs.items():
            spectra = values.sum(axis=1)
            group[name] = {stage: np.bincount(m[select], weights=s[select], minlength=len(mass_edges)-1).tolist()
                           for stage, s in zip(STAGES, spectra)}
        for stage in STAGES:
            denominator = np.array(group["before"][stage])
            if np.any(denominator <= 0):
                raise ValueError(f"Nonpositive {stage} reference DY yield for |Y| in {lo}–{hi}")
        group["after_over_before"] = {stage: (np.array(group["after"][stage]) / group["before"][stage]).tolist()
                                     for stage in STAGES}
        groups.append(group)
    yields = {}
    for i, proc in enumerate(DY):
        yields[proc] = {name: dict(zip(STAGES, values[:, i].sum(axis=-1).tolist())) for name, values in runs.items()}
    for name, values in runs.items():
        for i, stage in enumerate(STAGES):
            np.testing.assert_allclose(sum(sum(g[name][stage]) for g in groups), values[i].sum())
    audited = {}
    for proc in DY:
        path = after_dir / f"{proc.lower()}_validation.json"
        if path.is_file():
            v = json.loads(path.read_text())
            audited[proc] = {k: v[k] for k in ("shards", "selected", "variations")}
    pulls = [{"name": name, **{key: {k: v for k, v in run[name].items() if k != "name"}
                               for key, run in (("before", pulls_before), ("after", pulls_after))}}
             for name in sorted(pulls_before, key=lambda n: max(abs(pulls_before[n]["pull"]), abs(pulls_after[n]["pull"])), reverse=True)]
    return dict(closure=closure, luminosity_pb_inverse=lumi, observed_events=observed, detector_bins=len(cells)*36,
                dy_vacuum_polarization=vp, checked_identical=checks, mass_edges_GeV=mass_edges.tolist(), by_rapidity=groups,
                dy_process_yields=yields, fits={"before": fit_before, "after": fit_after}, pulls=pulls,
                validated_dy_inputs=audited)


def render(out, args, s):
    hep.style.use(hep.style.ROOT)
    fig, axes = plt.subplots(2, 1, sharex=True, figsize=(8, 7.6))
    fig.subplots_adjust(left=.16, right=.96, top=.90, bottom=.13, hspace=.14)
    edges = s["mass_edges_GeV"]
    centers = (np.array(edges[1:]) + edges[:-1])/2
    for ax, stage in zip(axes, STAGES):
        ax.axhline(1, color="0.62", lw=1, ls="--")
        for g, marker, color in zip(s["by_rapidity"], ("o", "s", "^"), ("#0072b2", "#d55e00", "#009e73")):
            lo, hi = g["abs_y"]
            ax.plot(centers, g["after_over_before"][stage], color=color, marker=marker, lw=1.5, ms=5,
                    label=fr"${lo:g} \leq |Y| < {hi:g}$")
        ax.set_ylabel(stage.capitalize() + " DY ratio", fontsize=15)
        ax.ticklabel_format(useOffset=False, style="plain")
        ax.tick_params(labelsize=12)
        ax.margins(y=.15)
    axes[0].legend(loc="best", ncol=1, fontsize=11, frameon=True)
    axes[0].set_title("DY continuum with / without vacuum polarization" if not s["closure"] else "DY continuum closure",
                      loc="left", fontsize=16, pad=12)
    axes[-1].set(xlim=(edges[0], edges[-1]), xlabel=r"Reconstructed $m_{\mu\mu}$ [GeV]")
    plot_tools.save_pdf_and_png(str(out), PLOT, fig)
    plt.close(fig)
    meta = {"source_diff": source_diff([Path(__file__)]), "input_sha256": {}}
    for label, directory in (("before", Path(args.before)), ("after", Path(args.after))):
        meta["input_sha256"][label] = {name: hashlib.sha256((directory / name).read_bytes()).hexdigest()
                                       for name in ("masked_observed.json", "fitresults_observed.hdf5", "barrel_observed.hdf5", "barrel_response.hdf5", "angular_map.hdf5")}
    output_tools.write_logfile(str(out), PLOT, args=args, wd=str(REPO), meta_info=meta)
    title = "Upsilon unfolding with DY vacuum polarization" if not s["closure"] else "Baseline-to-baseline closure"
    html = ['<!doctype html><html lang="en"><meta charset="utf-8"><meta name="viewport" content="width=device-width">',
            f'<title>{title}</title><style>body{{font:16px/1.5 system-ui;max-width:60rem;margin:2rem auto;padding:0 1rem}}'
            'table{border-collapse:collapse}td,th{padding:.25rem .7rem;text-align:right;border-bottom:1px solid #ccc}'
            '.scroll{overflow:auto}img{max-width:100%}</style><main>', f'<h1>{title}</h1>',
            f'<p>2016 post-VFP MuOnia, {s["luminosity_pb_inverse"]/1000:.2f} fb⁻¹ at 13 TeV. '
            f'The two fits use {s["observed_events"]:,} events in {s["detector_bins"]:,} bins. '
            'The table gives expected events for each generated DY mass slice across all three reconstructed rapidity intervals.</p>']
    if not s["closure"]:
        html.append('<p>The corrected model evaluates the SCETLib continuum photon weight at the pre-FSR dimuon mass. '
                    'Photon exchange dominates in the Υ window. Applying its squared-amplitude weight to all DY events '
                    'approximates the distinct photon–Z and Z contributions to within 0.002% for the inclusive unpolarized '
                    'SCETLib rate in each of the 8–10 and 10–15 GeV generator mass bins. '
                    'The postfit comparison includes nuisance profiling in each observed fit. '
                    '<a href="https://submit.mit.edu/~david_w/CMS/scetlib-cms/261117_ew-lowmass-shapes/report.html">'
                    'SCETLib neutral-current validation</a>.</p>')
    rows = [[proc, *(f'{p[run][stage]:,.0f}' for stage in STAGES for run in ("before", "after"))] for proc, p in s["dy_process_yields"].items()]
    rows.append(["Total DY", *(f'{s["fits"][run]["dy_continuum"][stage + "_events"]:,.0f}'
                               for stage in STAGES for run in ("before", "after"))])
    html.append(table(["DY sample", "Baseline prefit", "Corrected prefit", "Baseline postfit", "Corrected postfit"], rows))
    if not s["closure"]:
        fixed, corrected = (s["fits"][key] for key in ("before", "after"))
        shift = {stage: 100 * (corrected["dy_continuum"][stage + "_events"] /
                               fixed["dy_continuum"][stage + "_events"] - 1) for stage in STAGES}
        deviance_shift = corrected["deviance"] - fixed["deviance"]
        html.append(f'<p>The correction changes the total DY prediction by {shift["prefit"]:+.2f}% prefit '
                    f'and {shift["postfit"]:+.2f}% after profiling. The observed deviance changes by '
                    f'{deviance_shift:+.2f} at the same number of degrees of freedom.</p>')
    if s["validated_dy_inputs"]:
        html.append('<details><summary>Validated DY input samples</summary>' +
                    table(["DY sample", "Scan shards", "Selected candidates before fit binning", "Weight variations"],
                          ([proc, *(f'{row[k]:,}' for k in ("shards", "selected", "variations"))]
                           for proc, row in s["validated_dy_inputs"].items())) + '</details>')
    html.append(f'<h2>Reconstructed mass dependence</h2><a href="{PLOT}.pdf"><img src="{PLOT}.png" alt="DY yield ratios by reconstructed mass and rapidity"></a>')
    html.append('<p>Each point is the ratio of summed DY events in a 200 MeV mass bin across reconstructed p<sub>T</sub> and angles. '
                f'<a href="{PLOT}.pdf">PDF</a> · <a href="{PLOT}.log">Figure provenance</a> · '
                f'<a href="{SUMMARY}.json">Numerical results and all pulls</a></p>')
    metrics = [("Saturated deviance, including constraints", "deviance", ",.2f"), ("Degrees of freedom", "ndof", ",d"),
               ("Free helicity cross sections", "n_free_helicities", ",d"), ("Constrained nuisances", "n_profiled_nuisances", ",d"),
               ("Nuisance constraint deviance", "nuisance_constraint_deviance", ",.2f"), ("Estimated distance to minimum", "edm", ".2e")]
    metric_rows = [[label, *(format(s["fits"][run][key], fmt) for run in ("before", "after"))] for label, key, fmt in metrics]
    for label, key in (("Minimizer iterations", "nit"), ("Function evaluations", "nfev"), ("Minimizer return code", "status")):
        metric_rows.append([label, *(str(s["fits"][run]["minimizer"].get(key, "unavailable")) for run in ("before", "after"))])
    html.append('<h2>Observed fit</h2>' + table(["Fit metric", "Baseline", "Corrected"], metric_rows))
    html.append('<p>Rabbit uses the estimated distance to minimum to assess convergence. The minimizer return code records its stopping reason. '
                'Code 2 for the trust-exact fit means that its quadratic approximation failed to predict further improvement.</p>')
    if "minimum_cross_check" in s:
        check = s["minimum_cross_check"]
        html.append(f'<p>An independent minimization returned status {int(check["alternate_status"])} '
                    f'and an estimated distance to minimum of {check["alternate_edm"]:.2g}. '
                    f'The largest parameter shift was {check["max_parameter_shift_postfit_sigma"]:.2g} '
                    f'times its postfit uncertainty.</p>')
    html.append('<h3>Largest nuisance pulls</h3><p>Ranked by the larger absolute pull in the two fits, in units of the prior standard deviation.</p>')
    html.append(table(["Nuisance", "Baseline pull ± error", "Corrected pull ± error"],
                      ([x["name"], *(f'{x[run]["pull"]:+.2f} ± {x[run]["postfit_error_in_prior_sigma"]:.2f}'
                                              for run in ("before", "after"))] for x in s["pulls"][:8])))
    html.append("</main></html>")
    (out / (SUMMARY + ".json")).write_text(json.dumps(s, indent=2, allow_nan=False) + "\n")
    (out / (SUMMARY + ".html")).write_text("\n".join(html) + "\n")


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--before", default=".upsilon_barrel/refined_full")
    parser.add_argument("--after", default=".upsilon_barrel/vp_model")
    parser.add_argument("--outdir", default=".upsilon_barrel/vp_effects")
    parser.add_argument("--minimum-check", help="JSON comparison of an independent minimization on the same card")
    args = parser.parse_args()
    result = summarize(Path(args.before), Path(args.after))
    if args.minimum_check:
        result["minimum_cross_check"] = json.loads(Path(args.minimum_check).read_text())
    out = Path(args.outdir)
    out.mkdir(parents=True, exist_ok=True)
    render(out, args, result)


if __name__ == "__main__":
    main()
