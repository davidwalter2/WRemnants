"""Summarize the two-category Upsilon fit with mW muon prefiring and luminosity."""
import argparse
import hashlib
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
from report_upsilon_vp import table

STATES = ("Y1S", "Y2S", "Y3S")
SLICES = ("dy2to10", "dy10to50")
SOURCES = ("native", "pairMuon", "allMuon")
PLOT = "dy_muon_prefiring"
SUMMARY = "prefiring_lumi_summary"


def plot_validation(report, path, out, args):
    hep.style.use(hep.style.ROOT)
    fig, (top, lower) = plt.subplots(2, 1, figsize=(9.0, 7.1), sharex=True,
                                    gridspec_kw={"height_ratios": [1.8, 1]})
    fig.subplots_adjust(hspace=.10, left=.14, bottom=.18, top=.85, right=.97)
    groups = ("barrel_low", "barrel_high", "forward")
    means = [report["samples"][sample]["results"][g]["mean_survival"]
             for sample in SLICES for g in groups]
    x = np.array([0, 1, 2, 3.5, 4.5, 5.5])
    for source, label, marker, color, offset in zip(
        SOURCES, ("Stored", "Two-muon map", "All loose muons"), ("o", "s", "^"),
        ("#495057", "#0072b2", "#cc5500"), (-.18, 0, .18)
    ):
        p = np.array([[100 * (1 - g[source][key]) for key in ("Nom", "SystDown", "SystUp")] for g in means])
        errors = np.stack([p[:, 0] - p.min(axis=1), p.max(axis=1) - p[:, 0]])
        top.errorbar(x + offset, p[:, 0], yerr=errors, color=color, marker=marker, ls="none", capsize=3, ms=6, label=label)
        if source != "native":
            delta = np.array([1.e4 * (g[source]["Nom"] - g["native"]["Nom"]) for g in means])
            lower.plot(x + offset, delta, marker=marker, color=color, ms=6, ls="none")
    lower.axhline(0, color=".5", lw=1, ls="--")
    for ax in (top, lower):
        ax.axvline(2.75, color=".75", ls=":", lw=1)
        ax.tick_params(labelsize=12)
    top.set_ylim(bottom=0)
    top.set_ylabel("Muon prefiring\nprobability [%]", fontsize=15)
    top.legend(loc="lower left", bbox_to_anchor=(0, 1.11), ncol=3, fontsize=12, frameon=False)
    for xp, text in ((1, "DY 2–10 GeV"), (4.5, "DY 10–50 GeV")):
        top.text(xp, 1.025, text, transform=top.get_xaxis_transform(), ha="center", fontsize=13)
    lower.set_ylabel("Survival difference\n" + r"[map $-$ stored, $10^{-4}$]")
    lower.yaxis.label.set_fontsize(13)
    lower.set_xticks(x, ["0–0.55", "0.55–1.25", "1.25–2.4"]*2)
    lower.set_xlabel(r"Reconstructed $|Y|$", fontsize=15)
    plot_tools.save_pdf_and_png(str(out), PLOT, fig)
    plt.close(fig)
    meta = {"validation_sha256": hashlib.sha256(path.read_bytes()).hexdigest(), "map_sha256": report["map_sha256"],
            "source_diff": source_diff([Path(__file__), REPO/"scripts/analysisTools/unfolding/validate_upsilon_muon_prefiring.py",
                                         REPO/"wremnants/upsilon_prefiring.py"])}
    logged_args = argparse.Namespace(**{k: str(v) if isinstance(v, Path) else v for k, v in vars(args).items()})
    output_tools.write_logfile(str(out), PLOT, args=logged_args, wd=str(REPO), meta_info=meta)


def projected_luminosity(rate, rate_cov, cov_lumi_pb, lumi_sd):
    """Project the local joint Gaussian onto each UL rate and its luminosity coordinate."""
    masks = np.arange(rate.size).reshape(rate.shape)[..., 0]
    def project(indices):
        indices = np.asarray(indices).ravel()
        value = float(rate.ravel()[indices].sum())
        variance = float(rate_cov[np.ix_(indices, indices)].sum())
        covariance = float(cov_lumi_pb[indices].sum())
        projected = covariance / lumi_sd
        if not variance > 0 or projected**2 > variance * (1 + 1.e-8):
            raise ValueError("Invalid covariance projection for luminosity")
        return dict(rate_pb=value, total_sd_pb=np.sqrt(variance),
                    conditional_sd_at_fixed_lumi_pb=np.sqrt(max(0., variance - projected**2)),
                    signed_shift_at_one_postfit_lumi_sd_pb=projected,
                    lumi_correlation=projected/np.sqrt(variance))
    result = {"by_resonance": {s: project(masks[i]) for i, s in enumerate(STATES)}, "combined": project(masks)}
    result["by_UL_bin"] = [[[project(k) for k in row] for row in rows] for rows in masks]
    return result


def read_fit(directory):
    fit = json.loads((directory/"masked_observed.json").read_text())["tests"]["observed"]
    result = {k: fit[k] for k in ("deviance", "ndof", "edm", "n_profiled_nuisances", "min_reco_mean",
                                   "nuisance_constraint_deviance", "dy_continuum")}
    result["pulls"] = {n["name"]: [n["pull"], n["postfit_error_in_prior_sigma"]] for n in fit["nuisance_pulls"]}
    with h5py.File(directory/"upsilon_masked.hdf5") as card, h5py.File(directory/"barrel_response.hdf5") as response, \
            h5py.File(directory/"barrel_observed.hdf5") as obs, h5py.File(directory/"fitresults_observed.hdf5") as native:
        model = card["upsilon"]
        lumi = float(model.attrs["luminosity_pb_inverse"])
        events = obs["observed"][:]
        cells = obs["detector_cells"][:]
        np.testing.assert_array_equal(response["data"][:], events)
        np.testing.assert_array_equal(response["detector_cells"][:], cells)
        np.testing.assert_equal(response.attrs["dy_vacuum_polarization"], model.attrs["dy_vacuum_polarization"])
        processes = json.loads(response.attrs["processes"])
        post_names = list(obs["processes"].asstr()[:])
        np.testing.assert_equal(sorted(processes), sorted(post_names))
        pre = response["nominal_pb"][:] * lumi
        post = obs["postfit_by_process"][:][[post_names.index(proc) for proc in processes]]
        for values, label in ((pre, "prefit"), (post, "postfit")):
            np.testing.assert_allclose(values.sum(axis=0), obs[label][:], atol=1.e-8)
        result["process_yields"] = {proc: dict(prefit=float(pre[i].sum()), postfit=float(post[i].sum()))
                                    for i, proc in enumerate(processes)}
        result.update(n_observed=int(events.sum()), n_reco=len(events), lumi_pb_inverse=lumi,
                      map_sha256=response.attrs["map_sha256"], dy_vp=json.loads(model.attrs["dy_vacuum_polarization"]))
        packed = ioutils.pickle_load_h5py(native["results"])
        np.testing.assert_allclose(2*packed["nllvalreduced"], result["deviance"])
        result["minimizer"] = packed.get("minimizer_status", {})
        result["n_free"] = len(model["names"])
        if "lumi" in result["pulls"]:
            p = packed["parms"].get()
            names = list(p.axes[0])
            li = names.index("lumi")
            ord_ = [names.index(n) for n in model["names"].asstr()[:]]
            cov = packed["cov"].get().values()
            sd = np.sqrt(cov[li, li])
            step = model["step_pb"][:].ravel()
            rate = obs["helicity_pb"][:]
            rate_cov = obs["helicity_covariance_pb2"][:]
            np.testing.assert_allclose(rate_cov, cov[np.ix_(ord_, ord_)]*np.outer(step,step), rtol=1.e-7, atol=1.e-8)
            np.testing.assert_allclose(result["pulls"]["lumi"], [p.values()[li], sd])
            factor = float(model.attrs["luminosity_uncertainty_factor"])
            np.testing.assert_allclose(card["hmeasured_response"].attrs["exposure_up"], factor)
            result["luminosity"] = dict(factor=factor, fitted_exposure_factor=factor**float(p.values()[li]),
                                        **projected_luminosity(rate, rate_cov, cov[ord_, li]*step, sd))
            result["gen_pt_edges_GeV"] = [float(x) if np.isfinite(x) else None for x in model["gen_pt_edges"][:]]
            result["gen_abs_y_edges"] = model["gen_absy_edges"][:].tolist()
    return result, events, cells


def html_report(out, report):
    v = report["dy_validation"]["samples"]
    old, new = report["fits"]["previous"], report["fits"]["updated"]
    lumi = new["luminosity"]
    page = ['<!doctype html><html lang="en"><meta charset="utf-8"><meta name="viewport" content="width=device-width">',
            '<title>Muon prefiring and luminosity in the Υ unfolding</title><style>body{font:16px/1.55 system-ui,sans-serif;max-width:66rem;margin:2rem auto;padding:0 1rem}'
            'table{border-collapse:collapse}td,th{padding:.28rem .6rem;text-align:right;border-bottom:1px solid #ccc}.scroll{overflow:auto}img{width:min(100%,47rem)}</style><main>',
            '<h1>Muon prefiring and luminosity in the Υ unfolding</h1>',
            f'<p>The combined observed fit uses {new["n_observed"]:,} candidates in {new["n_reco"]:,} detector bins '
            f'and {new["lumi_pb_inverse"]/1000:.3f} fb⁻¹ of 2016 post-VFP MuOnia data. Both fits include the SCETLib correction on low-mass DY.</p>',
            '<h2>DY validation</h2><p>The MC weight uses the sign of the generator weight, divided by the full signed input sum and multiplied by the sample cross section. '
            'The 10–50 GeV sample also carries its high-p<sub>T</sub> scale weight. The validation directly matches the stored sign-times-scale weight and event keys to the source NanoAOD.</p>']
    rows = []
    for s in SLICES:
        g = v[s]["results"]["fitted"]
        assert v[s]["sign_times_scale_matched_compact"]
        rows.append([s.replace("dy", "").replace("to", "–"), str(v[s]["input_files"]), f'{v[s]["compact_selected"]:,}',
                     f'{g["candidates"]:,}', *(f'{g["mean_survival"][k]["Nom"]:.7f}' for k in SOURCES)])
    page.append(table(["DY slice [GeV]", "Files", "Sign checks", "In fit", "Stored survival", "Pair map", "All loose muons"], rows))
    page.append('<p>The map uses both Kalman muons on the signal ALCARECO inputs and all loose muons in the v9 backgrounds. '
                'The 2016 mW prescription varies the plateau independently in 11 |η| bins and the localized chamber hotspot, '
                'and includes a coherent ±11% plateau variation. The plot bars show this systematic or the corresponding stored NanoAOD variation. '
                'The means include generator, SCETLib and ECAL weights. Signal ALCARECO has two selected muons and no ECAL prefiring weight.</p>')
    if check := report.get("signal_validation"):
        page.append(f'<p>The signal closure test compares reweighted events with all {check["endpoint_count"]} '
                    f'prefiring templates at the previously fitted helicities. Across {check["selected_matched_candidates"]:,} '
                    f'selected matched candidates and {check["bins"]:,} reconstructed bins, the largest absolute '
                    f'difference is {check["signal_max_endpoint_error_pb"]:.2g} pb per bin.</p>')
    page.append(f'<a href="{PLOT}.pdf"><img src="{PLOT}.png" alt="Muon prefiring validation by DY sample and reconstructed rapidity"></a>'
                f'<p><a href="{PLOT}.pdf">PDF</a> · <a href="{PLOT}.log">Provenance</a> · '
                f'<a href="{SUMMARY}.json">Fit and validation numbers</a></p>')
    page.append('<details><summary>DY prefiring variation endpoints</summary><p>Entries are mean survival probabilities. '
                'The statistical comparison moves all map regions coherently to compare with the single pair of stored branches. '
                'In the fit each map region has an independent statistical nuisance.</p>')
    rows = []
    for s in SLICES:
        for source in SOURCES:
            weights = v[s]["results"]["fitted"]["mean_survival"][source]
            rows.append([s, source, *(f'{weights[k]:.6f}' for k in ("StatDown", "StatUp", "SystDown", "SystUp"))])
    page.append(table(["DY sample", "Muon survival", "Stat down", "Stat up", "Syst down", "Syst up"], rows) + "</details>")
    page.append('<h2>Expected events in the fitted detector bins</h2>')
    rows = [[p, *(f'{m["process_yields"][p][stage]:,.1f}' for stage in ("prefit", "postfit") for m in (old,new))]
            for p in new["process_yields"]]
    page.append(table(["Process", "Previous prefit", "Updated prefit", "Previous postfit", "Updated postfit"], rows))
    page.append('<h2>Observed fit and nuisance pulls</h2>')
    rows = [[name, *(format(m[k], fmt) for m in (old,new))] for k, name, fmt in (
        ("deviance", "Saturated deviance including constraints", ",.2f"), ("ndof", "Degrees of freedom", ",d"),
        ("edm", "Estimated distance to minimum", ".2g"), ("n_free", "Free helicity parameters", "d"),
        ("n_profiled_nuisances", "Constrained nuisance parameters", "d"))]
    page.append(table(["Fit metric", "Previous", "Updated"], rows))
    names = sorted({n for fit in (old,new) for n in fit["pulls"] if "prefire" in n or n == "lumi"})
    rows = [[n, *(f'{m["pulls"][n][0]:+.3f} ± {m["pulls"][n][1]:.3f}' if n in m["pulls"] else "—" for m in (old,new))] for n in names]
    page.append(table(["Nuisance, in prior σ units", "Previous", "Updated"], rows))
    page.append(f'<h2>Luminosity and the unfolded rates</h2><p>The common luminosity nuisance multiplies all MC expectations in the measured channels by '
                f'{lumi["factor"]:.3f}<sup>θ</sup>, including the signal response at its fitted helicity cross sections. The masked channels report cross sections in pb. '
                'The table integrates σ<sub>UL</sub> × BR(μμ) across the measured generator p<sub>T</sub> and |Y| bins. '
                'For each rate the signed shift equals its covariance with θ divided by the fitted standard deviation of θ. '
                'Fixing θ removes the square of this shift from the marginal variance in the local Gaussian approximation.</p>')
    projections = {**lumi["by_resonance"], "Sum": lumi["combined"]}
    rows = [[s, f'{q["rate_pb"]:,.2f}', f'{q["total_sd_pb"]:.2f}', f'{q["conditional_sd_at_fixed_lumi_pb"]:.2f}',
             f'{q["signed_shift_at_one_postfit_lumi_sd_pb"]:+.2f}', f'{q["lumi_correlation"]:+.3f}'] for s,q in projections.items()]
    page.append(table(["Resonance", "Unfolded [pb]", "Total σ [pb]", "σ at fixed lumi [pb]", "Shift at +1σ lumi [pb]", "Correlation with lumi"], rows))
    if report.get("spectra_page"):
        page.append(f'<p><a href="{report["spectra_page"]}">Unfolded spectra and correlations across generator bins</a></p>')
    page.append("</main></html>")
    (out/(SUMMARY+".html")).write_text("\n".join(page)+"\n")


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--before", type=Path, default=Path(".upsilon_barrel/vp_model"))
    parser.add_argument("--after", type=Path, default=Path(".upsilon_barrel/prefire_lumi"))
    parser.add_argument("--outdir", type=Path, default=Path(".upsilon_barrel/prefire_lumi_outputs"))
    parser.add_argument("--signal-validation", type=Path, help="Signal response closure JSON at the fitted helicities")
    parser.add_argument("--link-spectra", action="store_true", help="Link the companion spectra/joint_unfolding.html report")
    args = parser.parse_args()
    path = args.after/"dy_map_validation.json"
    validation = json.loads(path.read_text())
    old, old_events, old_cells = read_fit(args.before)
    new, new_events, new_cells = read_fit(args.after)
    np.testing.assert_array_equal(old_events, new_events)
    np.testing.assert_array_equal(old_cells, new_cells)
    for key in ("process_yields", "dy_vp"):
        if set(old[key]) != set(new[key]):
            raise ValueError(f"Previous and updated fit differ in {key} keys")
    for key in ("map_sha256", "dy_vp", "ndof", "n_free", "lumi_pb_inverse"):
        np.testing.assert_equal(old[key], new[key], err_msg=key)
    if "luminosity" not in new:
        raise ValueError("Updated fit does not contain the common luminosity nuisance")
    info = dict(dy_validation=validation, fits=dict(previous=old, updated=new))
    if args.signal_validation:
        info["signal_validation"] = json.loads(args.signal_validation.read_text())
    if args.link_spectra:
        info["spectra_page"] = "spectra/joint_unfolding.html"
    args.outdir.mkdir(parents=True, exist_ok=True)
    plot_validation(validation, path, args.outdir, args)
    html_report(args.outdir, info)
    (args.outdir/(SUMMARY+".json")).write_text(json.dumps(info, indent=2, allow_nan=False)+"\n")


if __name__ == "__main__":
    main()
