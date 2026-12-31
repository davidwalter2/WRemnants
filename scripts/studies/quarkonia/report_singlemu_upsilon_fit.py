"""Publish the checked single-muon-triggered unfolding and its generator-bin correlations."""
import argparse
import csv
import hashlib
import json
from pathlib import Path

import h5py
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import mplhep as hep
import numpy as np
from wums import output_tools, plot_tools

from plot_upsilon_unfolding import REPO, source_diff
from diagnose_upsilon_barrel import minimum_angular_density
from report_upsilon_joint_fit import matrix_plot, assemble
from report_upsilon_phi_split import interval, table


def report(fit, study):
    out = study / "plots"
    out.mkdir(parents=True, exist_ok=True)
    hep.style.use(hep.style.ROOT)
    src = study / "observable_covariance.hdf5"
    obs_test = json.loads((fit / "masked_observed.json").read_text())["tests"]["observed"]
    closure = json.loads((fit / "masked_asimov.json").read_text())["tests"]
    ident = json.loads((fit / "identifiability.json").read_text())
    with h5py.File(fit / "barrel_response.hdf5") as model:
        reco = model["reco_pt_edges"][:]
        lumi = model.attrs["luminosity_pb_inverse"]
        cap = model.attrs.get("lepton_pt_max_GeV", 60.)
        data = model["data"][:]
        sumw = lumi * model["nominal_pb"][:].sum(axis=0)
        sumw2 = lumi**2 * model["sumw2_pb2"][:].sum(axis=0)
        mass = model["reco_mass_edges"][:]
        cells = model["detector_cells"][:]
        cell = np.repeat(np.arange(len(cells)), np.diff(model["detector_cell_offsets"][:]))
        references = json.loads(model["quarkonium_generator_checks"].attrs["native_reference"])
        dy_high_moments = model["reference_dy_all_moments_pb"][..., 4:]
        turnon = []
        for state in ("Y1S", "Y2S", "Y3S", "DY"):
            if state == "DY":
                gen = model["reference_dy_gen_pt_band_ul_pb"][:]
                gen_edges = model["reference_dy_gen_pt_band_edges"][:-1]
            else:
                gen = np.asarray(references[state]["source_subbins_absy_rates_pb"])
                gen_edges = np.asarray(references[state]["source_subbins_pt_edges"][:-1], dtype=float)
            selected = model[f"response_diagnostics/{state}/selected_gen_pt_bands_pb"][0]
            bands = model[f"response_diagnostics/{state}/selected_gen_pt_band_edges"][:-1]
            first_hi = model["gen_pt_edges"][1]
            for iy in range(selected.shape[0]):
                turnon.append([state, iy+1,
                               f"{100*gen[gen_edges<25,iy].sum()/gen[gen_edges<first_hi,iy].sum():.2f}%",
                               f"{100*selected[iy,bands<25].sum()/selected[iy].sum():.2f}%",
                               f"{100*selected[iy,bands>=30].sum()/selected[iy].sum():.2f}%"])
    effective = sumw**2/(sumw+sumw2)
    cov_file = hashlib.sha256(src.read_bytes()).hexdigest()
    log_args = argparse.Namespace(fit=str(fit), study=str(study))
    meta = dict(input_sha256=cov_file, git_diff=source_diff([Path(__file__), Path(__file__).with_name("report_upsilon_joint_fit.py")]))
    names, labels = ("Y1S", "Y2S", "Y3S", "DY"), ("Υ(1S)", "Υ(2S)", "Υ(3S)", "DY")
    h = ['<!doctype html><meta charset="utf-8"><meta name="viewport" content="width=device-width"><title>Single-muon Υ and DY unfolding</title>',
         '<style>body{font:16px/1.5 system-ui,sans-serif;max-width:68rem;margin:2rem auto;padding:0 1rem}table{border-collapse:collapse}th,td{padding:.3rem .6rem;border-bottom:1px solid #ccc;text-align:right}.scroll{overflow:auto}</style>',
         '<h1>Single-muon Υ and DY unfolding</h1>']
    plots = []
    with h5py.File(src) as f:
        np.testing.assert_array_equal(f["resonances"].asstr()[:], names)
        pt, y = f["gen_pt_edges"][:], f["gen_absy_edges"][:]
        post = f["coefficients/postfit"][:]
        order = np.arange(post.size).reshape(post.shape).transpose(0, 2, 1, 3)
        comp_names = ["sigmaUL", "A0", "A1", "A2"]
        h.append(f"<p>The 2016 post-VFP SingleMuon sample contains {int(data.sum()):,} selected dimuons in {len(data):,} detector bins at {lumi/1000:.3f} fb⁻¹. The likelihood uses ten 200 MeV mass bins from 8.8 to 10.8 GeV. The continuum generator mass range is 8–12 GeV.</p>")
        h.append(f"<p>The trigger leg has 26 &lt; p<sub>T</sub> &lt; {cap:g} GeV and the loose partner has 3 &lt; p<sub>T</sub> &lt; {cap:g} GeV.</p>")
        if cap > 65:
            h.append("<p>The trigger-leg efficiency correction uses its final calibrated p<sub>T</sub> bin above 65 GeV and its final u<sub>T</sub> bin above 100 GeV. The reported fit errors are conditional on that extrapolation.</p>")
            for path, label in (("lepton_cap_observed_yields.pdf","Observed dimuons gained with the 200 GeV cut"),
                                ("cut_study/cut_comparison.html","Event yields and binning"),
                                ("lepton_pt_comparison.html","Common-bin comparison with the 60 GeV fit"),
                                ("muon_sf_coverage.html","Efficiency-map coverage")):
                if (out / path).is_file():
                    h.append(f'<p><a href="{path}">{label}</a></p>')
        h.append(f"<p>The generator p<sub>T</sub> intervals in GeV are {', '.join(interval(a,b) for a,b in zip(pt[:-1],pt[1:]))}. The first interval gets its single-muon information close to its upper edge. Its integral depends on the simulated within-bin spectrum below the trigger acceptance. The 2–10 GeV DY production also has a 10 GeV underlying Born cut. The upper selection limit on individual muon momenta limits the sensitivity in the open high-p<sub>T</sub> interval.</p>")
        h.append("<details><summary>Generator pT composition of the first bin, before and after selection</summary>")
        h.append(table(["Process", "|Y| bin", "Generated below 25 GeV", "Selected below 25 GeV", "Selected from 30 GeV up"], turnon) + "</details>")
        h.append(f"<p>All {post.size} generator helicities float in the same fit. The nominal profiled response rank is {ident['rank']}. Rabbit gives an observed deviance of {obs_test['deviance']:.2f} for {obs_test['ndof']} degrees of freedom and EDM {obs_test['edm']:.2g}. The largest pull in the signed-injection closure test is {closure['injectedAsimov']['max_abs_injection_pull']:.2g}.</p>")
        hs = np.zeros((*post.shape[:-1], 9))
        hs[..., :4] = f["helicity/postfit"][:]
        hs[-1, ..., 4:] = dy_high_moments
        hc = f["helicity/covariance"][:]
        rows = []
        sv = np.arange(post.size).reshape(post.shape)
        for idx in np.ndindex(post.shape[:-1]):
            minimum, derivative = minimum_angular_density(hs[idx])
            if minimum < 0:
                ix = sv[idx]
                err = np.sqrt(derivative[:4] @ hc[np.ix_(ix, ix)] @ derivative[:4])
                s, ip, iy = idx
                rows.append([labels[s], interval(pt[ip],pt[ip+1]), interval(y[iy],y[iy+1]),
                             f"{minimum:.3g}", f"{err:.3g}"])
        h.append(f"<p>The unconstrained central solution has a negative minimum angular density in {len(rows)} of {sv.size//4} generator cells.</p>")
        if rows:
            h.append("<details><summary>Cells with a negative fitted angular density</summary>")
            h.append(table(["Process", "pT [GeV]", "|Y|", "Minimum 4π dσ/dΩ [pb]", "Local error [pb]"], rows) + "</details>")
        h.append("<p>The fit profiles the finite-template statistical uncertainty (BB-lite), luminosity, prefiring, background normalizations, and the conditional DY theory variations. The nominal trigger-leg efficiency follows the validation histmaker. The relaxed probe uses the simulated efficiency. The prefit Υ spectra use native Pythia shapes normalized to the independent literature cross sections used in the original validation.</p>")
        h.append("<p>Both low-mass DY samples use the sign of the generator weight, the production PDF and the SCETLib vacuum-polarization correction. The 10–50 GeV sample uses the large-pT scale choice. DY outside the generator mass and rapidity window can migrate into the sample and contributes a separate feed-in template.</p>")
        h.append("<p>The quoted fit errors condition on the Pythia integration used to convert filtered Υ rates to inclusive rates. Its independent generator-integration covariance is stored with the response. Single-muon-specific mass calibration and probe-efficiency uncertainties remain to be evaluated.</p>")
        h.append('<h2>Unfolded spectra</h2><p>The finite bins show dσUL/dpT in pb/GeV. The open final bin shows its integral in pb below the axis. The tabulated rates are bin integrals and include the dimuon branching fraction for the resonances. The lower panels show model / unfolded for σUL and model − unfolded for A₀, A₁ and A₂. Error bars use the profiled covariance.</p>')
        ul = hs[...,0]
        ul_error = np.sqrt(hc.diagonal().reshape(post.shape)[...,0])
        weak = np.argwhere(abs(ul) <= ul_error)
        if len(weak):
            h.append("<p>In the following cells the fitted σUL lies within one standard deviation of zero. The ratio Hᵢ/σUL has an unstable denominator. Its symmetric error shows the local linear propagation only.</p>")
            h.append(table(["Process","pT [GeV]","|Y|","σUL [pb]"], [
                [labels[s], interval(pt[p],pt[p+1]), interval(y[iy],y[iy+1]),
                 f"{ul[s,p,iy]:.3f} ± {ul_error[s,p,iy]:.3f}"] for s,p,iy in weak]))
        rows = []
        for state, label in zip(names, labels):
            for j, (lo, hi) in enumerate(zip(y[:-1], y[1:])):
                stems = [f"spectra_{state}_y{j+1}_{comp}" for comp in comp_names]
                plots.extend(out / (stem + ".pdf") for stem in stems)
                rows.append([label, interval(lo, hi), *[f'<a href="{stem}.pdf">PDF</a>' for stem in stems]])
        h.append(table(["Process", "|Y|", "σUL", "A₀", "A₁", "A₂"], rows))
        h.append(f"<h2>Rate summed over pT ≥ {pt[1]:g} GeV and |Y| &lt; {y[-1]:g}</h2>")
        rate_summary = []
        for s, label in enumerate(labels):
            ix = sv[s,1:,:,0].ravel()
            rate_summary.append([label, f"{f['coefficients/prefit'][s,1:,:,0].sum():.3g}",
                                 f"{hs[s,1:,:,0].sum():.3g} ± {np.sqrt(hc[np.ix_(ix,ix)].sum()):.2g}"])
        h.append(table(["Process", "Model [pb]", "Unfolded [pb]"], rate_summary))
        h.append('<h2>Generator-bin correlations</h2>')
        links = []
        for basis, component, stem in (("helicity", None, "helicities"), ("coefficients", None, "rate_angles"), ("coefficients", 0, "rates")):
            cov = f[f"{basis}/covariance"][:]
            fig = matrix_plot(cov, order, pt, y, basis, component, labels)
            plot_tools.save_pdf_and_png(str(out), stem, fig)
            plt.close(fig)
            output_tools.write_logfile(str(out), stem, args=log_args, wd=str(REPO), meta_info=meta)
            links.append(f'<a href="{stem}.pdf">{stem.replace("_"," ")}</a>')
        h.append('<p>' + ' · '.join(links) + '</p>')
        pairs = []
        indices = np.indices(post.shape).reshape(4, -1)
        i, j = np.triu_indices(post.size, 1)
        same_state, same_pt, same_y, same_component = indices[:, i] == indices[:, j]
        for basis, components in (("helicity", ["σUL", "H₀", "H₁", "H₂"]),
                                  ("coefficients", ["σUL", "A₀", "A₁", "A₂"])):
            corr = f[f"{basis}/correlation"][:]
            for what, mask in (("within a generator cell", same_state & same_pt & same_y),
                               ("across pT, same observable", same_state & ~same_pt & same_y & same_component),
                               ("across processes", ~same_state),
                               ("across rapidity, same observable", same_state & same_pt & ~same_y & same_component)):
                k = np.flatnonzero(mask)[np.argmax(np.abs(corr[i[mask], j[mask]]))]
                cells_i = []
                for ix in (i[k], j[k]):
                    s, p, ybin, c = indices[:, ix]
                    cells_i.append(f"{labels[s]} {components[c]}, {interval(pt[p], pt[p+1])} GeV, |Y| {interval(y[ybin], y[ybin+1])}")
                pairs.append([basis, what, *cells_i, f"{corr[i[k],j[k]]:+.3f}"])
        h.append(table(["Basis", "Largest |ρ|", "First bin", "Second bin", "ρ"], pairs))
        with (out / "spectra.csv").open("w") as file:
            writer = csv.writer(file)
            writer.writerow(["process","pt_low","pt_high","absY_low","absY_high","observable","prefit","postfit","postfit_error"])
            prefit = f["coefficients/prefit"][:]
            errors = np.sqrt(f["coefficients/covariance"][:].diagonal().reshape(post.shape))
            for idx in np.ndindex(post.shape):
                s, p, j, comp = idx
                writer.writerow([names[s], pt[p], pt[p+1], y[j], y[j+1], comp_names[comp], prefit[idx], post[idx], errors[idx]])
    assemble(plots, out / "spectra.pdf")
    h.append('<p><a href="spectra.pdf">All spectra</a> · <a href="spectra.csv">Numerical results</a> · <a href="observable_covariance.hdf5">Full covariance and correlation matrices</a></p>')
    rows = []
    for lo, hi in zip(reco[:-1],reco[1:]):
        take = cells[cell, 3] == lo
        rows.append([interval(lo, hi), f"{data[take].sum():,.0f}", f"{sumw[take].sum():,.1f}", take.sum(), f"{effective[take].min():.1f}", (effective[take]<10).sum()])
    h.append('<h2>Reconstructed pT bins</h2><p>Expected statistical power is μ² / (μ + V<sub>MC</sub>), evaluated before the fit. Its minimum and the count below ten refer to individual reconstructed angle, mass and rapidity bins.</p>')
    h.append(table(["pT [GeV]", "Observed", "Prefit", "Bins", "Minimum power", "Bins below 10"], rows))
    with h5py.File(fit / "barrel_observed.hdf5") as result:
        np.testing.assert_equal(result["observed"][:], data)
        imass = cells[cell,5].astype(int)
        obs_m = np.bincount(imass, data)
        fit_m = np.bincount(imass, result["postfit"][:])
        dev_m = np.bincount(imass, result["deviance"][:])
    h.append("<h2>Postfit mass residuals</h2><p>Counts sum over pT, rapidity and angles. The deviance column sums the contributions of the original detector bins in each mass slice, including profiled template statistics.</p>")
    h.append(table(["Reconstructed mass [GeV]","Observed","Postfit","Postfit − observed","Deviance"], [
        [interval(mass[i],mass[i+1]), f"{obs_m[i]:,.0f}", f"{fit_m[i]:,.1f}",
         f"{fit_m[i]-obs_m[i]:+,.1f}", f"{dev_m[i]:.1f}"] for i in range(len(mass)-1)]))
    (out / "singlemu_unfolding.html").write_text("\n".join(h))


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("fit", type=Path)
    parser.add_argument("study", type=Path)
    args = parser.parse_args()
    report(args.fit, args.study)
