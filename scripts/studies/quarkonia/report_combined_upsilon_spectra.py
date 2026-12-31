"""Report the correlated MuOnia and SingleMuon spectra from the saved combination."""

import argparse
import csv
import json
from pathlib import Path

import h5py
import numpy as np

from report_upsilon_phi_split import interval, table


LABELS = {"Y1S": "Υ(1S)", "Y2S": "Υ(2S)", "Y3S": "Υ(3S)", "DY": "DY"}
OBSERVABLES = ["σUL", "A₀", "A₁", "A₂"]


def report(work):
    summary = json.loads((work / "summary.json").read_text())
    out = work / "spectra/plots"
    out.mkdir(exist_ok=True, parents=True)
    with h5py.File(work / "observable_covariance.hdf5") as f:
        pt, y = f["gen_pt_edges"][:], f["gen_absy_edges"][:]
        names = f["resonances"].asstr()[:]
        comps = f["coefficients/components"].asstr()[:]
        pre, post = (f["coefficients/" + k][:] for k in ("prefit", "postfit"))
        err = np.sqrt(np.diag(f["coefficients/covariance"][:])).reshape(post.shape)
    with (out / "spectra.csv").open("w", newline="") as dest:
        writer = csv.writer(dest)
        writer.writerow(["process", "pt_low_GeV", "pt_high_GeV", "absY_low", "absY_high", "observable",
                         "unit", "model", "unfolded", "std", "model_pb_per_GeV", "unfolded_pb_per_GeV", "std_pb_per_GeV"])
        for s, p, r, j in np.ndindex(post.shape):
            vals = np.array([pre[s,p,r,j], post[s,p,r,j], err[s,p,r,j]])
            width = pt[p+1] - pt[p]
            density = vals / width if j == 0 and np.isfinite(width) else ["", "", ""]
            writer.writerow([names[s], pt[p], pt[p+1], y[r], y[r+1], comps[j], "pb" if j == 0 else "1", *vals, *density])

    shared_pt = [float("inf") if p is None else p for p in summary["common_pt_edges"]]
    input_rates = []
    for selection in ("muonia", "singlemu_aligned"):
        with h5py.File(work / selection / "spectra/observable_covariance.hdf5") as source:
            source_edges = source["gen_pt_edges"][:]
            np.testing.assert_array_equal(source["resonances"].asstr()[:], names)
            np.testing.assert_array_equal(source["gen_absy_edges"][:], y)
            indices = np.searchsorted(source_edges, shared_pt)
            np.testing.assert_array_equal(source_edges[indices], shared_pt)
            rates = np.stack([source["helicity/" + k][:, :, :, 0] for k in ("prefit", "postfit")])
            input_rates.append(np.stack([rates[:, :, lo:hi].sum(axis=2) for lo, hi in zip(indices[:-1], indices[1:])], axis=2))
    ratios = input_rates[1] / input_rates[0]
    consistency_rows = []
    for s, state in enumerate(names):
        row = [LABELS[state]]
        for ratio in ratios[:, s]:
            row.append(f"{ratio.min():.3f}–{ratio.max():.3f}")
        consistency_rows.append(row)
    comparison = []
    for row in summary["compatibility"]["sigmaUL_common_bins"]:
        i, j = row["common_pt_index"], row["rapidity_index"]
        comparison.append([LABELS[row["state"]], interval(shared_pt[i], shared_pt[i+1]), interval(y[j], y[j+1]),
                           f'{row["muonia_pb"]:.3f} ± {row["muonia_err_pb"]:.3f}',
                           f'{row["singlemu_pb"]:.3f} ± {row["singlemu_err_pb"]:.3f}',
                           f'{row["difference_pb"]:+.3f} ± {row["difference_err_pb"]:.3f}', f'{row["pull"]:+.2f}'])
    q = summary["compatibility"]["largest_marginal_pull"]
    i, j = q["common_pt_index"], q["rapidity_index"]
    chi, ndf, prob = (summary[k] for k in ("chi2", "dof", "p_value"))
    ptext = f"{prob:.3g}" if prob else "&lt; 10⁻³⁰⁰"
    rows = []
    for state in names:
        for iy, (lo, hi) in enumerate(zip(y[:-1], y[1:])):
            figures = [f"spectra_{state}_y{iy+1}_{obs}" for obs in comps]
            for stem in figures:
                for ext in (".png", ".pdf", ".log"):
                    if not (out / (stem + ext)).is_file():
                        raise FileNotFoundError(out / (stem + ext))
            rows.append([LABELS[state], interval(lo,hi), *[
                f'<a href="{stem}.pdf">PDF</a> · <a href="{stem}.png">PNG</a> · <a href="{stem}.log">log</a>' for stem in figures]])
    by_state = summary["compatibility"]["by_state"]
    weak = np.argwhere(abs(post[...,0]) <= err[...,0])
    sections = [
        '<!doctype html><meta charset="utf-8"><meta name="viewport" content="width=device-width"><title>Combined Υ and DY spectra</title>',
        '<style>body{font:16px/1.5 system-ui,sans-serif;max-width:68rem;margin:2rem auto;padding:0 1rem}table{border-collapse:collapse}th,td{padding:.3rem .65rem;border-bottom:1px solid #ccc;text-align:left}.scroll{overflow:auto}</style>',
        '<h1>MuOnia + SingleMuon unfolded spectra</h1>',
        '<p>2016 post-VFP · 13 TeV · 16.8 fb⁻¹ · pre-FSR · 8–12 GeV for DY</p>',
        f'<p><strong>The two input measurements disagree in the common bins.</strong> Their consistency test gives χ²/dof = {chi:.1f}/{ndf}. The quoted errors come from the input fits and their shared covariance. Interpret the combined spectra as diagnostic until the discrepancy is understood.</p>' if prob < 0.01 else '',
        '<p><a href="spectra.pdf">Combined spectra, 48 pages</a></p>',
        '<p>Individual selections on their own generator grids: <a href="muonia/spectra.pdf">MuOnia</a> · <a href="../261206_upsilon_singlemu_pt200/singlemu_unfolding.html">SingleMuon, 200 GeV muon cut</a>.</p>',
        '<p>The points show the combined unfolded data. The line uses the SingleMuon unconditional generator reference evaluated on the combined bin edges. For Υ it includes the dimuon branching fraction and the literature normalization. For DY it uses the production PDF and the vacuum-polarization correction. The lower panels give model / unfolded for the rate and model − unfolded for each angular coefficient.</p>',
        '<p>Finite bins show dσUL/dpT in pb/GeV. Below each axis the last bin gives the integral in pb, or the dimensionless angular coefficient, over the open interval.</p>',
        table(["Process", "|Y|", *OBSERVABLES], rows),
        '<h2>How the selections enter</h2>',
        f'<p>The combination uses {summary["n_observables"]} unfolded helicity cross sections to measure {summary["rank"]} rates and moments. MuOnia supplies the low-pT bins below {summary["singlemu_min_pt_GeV"]:g} GeV. The aligned SingleMuon fit floats its low-pT bin, whose integral extrapolates below the trigger acceptance. The combination uses its higher bins. Both selections constrain 32–38 and 38–48 GeV and the integral above 48 GeV. The finer intervals above 48 GeV come from SingleMuon. The combined generator edges in GeV are {", ".join(f"{p:g}" if np.isfinite(p) else "∞" for p in pt)}.</p>',
        f'<p>The generalized least-squares estimator combines the four additive helicity cross sections before forming Aᵢ = σᵢ/σUL. It uses both full postfit covariance matrices, a shared-event term from {summary["shared_data_events"]:,} matching data events, shared simulated-event statistics, and the common Gaussian auxiliary constraints. Both selections refer to the same integrated luminosity. Angular-coefficient errors use linear propagation of the joint covariance.</p>',
        '<p>The MuOnia acceptance above 48 GeV retains the simulated pT shape within its original open bin. The combined fit constrains the sum of the finer SingleMuon bins with this integral. A detector-level fit on a common fine truth grid could test this shape dependence.</p>',
        f'<h2>Compatibility of the selections</h2><p>The common-bin consistency test gives χ² = {chi:.1f} for {ndf} degrees of freedom (p = {ptext}). The largest individual helicity difference, expressed as MuOnia minus SingleMuon, is {q["pull"]:+.2f}σ for {LABELS[q["state"]]} {q["component"]}, pT {interval(shared_pt[i],shared_pt[i+1])} GeV, |Y| {interval(y[j],y[j+1])}.</p>',
        table(["Common intervals, all |Y|", "χ²", "dof", "p"], [[LABELS[s], f'{v["chi2"]:.1f}', str(v["dof"]), f'{v["p_value"]:.3g}'] for s,v in by_state.items()]),
        '<p>Each process row uses its marginal covariance. The full test also uses correlations across processes.</p>',
        '<p>The following ranges give the smallest and largest SingleMuon / MuOnia rate ratio across the nine shared pT–|Y| cells. The model column compares the original input predictions, and the data column compares the two unfolded measurements before combination.</p>',
        table(["Process", "Input model rate ratio", "Unfolded rate ratio"], consistency_rows),
        '<details><summary>Compare the two input rates in each shared cell</summary>' +
        table(["Process", "pT [GeV]", "|Y|", "MuOnia [pb]", "SingleMuon [pb]", "Difference [pb]", "Pull"], comparison) + '</details>',
        '<p>The reported errors condition on the input efficiency models. The MuOnia fit uses simulated dimuon trigger efficiencies. Its v9 DY simulation approximates the upstream AlCaReco isolation and track-quality selection using the available tracker information. SingleMuon uses simulated efficiency for the relaxed partner and extends the last calibrated trigger-leg bin above muon pT = 65 GeV or recoil uT = 100 GeV. '
        '<a href="../261206_upsilon_singlemu_pt200/muon_sf_coverage.html">SingleMuon efficiency coverage</a>.</p>',
    ]
    if len(weak):
        sections += [f'<p>In {len(weak)} cells the fitted σUL is within one standard deviation of zero. Treat the corresponding Aᵢ values and symmetric errors as weakly constrained.</p>',
                     '<details><summary>Show these cells</summary>' + table(["Process","pT [GeV]","|Y|","σUL ± error [pb]"],
                     [[LABELS[names[s]],interval(pt[p],pt[p+1]),interval(y[r],y[r+1]),f"{post[s,p,r,0]:.4g} ± {err[s,p,r,0]:.3g}"] for s,p,r in weak]) + '</details>']
    (out / "combined.html").write_text("\n".join(sections) + "\n")


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("work", type=Path)
    report(parser.parse_args().work)
