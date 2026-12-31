"""Compare folded |phi| bands to the shifted signed-phi barrel measurement."""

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
from rabbit import io_tools
from wums import output_tools, plot_tools

from diagnose_upsilon_barrel import density_matrices
from plot_upsilon_unfolding import REPO, source_diff
from wremnants.upsilon_quantiles import AngularMap
from wremnants.upsilon_samples import LUMINOSITY_FB


def pt_label(lo, hi):
    return f"{lo:g}–{hi:g}" if np.isfinite(hi) else f"≥{lo:g}"


def fit_observables(values, covariance):
    """Marginal errors, two same-cell rate correlations, and spin positivity."""
    np.testing.assert_allclose(covariance.T, covariance, rtol=1e-10, atol=1e-12)
    np.linalg.cholesky(covariance)
    errors = np.sqrt(np.diag(covariance)).reshape(values.shape)
    rate, h2 = values[..., 0], values[..., 3]
    if np.any(rate == 0):
        raise ValueError("Found a zero total rate in the coefficient mapping")
    idx = np.arange(rate.size).reshape(rate.shape) * values.shape[-1]
    cov = covariance[idx, idx + 3]
    var_u, var_2 = errors[..., 0]**2, errors[..., 3]**2
    rho_helicity = cov / np.sqrt(var_u * var_2)
    a2 = h2 / rate
    cov_ratio = (cov - a2 * var_u) / rate
    var_ratio = (var_2 - 2 * a2 * cov + a2**2 * var_u) / rate**2
    rho_ratio = cov_ratio / np.sqrt(var_u * var_ratio)
    eigenvalues = np.linalg.eigvalsh(density_matrices(values.reshape(-1, 4)))
    return {
        "error_pb": errors, "rho_UL_H2": rho_helicity, "rho_UL_A2": rho_ratio,
        "A2": a2, "A2_error": np.sqrt(var_ratio),
        "nonphysical_bins": np.argwhere(eigenvalues[:, 0].reshape(rate.shape) < 0),
        "negative_rates": int(np.sum(rate < 0)),
    }


def expected_covariance(response, nominal_pb, sumw2_pb2):
    """Inverse Poisson Fisher matrix with the profiled nominal detector MC variances."""
    derivatives = response.reshape(-1, response.shape[-1])
    variance = nominal_pb.ravel() / (1000 * LUMINOSITY_FB) + sumw2_pb2.ravel()
    return np.linalg.inv((derivatives / variance) @ derivatives.T)


def read_layout(directory):
    with h5py.File(directory / "barrel_response.hdf5") as response:
        edges = response["gen_pt_edges"][:]
        cells = response["detector_cells"][:]
        legacy_size = response.attrs.get("nquantiles")
        ncos = response.attrs.get("n_costheta_bins", legacy_size)
        nphi = response.attrs.get("n_phi_bins", legacy_size)
        shape = (len(cells), ncos, nphi)
        counts = response["data"][:].reshape(shape)
        components = response["nominal_pb"][:].reshape(-1, *shape)
        pt20 = cells[:, 3] >= 20
        fractions = components[:, pt20].sum(axis=(0, 1, 2))
        data_bands = counts[pt20].sum(axis=(0, 1))
        nominal_mc = components.sum(axis=0)
        variances = response["sumw2_pb2"][:].reshape(-1, *shape)
        matrix = response["response_per_pb"][:]
        cell_response = matrix.reshape(*matrix.shape[:-1], *shape).sum(axis=(-2, -1))
        map_hash = response.attrs["map_sha256"]
    map_file = directory / "angular_map.hdf5"
    if hashlib.sha256(map_file.read_bytes()).hexdigest() != map_hash:
        raise ValueError(f"{map_file} does not match the fit response")
    with h5py.File(map_file) as mapping:
        np.testing.assert_array_equal(mapping["cells"], cells)
        np.testing.assert_array_equal(mapping["data_counts"], counts.sum(axis=(1, 2)))
        validation = mapping["heldout_quantile_pb"][:]
        np.testing.assert_array_equal(validation.shape, shape)
    # Flatness is defined conditional on the actual population of each phi band.
    band_rms = np.sqrt(np.mean((validation / validation.mean(axis=1, keepdims=True) - 1)**2, axis=1))
    with h5py.File(directory / "barrel_observed.hdf5") as f:
        np.testing.assert_array_equal(f["observed"], counts.ravel())
        np.testing.assert_array_equal(f["gen_pt_edges"], edges)
        reference, central = f["reference_pb"][:], f["helicity_pb"][:]
        observed = fit_observables(central, f["helicity_covariance_pb2"][:])
    with h5py.File(directory / "fitresults_asimov.hdf5") as f:
        fit = io_tools.get_fitresult(f, "nominalAsimov")["mappings"]["CompositeMapping"]
        if list(fit["channels"]) != [f"Select Y{s}S_masked" for s in (1, 2, 3)]:
            raise ValueError("Expected three state-ordered generator channels")
        asimov = np.stack([ch["hist_postfit_inclusive"].get().values() for ch in fit["channels"].values()])
        np.testing.assert_allclose(asimov, reference, rtol=1e-9, atol=1e-10)
        fit_cov = fit["hist_postfit_inclusive_cov"].get().values()
        expected = fit_observables(asimov, fit_cov)
        fisher_cov = expected_covariance(matrix, nominal_mc, variances.sum(axis=0))
        std = np.sqrt(fit_cov.diagonal())
        np.testing.assert_allclose((fisher_cov - fit_cov) / np.outer(std, std), 0, atol=1e-8)
        np.testing.assert_allclose(expected["rho_UL_H2"], expected["rho_UL_A2"], atol=1e-10)
    response_diag = json.loads((directory / "barrel_response.json").read_text())["generator_grid_trials"][0]
    closure = json.loads((directory / "masked_asimov.json").read_text())["tests"]
    np.testing.assert_allclose(expected["error_pb"], closure["nominalAsimov"]["error_pb"], rtol=1e-8)
    observed_fit = json.loads((directory / "masked_observed.json").read_text())["tests"]["observed"]
    neff = np.square(nominal_mc) / variances.sum(axis=0)
    metrics = dict(
        ncos=int(ncos), nphi=int(nphi),
        expected=expected, observed=observed, condition=response_diag["condition"],
        rank=response_diag["rank"], split_fraction=response_diag["split_fraction"],
        closure_pulls=[closure[k]["max_abs_injection_pull"] for k in ("nominalAsimov", "injectedAsimov")],
        data=int(counts.sum()), nbin=int(counts.size), minimum_data_bin=int(counts.min()),
        minimum_data_cell=int(counts.sum(axis=(1, 2)).min()), empty_data_bins=int(np.sum(counts == 0)),
        data_bins_lt5=int(np.sum(counts < 5)), data_bins_lt10=int(np.sum(counts < 10)),
        data_p01=float(np.quantile(counts, 0.01)), mc_neff_min=float(neff.min()),
        mc_neff_p01=float(np.quantile(neff, 0.01)), mc_neff_lt50=int(np.sum(neff < 50)),
        mc_pt20_phi_fractions=fractions / fractions.sum(), min_nominal_pb=float(nominal_mc.min()),
        data_pt20_phi_fractions=data_bands / data_bands.sum(), min_data_angular_bin_pt20=int(counts[pt20].min()),
        median_conditional_holdout_rms=float(np.median(band_rms)),
        max_conditional_holdout_rms=float(band_rms.max()), deviance=observed_fit["deviance"], ndf=observed_fit["ndof"],
    )
    integrated = (edges, cells, reference, counts.sum(axis=(1, 2)), components.sum(axis=(2, 3)),
                  variances.sum(axis=(2, 3)), cell_response)
    return integrated, metrics


def check_folded_mapping(directory):
    mapping = AngularMap.load(directory / "angular_map.hdf5")
    # Probe both sides of every band edge in every physical pT-mass cell.
    eps = 1e-9
    f = np.sort(np.r_[0, 1, np.arange(1, 4) / 4 - eps, np.arange(1, 4) / 4 + eps])
    absolute_phi = f[None, None, :] * np.pi
    expected = np.minimum((4 * f).astype(int), 3)
    c = np.linspace(-1, 1, 65)[None, :, None]
    cell = mapping.cells
    massidx = cell[:, 5].astype(int)
    mass = (mapping.mass_edges[massidx] + mapping.mass_edges[massidx + 1]) / 2
    coords = [x[:, None, None] for x in (cell[:, 0], cell[:, 3] + .01, (cell[:, 1] + cell[:, 2])/2, mass)]
    pos, qpos, phi = mapping.indices(*coords, c, absolute_phi)
    neg, qneg, mirrored = mapping.indices(*coords, c, -absolute_phi)
    np.testing.assert_array_equal(pos, np.broadcast_to(np.arange(len(cell))[:, None, None], pos.shape))
    np.testing.assert_array_equal(pos, neg)
    np.testing.assert_array_equal(mirrored, np.broadcast_to(expected, pos.shape))
    np.testing.assert_array_equal(mirrored, phi)
    np.testing.assert_array_equal(qpos, qneg)
    np.testing.assert_array_equal(qpos[:, 0, :], 0)
    np.testing.assert_array_equal(qpos[:, -1, :], mapping.n_costheta_bins - 1)
    if np.any(np.diff(qpos, axis=1) < 0):
        raise ValueError("Nonmonotone signed-cosine quartiles")


def draw(out, args, results, edges):
    old, new = results
    labels = [pt_label(lo, hi) for lo, hi in zip(edges, edges[1:])]
    hep.style.use(hep.style.ROOT)
    plt.rcParams.update({"axes.labelsize": 13, "xtick.labelsize": 12, "ytick.labelsize": 12})
    fig, axes = plt.subplots(2, 2, figsize=(10.5, 7), sharex=True, layout="constrained")
    for i, (marker, color) in enumerate(zip(("o", "s", "^"), ("#18456c", "#b04b10", "#008065"))):
        x = np.arange(len(labels)) + (i - 1) * .11
        style = dict(color=color, marker=marker, lw=1.25, ms=6, label=f"Υ({i+1}S)")
        for ax, j in zip(axes[0], (2, 3)):
            ratio = new["expected"]["error_pb"][i, :, j] / old["expected"]["error_pb"][i, :, j]
            ax.plot(x, ratio, **style)
        for ax, stage, label in ((axes[1, 0], "expected", "rho_UL_H2"),
                                 (axes[1, 1], "observed", "rho_UL_A2")):
            ax.plot(x, new[stage][label][i] - old[stage][label][i], **style)
    for ax, title in zip(axes.flat, (
        r"Expected $H_1$ uncertainty", r"Expected $H_2$ uncertainty",
        r"Expected $\rho(H_{\rm UL},H_2)$", r"Observed $\rho(\sigma_{\rm UL},A_2)$",
    )):
        ax.set_title(title, fontsize=15, loc="left")
        ax.set_xticks(range(len(labels)), labels)
        ax.grid(axis="y", alpha=.2)
    for ax in axes[0]:
        ax.set_ylabel("Folded / shifted")
        ax.axhline(1, color="0.5", ls="--", lw=1)
    for ax in axes[1]:
        ax.set_ylabel("Folded − shifted")
        ax.axhline(0, color="0.5", ls="--", lw=1)
        ax.set_xlabel(r"Pre-FSR $p_{\rm T}$ [GeV]")
    axes[0, 0].legend(fontsize=10, frameon=False, ncol=3)
    fig.suptitle(r"Barrel $|Y| < 1.4$  ·  Folded $|\phi^*|$ bands vs. shifted signed-$\phi^*$ quantiles",
                 fontsize=17)
    name = "folded_comparison"
    plot_tools.save_pdf_and_png(str(out), name, fig)
    hashes = {str(p): hashlib.sha256(p.read_bytes()).hexdigest()
              for d in (Path(args.shifted), Path(args.folded))
              for p in (d/"barrel_response.hdf5", d/"barrel_observed.hdf5", d/"fitresults_asimov.hdf5")}
    output_tools.write_logfile(str(out), name, args=args, wd=str(REPO),
                               meta_info={"git_diff": source_diff([Path(__file__)]), "fit/response SHA256": hashes})
    plt.close(fig)


def report(out, shifted, folded, edges):
    def pairs(stage, quantity, state, b):
        return " → ".join(f"{d[stage][quantity][state,b]:.3f}" for d in (shifted, folded))

    title = "Υ barrel unfolding with four folded azimuth bins"
    h = ['<!doctype html><html lang="en"><meta charset="utf-8"><meta name="viewport" content="width=device-width">',
         f'<title>{title}</title><style>body{{font:16px/1.5 system-ui,sans-serif;max-width:65em;margin:2em auto;padding:0 1em}}'
         'th,td{padding:.32em .75em;text-align:right;border-bottom:1px solid #ddd;font-variant-numeric:tabular-nums}'
         'td:first-child,th:first-child{text-align:left}table{border-collapse:collapse}a{color:#18538a}'
         'img{max-width:100%;height:auto}section{overflow:auto}</style>', f'<main><h1>{title}</h1>',
         '<p>2016 post-VFP MuOnia, 16.8 fb⁻¹ at 13 TeV. Each of the 190 barrel p<sub>T</sub>–mass cells has four '
         'fixed bins of |φ*|/π with edges 0, ¼, ½, ¾ and 1. Each band has four signed cos θ* quartiles trained '
         'on all nominal signal and DY simulation for that cell. The generator template weights use physical Collins–Soper angles. '
         'The comparison uses the same events and generator grid as the previous signed-φ* quantiles shifted by π/4. '
         '<a href="folded_angular_bins.pdf">Angular bin boundaries and occupancies near Υ(1S), reconstructed p<sub>T</sub> 20–20.5 GeV</a></p>',
         '<h2>Observed spectra and joint postfit matrices</h2><p>Each resonance plot shows the prefit model and unfolded '
         'data for the rate and three angular coefficients. σ<sub>UL</sub> includes the dimuon branching fraction and is integrated '
         'over each pre-FSR p<sub>T</sub> bin. A<sub>i</sub> = H<sub>i</sub>/H<sub>UL</sub>. '
         'The fit floats 48 cross sections with data and finite detector-template statistics and fixed DY and feed-in.</p>',
         '<p>' + ' · '.join(f'<a href="spectra_Y{i}S.pdf">Υ({i}S) spectra</a>' for i in (1, 2, 3)) + '</p>',
         '<p>' + ' · '.join(f'<a href="postfit_{basis}_{kind}.pdf">{name} {kind}</a>' for
              basis, name in (("coefficients", "Rate and coefficient"), ("helicity", "Helicity")) for kind in ("covariance", "correlation")) + '</p>',
         '<h2>Precision and correlations</h2><p>Expected comparisons use the marginal masked covariance at the nominal isotropic '
         'Asimov observation. Observed comparisons use each fit’s covariance at its own data optimum, with first derivatives for '
         'the coefficient ratios. At the isotropic reference H₂ is zero, so the expected rate–A₂ correlation equals the '
         'expected rate–H₂ correlation.</p><a href="folded_comparison.pdf"><img width="900" src="folded_comparison.png" '
         'alt="Changes in expected H1 and H2 uncertainties and in expected and observed rate–spin correlations"></a>',
         '<p>Uncertainty ratios divide the folded result by the shifted result. Correlation entries read shifted → folded.</p>',
         '<section><table><thead><tr><th>State</th><th>p<sub>T</sub> [GeV]</th><th>Expected H₁ error ratio</th>'
         '<th>Expected H₂ error ratio</th><th>Expected ρ(H<sub>UL</sub>,H₂)</th><th>Observed ρ(H<sub>UL</sub>,H₂)</th>'
         '<th>Observed ρ(σ<sub>UL</sub>,A₂)</th></tr></thead><tbody>']
    ratios = folded["expected"]["error_pb"] / shifted["expected"]["error_pb"]
    for i, b in np.ndindex(ratios.shape[:2]):
        h.append(f'<tr><td>Υ({i+1}S)</td><td>{pt_label(edges[b],edges[b+1])}</td><td>{ratios[i,b,2]:.3f}</td>'
                 f'<td>{ratios[i,b,3]:.3f}</td><td>{pairs("expected","rho_UL_H2",i,b)}</td>'
                 f'<td>{pairs("observed","rho_UL_H2",i,b)}</td><td>{pairs("observed","rho_UL_A2",i,b)}</td></tr>')
    b20 = list(edges[:-1]).index(20)
    target = ratios[:, b20]
    rho_old = shifted["observed"]["rho_UL_A2"][:, b20]
    rho_new = folded["observed"]["rho_UL_A2"][:, b20]
    h.extend(['</tbody></table></section>',
              f'<p>In the {pt_label(edges[b20], edges[b20+1])} GeV bin, the folded-to-shifted '
              f'expected error ratios span {target[:,2].min():.3f}–{target[:,2].max():.3f} for H₁ and '
              f'{target[:,3].min():.3f}–{target[:,3].max():.3f} for H₂. '
              f'The median observed rate–A₂ correlation over the three resonances moves from '
              f'{np.median(rho_old):+.3f} to {np.median(rho_new):+.3f}. '
              '<a href="../261130_upsilon_angular_coefficients/angular_coefficients.html">Previous shifted fit</a></p>'])
    h.append(f'<h2>Observed A₂ at {pt_label(edges[b20],edges[b20+1])} GeV</h2>'
             '<p>Both layouts fit the same data. The uncertainties describe each fit separately. '
             'A significance for their difference requires their joint covariance.</p>'
             '<section><table><thead><tr><th>Resonance</th><th>Shifted A₂</th><th>Folded A₂</th></tr></thead><tbody>')
    for state in range(len(target)):
        entries = [f'{obs["A2"][state,b20]:+.3f} ± {obs["A2_error"][state,b20]:.3f}'
                   for obs in (shifted["observed"], folded["observed"])]
        h.append(f'<tr><td>Υ({state+1}S)</td><td>{entries[0]}</td><td>{entries[1]}</td></tr>')
    h.extend(['</tbody></table></section><h2>Detector response and closure</h2>',
              '<section><table><thead><tr><th>Diagnostic</th><th>Shifted</th><th>Folded</th></tr></thead><tbody>'])
    for label, field, fmt in (
        ("Total data candidates", "data", ",d"), ("Smallest pT–mass cell", "minimum_data_cell", "d"),
        ("Smallest angular data bin", "minimum_data_bin", "d"), ("Empty angular data bins", "empty_data_bins", "d"),
        ("Signal-response rank (48 columns)", "rank", "d"), ("Normalized design condition number", "condition", ".2f"),
        ("Largest relative template change between MC halves", "split_fraction", ".2%"),
        ("Median within-band held-out polar quartile RMS", "median_conditional_holdout_rms", ".2%"),
        ("Observed deviance", "deviance", ",.1f"), ("Degrees of freedom", "ndf", ",d"),
    ):
        h.append(f'<tr><td>{label}</td>' + ''.join(f'<td>{d[field]:{fmt}}</td>' for d in (shifted, folded)) + '</tr>')
    bands = ", ".join(f'{x:.1%}' for x in folded["mc_pt20_phi_fractions"])
    data_bands = ", ".join(f'{x:.1%}' for x in folded["data_pt20_phi_fractions"])
    h.append(f'</tbody></table></section><p>In order of increasing |φ*|, the four bands contain {bands} of selected '
             f'nominal signal plus DY for reconstructed p<sub>T</sub> ≥ 20 GeV. The corresponding observed '
             f'fractions are {data_bands}. The RMS diagnostic averages the '
             'squared fractional departures from equal occupancy of the four polar quartiles within one azimuth band, '
             'then takes the square root and the median over bands and p<sub>T</sub>–mass cells. The deviance in each '
             'column refers to that layout’s own angular partition.</p>')
    for layout, d in (("Shifted", shifted), ("Folded", folded)):
        bins = d["observed"]["nonphysical_bins"]
        bad = ", ".join(f'Υ({s+1}S) {pt_label(edges[b],edges[b+1])} GeV' for s,b in bins)
        spin = f"{len(bins)} of 12 fitted spin matrices have a negative eigenvalue ({bad})" if len(bins) else "all 12 fitted spin matrices are positive semidefinite"
        h.append(f'<p><strong>{layout}.</strong> The fit has {d["observed"]["negative_rates"]} negative rates. For spin physicality, {spin}. '
                 f'The maximum absolute closure pulls for the nominal and signed-injection Asimov fits are '
                 f'{d["closure_pulls"][0]:.2g} and {d["closure_pulls"][1]:.2g} standard deviations.</p>')
    (out / "folded_results.html").write_text('\n'.join([*h, '</main></html>']))


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("shifted", help="Directory with the shifted signed-phi barrel fit")
    parser.add_argument("folded", help="Directory with the folded barrel fit")
    args = parser.parse_args()
    reference, shifted = read_layout(Path(args.shifted))
    experiment, folded = read_layout(Path(args.folded))
    for shift_integral, fold_integral in zip(reference, experiment):
        np.testing.assert_allclose(shift_integral, fold_integral, rtol=1e-10, atol=1e-10)
    check_folded_mapping(Path(args.folded))
    out = Path(args.folded) / "plots"
    out.mkdir(parents=True, exist_ok=True)
    edges = reference[0]
    draw(out, args, (shifted, folded), edges)
    report(out, shifted, folded, edges)
    (out.parent / "folded_comparison.json").write_text(json.dumps(
        {"shifted": shifted, "folded": folded}, indent=2, default=lambda x: x.tolist(), allow_nan=False) + "\n")


if __name__ == "__main__":
    main()
