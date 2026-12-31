"""Compare the measured barrel helicity response for two origins of the phi CDF.

Run after the masked fits, using the shared plotting environment and the local
rabbit and wums packages on PYTHONPATH. Outputs include every fitted and
reference helicity cross section, its uncertainty and the rate-only diagnostic.
"""

import argparse
import csv
import json
from pathlib import Path

import h5py
import numpy as np
from scipy import linalg
from scipy.optimize import brentq
from scipy.special import xlogy

from plot_upsilon_unfolding import source_diff
from wremnants.upsilon_samples import LUMINOSITY_FB

HELICITY = ("UL", "0", "1", "2")
LUMI = 1000 * LUMINOSITY_FB


def csv_table(path, rows):
    with path.open("w", newline="") as stream:
        writer = csv.DictWriter(stream, fieldnames=list(rows[0]))
        writer.writeheader()
        writer.writerows(rows)


def density_matrices(helicity_pb):
    """Cartesian spin density in pb, with trace equal to H_UL."""
    u, z, a, b = helicity_pb.T
    rho = np.zeros((len(u), 3, 3))
    rho[:, 0, 0] = u / 2 - z / 4 - b / 4
    rho[:, 1, 1] = u / 2 - z / 4 + b / 4
    rho[:, 2, 2] = z / 2
    rho[:, 0, 2] = rho[:, 2, 0] = -a / 2
    return rho


def minimum_angular_density(helicity_pb):
    """Return min(4π dσ/dΩ) and its nine CS basis weights at a minimizing direction.

    Input is a single bin in [H_UL, H0, ..., H7] order. The value has the
    same units as H_UL. Its ratio to H_UL equals one for an isotropic decay.
    """
    h = np.asarray(helicity_pb, dtype=float)
    if h.shape != (9,) or not np.isfinite(h).all():
        raise ValueError("Expected nine finite helicity cross sections")
    # Write the distribution as a constant plus nᵀQn + vᵀn, |n| = 1.
    # Scaling the input keeps the eigenvalue tolerances dimensionless.
    scale = np.max(np.abs(h))
    ul, h0, h1, h2, h3, h4, h5, h6, h7 = h / (scale or 1.)
    q = np.array([[h2/2, h5, h1], [h5, -h2/2, h6], [h1, h6, ul - 1.5*h0]])
    eigenvalues, axes = np.linalg.eigh(q)
    gaps = eigenvalues - eigenvalues[0]
    g = axes.T @ (np.array([h3, h7, h4]) / 2)
    tolerance = 32 * np.finfo(float).eps
    lowest = gaps <= tolerance * np.max(np.abs(eigenvalues))
    gaps[lowest] = 0.
    if np.linalg.norm(g[lowest]) <= tolerance * np.linalg.norm(g):
        g[lowest] = 0.
    n = np.zeros(3)
    n[~lowest] = -g[~lowest] / gaps[~lowest]
    if not np.any(g[lowest]) and np.linalg.norm(n) <= 1.:
        # A minimum at the lowest eigenvalue. Complete the unit norm in its eigenspace.
        n[0] = np.sqrt(max(0., 1. - n @ n))
    else:
        # At a global minimum λ ≤ min eig(Q). The unit-norm equation is
        # monotone in shift = min eig(Q) − λ and has a unique positive root.
        def constraint(shift):
            if shift == 0.:
                return np.inf if np.any(g[lowest]) else np.linalg.norm(n) - 1.
            return np.hypot.reduce(g / (gaps + shift)) - 1.
        shift = brentq(constraint, 0., 2 * np.linalg.norm(g), xtol=np.finfo(float).tiny)
        n = -g / (gaps + shift)
    x, y, z = axes @ (n / np.linalg.norm(n))
    basis = .75 * np.array([1+z*z, (1-3*z*z)/2, 2*x*z, (x*x-y*y)/2, x, z, 2*x*y, 2*y*z, y])
    return basis @ h, basis


def deviance(obs, mean, effective):
    beta = (obs + effective) / (mean + effective)
    post = mean * beta
    return 2 * np.sum(
        post - obs + xlogy(obs, obs / post) + effective * (beta - 1 - np.log(beta))
    )


def fixed_isotropy_fit(data, nominal, variance, response, prior):
    # Keep H0 = 2 H_UL/3 while floating H_UL. Holding H0 at its initial
    # absolute value instead would change the angular density as the rate moves.
    columns = (
        (response[:, :, 0] + (2 / 3) * response[:, :, 1]) * prior[:, :, None] * LUMI
    )
    x = columns.reshape(-1, len(data)).T
    k = nominal**2 / variance
    par = np.zeros(x.shape[1])
    for _ in range(50):
        mean = nominal + x @ par
        grad = x.T @ (k * (mean - data) / (mean * (mean + k)))
        observed_curvature = data / mean**2 - (data + k) / (mean + k) ** 2
        hessian = (x.T * observed_curvature) @ x
        direction = linalg.solve(hessian, grad, assume_a="pos")
        if grad @ direction < 1e-11:
            break
        scale = 1.0
        best = deviance(data, mean, k)
        while scale > 2**-30:
            test = mean - scale * (x @ direction)
            if np.all(test > 0) and deviance(data, test, k) < best:
                break
            scale *= 0.5
        if scale <= 2**-30:
            raise ValueError("Isotropic rate fit failed its descent check")
        par -= scale * direction
    else:
        raise ValueError("Isotropic rate fit failed to converge")
    return (1.0 + par.reshape(prior.shape)) * prior, deviance(data, mean, k)


def analyze(directory, tag):
    with h5py.File(directory / "barrel_response.hdf5") as model:
        data = model["data"][:]
        nominal = model["nominal_pb"][:].sum(axis=0) * LUMI
        variance = model["sumw2_pb2"][:].sum(axis=0) * LUMI**2
        response = model["response_per_pb"][:]
        prior = model["reference_ul_pb"][:]
        edges = model["gen_pt_edges"][:]
        strip_gen = model["reference_strip_pb"][:]
        strip_selected = model["selected_strip_pb"][:]
    with h5py.File(directory / "barrel_observed.hdf5") as fit:
        measured = fit["helicity_pb"][:]
        npar = measured.size
        cov = fit["helicity_covariance_pb2"][:]
        reference = fit["reference_pb"][:]
        full_deviance = fit["deviance"][:].sum()
        np.testing.assert_array_equal(data, fit["observed"][:])
        np.testing.assert_allclose(nominal, fit["prefit"][:])
    x = response.reshape(npar, -1).T * LUMI
    var = nominal + variance
    covariance_expected = linalg.inv((x.T / var) @ x)
    expected_err = np.sqrt(covariance_expected.diagonal()).reshape(measured.shape)
    np.testing.assert_allclose(reference[:, :, 0], prior)
    fitted_mean = nominal + x @ (measured - reference).ravel()
    np.testing.assert_allclose(
        deviance(data, fitted_mean, nominal**2 / variance), full_deviance, rtol=2e-7
    )
    rate_only, rate_deviance = fixed_isotropy_fit(
        data, nominal, variance, response, prior
    )
    errors = np.sqrt(cov.diagonal()).reshape(measured.shape)
    selected = np.einsum("sph,sphr->sp", reference, response)
    flat_values = measured.reshape(-1, 4)
    eigen, vectors = np.linalg.eigh(density_matrices(flat_values))
    projectors = density_matrices(np.eye(4))
    denominator = np.array([2., 1., 0., 0.])
    numerators = {"lambda_theta": [2., -3., 0., 0.], "lambda_theta_phi": [0., 0., 2., 0.],
                  "lambda_phi": [0., 0., 0., 1.]}
    rows = []
    for s, b in np.ndindex(prior.shape):
        row = dict(
            phi_origin=tag,
            resonance=f"Y({s+1}S)",
            gen_pt_low_GeV=edges[b],
            gen_pt_high_GeV=edges[b + 1],
            isotropic_rate_fit_pb=rate_only[s, b],
        )
        row["production_fraction_absy_1p25_to_1p4"] = strip_gen[s, b] / prior[s, b]
        row["selected_fraction_from_gen_absy_1p25_to_1p4"] = (
            strip_selected[s, b] / selected[s, b]
        )
        for j, h in enumerate(HELICITY):
            row[f"H{h}_reference_pb"] = reference[s, b, j]
            row[f"H{h}_observed_pb"] = measured[s, b, j]
            row[f"H{h}_stat_error_pb"] = errors[s, b, j]
            row[f"H{h}_expected_stat_error_pb"] = expected_err[s, b, j]
        i = (s * prior.shape[1] + b) * 4
        row["expected_correlation_HUL_H2"] = covariance_expected[i, i + 3] / (
            expected_err[s, b, 0] * expected_err[s, b, 3]
        )
        row["min_density_eigenvalue_pb"] = eigen[i // 4, 0]
        cov_bin = cov[i:i+4, i:i+4]
        v = vectors[i//4, :, 0]
        gradient = np.einsum("i,hij,j->h", v, projectors, v)
        row["min_density_eigenvalue_stat_error_pb"] = np.sqrt(gradient @ cov_bin @ gradient)
        den = denominator @ measured[s,b]
        for name, num in numerators.items():
            if den == 0:
                row[name] = row[name + "_stat_error"] = None
                continue
            ratio = np.dot(num, measured[s,b]) / den
            grad = (np.asarray(num) - ratio * denominator) / den
            row[name] = ratio
            row[name + "_stat_error"] = np.sqrt(grad @ cov_bin @ grad)
        row["min_angular_yield_times_4pi_pb"] = 1.5 * (
            measured[s, b, 0] - eigen[i // 4, -1]
        )
        rows.append(row)
    summary = dict(
        n_observed_bins=len(data),
        free_parameters=npar,
        isotropic_rate_parameters=prior.size,
        nominal_deviance=deviance(data, nominal, nominal**2 / variance),
        isotropic_rate_deviance=rate_deviance,
        free_helicity_deviance=full_deviance,
        isotropic_negative_rates=int((rate_only < 0).sum()),
        free_negative_rates=int((measured[:, :, 0] < 0).sum()),
        free_nonphysical_density=int((eigen[:, 0] < 0).sum()),
        free_negative_angular_yield=int((flat_values[:, 0] - eigen[:, -1] < 0).sum()),
        minimum_barrel_rate_pb=float(measured[:, :, 0].min()),
        production_fraction_absy_1p25_to_1p4=float(strip_gen.sum() / prior.sum()),
        selected_fraction_from_gen_absy_1p25_to_1p4=float(
            strip_selected.sum() / selected.sum()
        ),
        median_fractional_expected_H2_error=float(
            np.median(expected_err[:, :, 3] / prior)
        ),
        median_abs_expected_correlation_HUL_H2=float(
            np.median(np.abs([r["expected_correlation_HUL_H2"] for r in rows]))
        ),
    )
    return rows, summary, expected_err / prior[:, :, None], edges


def previous_parameter_table(directory, out):
    from rabbit.io_tools import get_fitresult

    summary = json.loads((directory / "truth_scan.json").read_text())
    with h5py.File(directory / "fitresults_upsilon_observed.hdf5") as fit:
        result = get_fitresult(fit)
        fitted = result["parms"].get()
        indices = {n: i for i, n in enumerate(fitted.axes[0])}
        c = result["cov"].get().values()
        z = fitted.values()
    rows = []
    for p in summary["parameters"]:
        i = indices[p["name"]]
        ref = p["reference"]
        step = ref if p["component"] == "sigmaBR_pb" else 1.0
        rows.append(
            dict(
                resonance=f"Y({p['state']}S)",
                component=p["component"],
                abs_y_low=p["abs_y"][0],
                abs_y_high=p["abs_y"][1],
                gen_pt_low_GeV=p["pt_GeV"][0],
                gen_pt_high_GeV=p["pt_GeV"][1] or "inf",
                nominal=ref,
                observed_diagnostic=ref + step * z[i],
                stat_error=step * np.sqrt(c[i, i]),
            )
        )
    csv_table(out / "previous_rate_spin_parameters.csv", rows)


def draw(out, args, frac0, frac1, edges, summary, shifted):
    import matplotlib

    matplotlib.use("Agg")
    import matplotlib.pyplot as plt
    import mplhep as hep
    from wums import plot_tools, output_tools

    hep.style.use(hep.style.ROOT)
    fig, ax = plt.subplots(1, 2, figsize=(12, 4.8), layout="constrained")
    phi = np.linspace(-np.pi, np.pi, 500)
    ticks = np.linspace(-np.pi, np.pi, 5)
    ax[0].plot(phi, np.cos(2 * phi), lw=1.8, color="0.3", label=r"$\cos 2\phi^*$")
    for phase, color, label in (
        (0.0, "#24759d", "Original"),
        (np.pi / 4, "#bb5414", "Shifted"),
    ):
        # Show quadrant averages with a uniform marginal; outer segments wrap.
        i = np.floor((phi + np.pi - phase) / (np.pi / 2))
        lo = -np.pi + phase + i * np.pi / 2
        avg = (np.sin(2 * (lo + np.pi / 2)) - np.sin(2 * lo)) / np.pi
        ax[0].step(
            phi, avg, where="mid", label=label + " bin average", color=color, lw=2.1
        )
    ax[0].set_xticks(ticks, [r"$-\pi$", r"$-\pi/2$", "0", r"$\pi/2$", r"$\pi$"])
    ax[0].set_xlabel(r"Physical $\phi^*$ [rad]")
    ax[0].set_ylabel("Angular factor")
    ax[0].set_title(r"Uniform $\phi^*$ illustration", fontsize=16)
    ax[0].legend(fontsize=11, loc="lower center")
    labels = [
        f"{lo:g}–{hi:g}" if np.isfinite(hi) else f"≥{lo:g}"
        for lo, hi in zip(edges, edges[1:])
    ]
    index = np.arange(len(labels))
    for s, color in enumerate(("#25679c", "#ef872b", "#409075")):
        ax[1].plot(
            index,
            frac0[s, :, 3] / frac1[s, :, 3],
            color=color,
            marker=("o", "s", "^")[s],
            label=f"Υ({s+1}S)",
        )
    ax[1].axhline(1.0, color="0.4", ls=":")
    ax[1].set_xticks(index, labels)
    ax[1].set_xlabel(r"Generator $p_T$ bin [GeV]")
    ax[1].set_ylabel(r"Expected $H_2$ error, original / shifted", fontsize=15)
    ax[1].set_title("Barrel MC, profiling all helicity cross sections", fontsize=14)
    ax[1].legend(fontsize=12)
    name = "barrel_phi_sensitivity"
    plot_tools.save_pdf_and_png(out, name, fig)
    output_tools.write_logfile(
        out,
        name,
        args=args,
        wd=str(Path(__file__).resolve().parents[3]),
        meta_info={"git_diff": source_diff([Path(__file__)]), "metrics": summary},
    )
    plt.close(fig)

    fig, axes = plt.subplots(2, 2, sharex=True, figsize=(11, 7), layout="constrained")
    for hel, axis, nominal in zip(HELICITY, axes.flat, (1., 2/3, 0., 0.)):
        axis.axhline(nominal, color="0.5", ls="--", lw=1.2, label="Isotropic prior")
        for s, color in enumerate(("#25679c", "#c76c15", "#36855c"), 1):
            values = [r for r in shifted if r["resonance"] == f"Y({s}S)"]
            ratio = [r[f"H{hel}_observed_pb"] / r["HUL_reference_pb"] for r in values]
            errs = [r[f"H{hel}_stat_error_pb"] / r["HUL_reference_pb"] for r in values]
            axis.errorbar(index + (s-2)*.12, ratio, errs, fmt=("o", "s", "^")[s-1],
                          markersize=5, capsize=2, color=color, label=f"Υ({s}S)")
        axis.set_ylabel(rf"$H_{{{hel}}}$ / reference $H_{{\rm UL}}$", fontsize=15)
        axis.set_xticks(index, labels)
        axis.grid(axis="y", alpha=.2)
    for axis in axes[-1]:
        axis.set_xlabel(r"Generator $p_T$ bin [GeV]", fontsize=15)
    axes[0,0].legend(fontsize=10, ncol=2)
    fig.suptitle(r"Masked generator observables  ·  $|Y|<1.4$  ·  shifted $\phi^*$ bins", fontsize=17)
    name = "barrel_masked_helicities"
    plot_tools.save_pdf_and_png(out, name, fig)
    output_tools.write_logfile(out, name, args=args, wd=str(Path(__file__).resolve().parents[3]),
        meta_info={"git_diff": source_diff([Path(__file__)]), "source": "shifted masked Rabbit histograms"})
    plt.close(fig)


def write_report(out, rows_by_phase):
    """Browser-readable values of the three masked generator histograms."""
    from html import escape

    title = "Barrel Υ helicity cross sections"
    parts = [
        '<!doctype html><html lang="en"><meta charset="utf-8"><meta name="viewport" content="width=device-width">',
        f"<title>{title}</title><style>body{{font:16px system-ui,sans-serif;max-width:78em;margin:2em auto;padding:0 1em}}"
        "h1,h2{line-height:1.2}table{border-collapse:collapse;margin:1em 0}th,td{padding:.3em .65em;text-align:right;"
        "border-bottom:1px solid #ddd;font-variant-numeric:tabular-nums}th{background:#f3f5f7}section{overflow-x:auto}"
        "a{color:#195387}summary{cursor:pointer}img{max-width:100%;height:auto}</style>",
        f"<h1>{title}</h1>",
        "<p>One measured dimuon barrel channel and three masked pre-FSR generator channels, each with "
        "one |Y| &lt; 1.4 interval. Each row gives the four components of one resonance and generator "
        "p<sub>T</sub> bin. Entries are integrated cross sections times the dimuon branching fraction in pb. "
        "H<sub>UL</sub> is the total and H<sub>i</sub> = H<sub>UL</sub>A<sub>i</sub> for i = 0, 1, 2. "
        "The isotropic reference has H<sub>0</sub> = 2H<sub>UL</sub>/3 and zero interference. "
        "H<sub>1</sub> and H<sub>2</sub> are signed interference observables.</p>",
        "<p>Errors in the table are marginal statistical uncertainties from the masked Rabbit outputs "
        "with nominal detector MC statistics. The model keeps DY and signal feed-in fixed. The original "
        "and shifted fits use the same events. Their results are correlated.</p>",
        "<p><a href='barrel_helicity_cross_sections.csv'>Helicity cross sections, derived λ coefficients, statistical errors and physicality checks (CSV)</a> "
        "· <a href='previous_rate_spin_parameters.csv'>Earlier two-category fit, 75 parameters (CSV)</a> "
        "· <a href='barrel_comparison.json'>Fit diagnostics (JSON)</a></p>",
        "<a href='barrel_masked_helicities.pdf'><img src='barrel_masked_helicities.png' width='850' "
        "alt='Four masked helicity cross sections per resonance and pT bin, normalized to the reference total'></a>",
        "<h2>Angular binning test</h2><p>The shifted fit rotates the origin of the reconstructed azimuthal quantiles "
        "by π/4. Both fits evaluate the physical generator weights at the original Collins–Soper angles.</p>",
        "<a href='barrel_phi_sensitivity.pdf'><img src='barrel_phi_sensitivity.png' width='900' "
        "alt='Angular averages and expected H2 precision before and after shifting the quantile origin'></a>",
    ]
    for title, rows, metrics in rows_by_phase:
        parts.extend(
            [
                f"<h2>{escape(title)}</h2><p>The four-component detector fit gives a deviance of "
                f"{metrics['free_helicity_deviance']:,.1f} for {metrics['n_observed_bins']-metrics['free_parameters']:,} "
                "degrees of freedom. Floating the rates at fixed isotropy gives "
                f"{metrics['isotropic_rate_deviance']:,.1f} for "
                f"{metrics['n_observed_bins']-metrics['isotropic_rate_parameters']:,} degrees of freedom. "
                f"{metrics['free_negative_rates']} of {len(rows)} fitted total rates are negative. "
                f"{metrics['free_nonphysical_density']} of {len(rows)} spin density matrices have a negative eigenvalue.</p>",
                "<section><table><thead><tr><th>Resonance</th><th>p<sub>T</sub> [GeV]</th>"
                "<th>Nominal H<sub>UL</sub></th><th>Fitted H<sub>UL</sub></th><th>Fitted H<sub>0</sub></th>"
                "<th>Fitted H<sub>1</sub></th><th>Fitted H<sub>2</sub></th></tr></thead><tbody>",
            ]
        )
        for row in rows:
            lo, hi = row["gen_pt_low_GeV"], row["gen_pt_high_GeV"]
            label = f"{lo:g}–{hi:g}" if np.isfinite(hi) else f"≥{lo:g}"
            parts.append(
                f"<tr><td>{escape(row['resonance'].replace('Y','Υ'))}</td><td>{label}</td>"
                f"<td>{row['HUL_reference_pb']:.3g}</td>"
            )
            for hel in HELICITY:
                parts.append(
                    f"<td>{row[f'H{hel}_observed_pb']:.3g} ± {row[f'H{hel}_stat_error_pb']:.2g}</td>"
                )
            parts.append("</tr>")
        parts.append("</tbody></table></section>")
    parts.append("</html>")
    (out / "barrel_results.html").write_text("\n".join(parts))


def main():
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("directory", type=Path)
    p.add_argument("--previous", type=Path)
    args = p.parse_args()
    out = args.directory / "plots"
    out.mkdir(exist_ok=True)
    a, s0, f0, edges = analyze(args.directory, "original")
    b, s1, f1, other_edges = analyze(args.directory / "phi_shift", "shifted_pi_over_4")
    np.testing.assert_array_equal(edges, other_edges)
    csv_table(out / "barrel_helicity_cross_sections.csv", a + b)
    if args.previous:
        previous_parameter_table(args.previous, out)
    summary = dict(
        original=s0,
        shifted_pi_over_4=s1,
        expected_H2_error_original_over_shifted=(f0[:, :, 3] / f1[:, :, 3]).tolist(),
    )
    (out / "barrel_comparison.json").write_text(
        json.dumps(summary, indent=2, allow_nan=False) + "\n"
    )
    write_report(
        out,
        [
            ("Original azimuthal quantiles", a, s0),
            ("Shifted azimuthal quantiles", b, s1),
        ],
    )
    args.directory = str(args.directory)
    args.previous = str(args.previous)
    draw(out, args, f0, f1, edges, summary, b)


if __name__ == "__main__":
    main()
