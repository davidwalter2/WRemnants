"""Build a Rabbit likelihood and verify its nominal and shifted Asimov fits.

Run in the WRemnants environment after the truth scan. The optional --jacobian
chooses a fit mapping in the format produced by scan_upsilon_truth.py.

    python scripts/studies/quarkonia/setup_upsilon_rabbit.py build .upsilon_kalman
    rabbit_fit.py .upsilon_kalman/upsilon_rabbit.hdf5 -o .upsilon_kalman \
        -t 0 --pseudoData nominalAsimov injectedAsimov --unblind \
        --minimizerMethod trust-exact --precondition --preconditionBlocks none \
        --covMode fisher --hvpBatch 16 --postfix upsilon_asimov
    python scripts/studies/quarkonia/setup_upsilon_rabbit.py check .upsilon_kalman

For the fixed-background data diagnostic, run the same Rabbit command with
--postfix upsilon_observed and omit --pseudoData and its two arguments. Then:

    python scripts/studies/quarkonia/setup_upsilon_rabbit.py observed .upsilon_kalman
"""

import argparse
import hashlib
import json
from pathlib import Path
import sys

import h5py
import hist
import numpy as np
from rabbit import io_tools, tensorwriter

sys.path.insert(0, str(Path(__file__).resolve().parents[3]))
from wremnants.upsilon_samples import LUMINOSITY_FB


PROCESSES = ["Upsilon", "DY2to10", "DY10to50", "UpsilonFeedIn"]
ASIMOV = ("nominalAsimov", "injectedAsimov")


def process_moments(joint, nbins):
    sums = np.zeros((4, nbins))
    variances = np.zeros_like(sums)
    for name, shard in joint["shards"].items():
        if name.startswith("data_"):
            continue
        reco = shard["reco_index"][:]
        if name.startswith("dy2to10_"):
            proc = np.ones_like(reco)
        elif name.startswith("dy10to50_"):
            proc = np.full_like(reco, 2)
        else:
            truth = shard["truth_index"][:]
            if np.any(truth < 1):
                raise ValueError(f"Unclassified signal in {name}")
            proc = np.where(truth < 4, 3, 0)
        np.add.at(sums, (proc, reco), shard["sumw"][:, 0])
        np.add.at(variances, (proc, reco), shard["sumw2"][:, 0])
    return sums, variances


def array_from_card(card, key):
    """TensorWriter stores dense tensors flat with their original dimensions."""
    d = card[key]
    return d[:].reshape(d.attrs["original_shape"])


def build(directory, jacobian_path, luminosity):
    if not np.isfinite(luminosity) or luminosity <= 0:
        raise ValueError("The integrated luminosity must be positive in inverse pb")
    jacobian_path = jacobian_path or directory / "truth_fit_jacobian.hdf5"
    with h5py.File(jacobian_path) as f:
        names = f["names"].asstr()[:]
        reference = f["reference"][:]
        nominal = f["nominal_reco_pb"][:]
        data = f["data"][:]
        jacobian = f["jacobian"][:]
        background = f["background_pb"][:]
        indices = f["fine_to_fit"][:]
        coefficients = f["fine_to_fit_coefficient"][:]
        map_hash = f.attrs["map_sha256"]
        cells = f["fine_truth_cells"][:]
    if len(set(names)) != len(names) or jacobian.shape != (len(nominal), len(names)):
        raise ValueError("Inconsistent parameter names or Jacobian dimensions")
    with h5py.File(directory / "templates_quantiles.hdf5") as joint:
        if joint.attrs["map_sha256"] != map_hash:
            raise ValueError("The Jacobian and selected templates use different angular maps")
        np.testing.assert_equal(cells, joint["truth/cells"][:])
        sums, variances = process_moments(joint, len(nominal))
        reco_cells = joint["detector/cells"][:]
        nquantiles = int(joint.attrs["nquantiles"])
    np.testing.assert_allclose(sums.sum(axis=0), nominal, rtol=1e-10)
    np.testing.assert_allclose(sums[1:], background, rtol=1e-10)
    if np.any(nominal <= 0) or np.any(variances.sum(axis=0) <= 0):
        raise ValueError("Nonpositive total predicted yield or MC variance")

    # Fit in fractional rate changes and additive dimensionless lambdas. The
    # stored reference and scale convert Rabbit's coordinates back to pb/lambda.
    scale = np.where(reference > 0, reference, 1.0)
    rate = np.unique(indices[:, :, 0])
    np.testing.assert_equal(np.flatnonzero(reference > 0), rate)
    derivative = jacobian * (scale * luminosity)[None, :]
    axis = hist.axis.Integer(0, len(nominal), name="reco_bin", underflow=False, overflow=False)
    writer = tensorwriter.TensorWriter(systematic_type="normal", allow_negative_expectation=True)
    writer.add_channel([axis], "dimuon")
    writer.add_data(data, "dimuon")
    for proc, values, sumw2 in zip(PROCESSES, sums, variances):
        writer.add_process(values * luminosity, proc, "dimuon", variances=sumw2 * luminosity**2)
    for name, column in zip(names, derivative.T):
        writer.add_systematic(column, str(name), PROCESSES[0], "dimuon",
                              noi=True, constrained=False, as_difference=True)

    # Alternate signed 2–5% rate and 0.02–0.05 spin displacements in every
    # coordinate. Construct both Asimov spectra from the independent fine
    # response representation, exercising coarsening and units end-to-end.
    i = np.arange(len(names))
    shift = np.where(i % 2, -1., 1.) * (0.02 + 0.01 * (i % 4))
    targets = np.array([reference, reference + scale * shift])
    with h5py.File(directory / "response_per_pb.hdf5") as response_file:
        if response_file.attrs["map_sha256"] != map_hash:
            raise ValueError("Independent response uses a different angular map")
        np.testing.assert_equal(cells, response_file["truth_cells"][:])
        response = response_file["response"][:]
    for name, target in zip(ASIMOV, targets):
        expectation = (background.sum(axis=0) +
                       np.einsum("sgrk,sgk->r", response, coefficients * target[indices]))
        np.testing.assert_allclose(expectation, nominal + jacobian @ (target - reference),
                                   rtol=1e-10, atol=1e-13)
        if np.any(expectation <= 0):
            raise ValueError(f"Nonpositive expectation in {name}")
        writer.add_pseudodata(luminosity * expectation, name, "dimuon")

    out = directory / "upsilon_rabbit.hdf5"
    tmp = out.with_suffix(".part.hdf5")
    writer.write(str(directory), tmp.name, meta_data_dict={"meta_info": {
        "model": "Fixed DY and feed-in; Poisson data and nominal Barlow-Beeston-lite MC statistics.",
        "parameter_units": "physical = reference + scale * Rabbit coordinate",
        "integrated_luminosity_pb_inverse": luminosity,
        "jacobian_sha256": hashlib.sha256(jacobian_path.read_bytes()).hexdigest(),
        "angular_map_sha256": map_hash}})
    with h5py.File(tmp, "r+") as written:
        mapping = written.create_group("upsilon")
        mapping.attrs["luminosity_pb_inverse"] = luminosity
        mapping.attrs["map_sha256"] = map_hash
        mapping.attrs["nquantiles"] = nquantiles
        mapping.attrs["parameter_convention"] = "physical = reference + scale * Rabbit coordinate"
        mapping["detector_cells"] = reco_cells
        mapping["fine_truth_cells"] = cells
        mapping["fine_to_fit"] = indices
        mapping["fine_to_fit_coefficient"] = coefficients
        mapping["parameter_names"] = np.array(names, dtype=h5py.string_dtype())
        mapping["reference"] = reference
        mapping["scale"] = scale
        for name, target in zip(ASIMOV, targets):
            mapping[name] = target
        # Validate what the standard fit actually reads, including Rabbit's
        # sorted process and systematic order and its flattened HDF5 tensors.
        procs = written["hprocs"].asstr()[:].tolist()
        ordered = [names.tolist().index(n) for n in written["hsysts"].asstr()[:]]
        np.testing.assert_allclose(array_from_card(written, "hnorm"), luminosity * sums[[PROCESSES.index(p) for p in procs]].T)
        np.testing.assert_allclose(array_from_card(written, "hsumw2"), luminosity**2 * variances[[PROCESSES.index(p) for p in procs]].T)
        np.testing.assert_allclose(array_from_card(written, "hlogk").sum(axis=1).reshape(derivative.shape), derivative[:, ordered],
                                   rtol=1e-10, atol=2e-11)
        if not np.all(written["hconstraintweights"][:] == 0) or len(written["hnoiidxs"]) != len(names):
            raise ValueError("Rabbit must have one unconstrained NOI per fit parameter")
    tmp.replace(out)
    print(f"Prepared {out} with {len(nominal)} measured bins and {len(names)} free parameters.", flush=True)


def check(directory, result_path):
    with h5py.File(directory / "upsilon_rabbit.hdf5") as card:
        mapping = card["upsilon"]
        names = mapping["parameter_names"].asstr()[:].tolist()
        reference, scale = mapping["reference"][:], mapping["scale"][:]
        targets = {name: mapping[name][:] for name in ASIMOV}
        luminosity = float(mapping.attrs["luminosity_pb_inverse"])
    result_path = result_path or directory / "fitresults_upsilon_asimov.hdf5"
    report = dict(parameters=len(names), integrated_luminosity_pb_inverse=luminosity, input="upsilon_rabbit.hdf5",
                  fitresult=result_path.name, tests={})
    for name, target in targets.items():
        with h5py.File(result_path) as file:
            result = io_tools.get_fitresult(file, name)
            h = result["parms"].get()
            order = [list(h.axes[0]).index(p) for p in names]
            value = reference + scale * h.values()[order]
            covariance = result["cov"].get().values()[np.ix_(order, order)] * np.outer(scale, scale)
            errors = np.sqrt(covariance.diagonal())
            # Check finite, positive definite full covariance in scaled units.
            corr = covariance / np.outer(errors, errors)
            np.linalg.cholesky(corr)
            residual = (value - target) / errors
            stats = dict(max_abs_residual_in_sigma=float(abs(residual).max()),
                         worst_parameter=names[int(np.argmax(abs(residual)))],
                         saturated_deviance=float(2. * result["nllvalreduced"]),
                         saturated_ndf=int(result["ndfsat"]), edm=float(result["edmval"]),
                         errors_physical_by_parameter=dict(zip(names, errors.tolist())))
            if not np.isfinite(residual).all() or stats["max_abs_residual_in_sigma"] > .01:
                raise ValueError(f"Failed Asimov closure for {name}: {stats}")
            report["tests"][name] = stats
    out = directory / "plots" / "rabbit_asimov_closure.json"
    out.parent.mkdir(exist_ok=True)
    out.write_text(json.dumps(report, indent=2, allow_nan=False) + "\n")
    for name, stats in report["tests"].items():
        print(name, {k:v for k,v in stats.items() if k != "errors_physical_by_parameter"})



def plot_observed_mass(directory, result_path, cells, data, prefit, postfit, report):
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt
    import mplhep as hep
    from matplotlib.ticker import MaxNLocator
    from plot_upsilon_unfolding import source_diff
    from wremnants.upsilon_quantiles import MASS_EDGES
    from wums import output_tools, plot_tools

    hep.style.use(hep.style.ROOT)
    edges = MASS_EDGES
    center = (edges[1:] + edges[:-1]) / 2
    category = cells[:, 0].astype(int)
    mass_bin = cells[:, 5].astype(int)
    mass = []
    for counts in (data, prefit, postfit):
        cell_counts = counts.reshape(len(cells), -1).sum(axis=1)
        spectrum = np.array([np.bincount(mass_bin[category == cat],
                            weights=cell_counts[category == cat], minlength=len(center))
                            for cat in (1, 2)])
        np.testing.assert_allclose(spectrum.sum(), counts.sum())
        mass.append(spectrum)

    fig = plt.figure(figsize=(12.3, 7.3), layout="constrained")
    grid = fig.add_gridspec(3, 2, height_ratios=[3.3, 1.45, .36])
    colors = ("#326a9b", "#c14e1c")
    labels = ("Prefit", "Postfit")
    ratio_limits = np.array([mass[0] / mass[1], mass[0] / mass[2]])
    ratio_range = [min(.92, ratio_limits.min() - .05), max(1.08, ratio_limits.max() + .05)]
    for col, title in enumerate(("Barrel", r"High $p_{\mathrm{T}}$")):
        ax = fig.add_subplot(grid[0, col])
        ratio = fig.add_subplot(grid[1, col], sharex=ax)
        observed_counts = mass[0][col]
        ax.errorbar(center, observed_counts / 1000, yerr=np.sqrt(observed_counts) / 1000,
                    color="black", fmt="o", ms=4.7, lw=1, zorder=4, label="Data")
        for j, (color, label) in enumerate(zip(colors, labels)):
            pred = mass[1 + j][col]
            style = "--" if j == 0 else "-"
            ax.stairs(pred / 1000, edges, color=color, lw=2, ls=style, baseline=None, label=label)
            ratio.stairs(observed_counts / pred, edges, color=color, lw=1.6, ls=style, baseline=None)
            ratio.errorbar(center, observed_counts / pred, yerr=np.sqrt(observed_counts) / pred,
                           fmt="none", color=color, capsize=2, lw=1)
        ax.set_title(title, loc="left", fontsize=18)
        ax.set_ylim(bottom=0)
        ax.set_xlim(edges[0], edges[-1])
        ax.set_ylabel(r"Candidates / 0.2 GeV [$10^3$]", fontsize=15)
        ax.tick_params(labelbottom=False, labelsize=13)
        ax.legend(loc="upper right", fontsize=12, frameon=False)
        ratio.axhline(1, color="0.35", ls=":", lw=1.2, zorder=0)
        ratio.set_ylim(ratio_range)
        ratio.yaxis.set_major_locator(MaxNLocator(nbins=5))
        ratio.set_xticks(edges[::2])
        ratio.set_xlabel(r"$m_{\mu\mu}$ [GeV]", fontsize=16)
        ratio.set_ylabel("Data / prediction", fontsize=14)
        ratio.tick_params(labelsize=12)

    footer = fig.add_subplot(grid[2, :])
    footer.set_axis_off()
    footer.text(0, .95, "Postfit includes profiled MC statistical shifts. Error bars show data counting uncertainty.",
                va="top", ha="left", fontsize=12)
    footer.text(0, .22, f"Full fit deviance {report['saturated_deviance']:,.0f} for "
                f"{report['saturated_ndf']:,} degrees of freedom. The fitted coefficients are unsuitable for "
                r"$m_{W}$ corrections.", va="top", ha="left", fontsize=12)
    lumi_fb = report["integrated_luminosity_pb_inverse"] / 1000
    fig.suptitle(f"Fixed-background fit diagnostic     ·     2016 post-VFP     ·     "
                 rf"{lumi_fb:.2f} fb$^{{-1}}$ (13 TeV)", fontsize=18)
    outdir = directory / "plots"
    name = "observed_mass_fit"
    plot_tools.save_pdf_and_png(outdir, name, fig)
    root = Path(__file__).resolve().parents[3]
    args = argparse.Namespace(command="observed", directory=str(directory), fitresult=str(result_path))
    output_tools.write_logfile(outdir, name, args=args, wd=str(root), meta_info={
        "git_diff": source_diff([Path(__file__)]),
        "card_sha256": hashlib.sha256((directory / "upsilon_rabbit.hdf5").read_bytes()).hexdigest(),
        "fit_sha256": hashlib.sha256(result_path.read_bytes()).hexdigest(),
        "counts": {key: values.tolist() for key, values in zip(("data", "prefit", "postfit"), mass)},
        "luminosity_fb": lumi_fb,
    })
    plt.close(fig)


def observed(directory, result_path):
    from scipy.stats import chi2

    result_path = result_path or directory / "fitresults_upsilon_observed.hdf5"
    with h5py.File(result_path) as file, h5py.File(directory / "upsilon_rabbit.hdf5") as card:
        result = io_tools.get_fitresult(file)
        h = result["parms"].get()
        pars = list(h.axes[0])
        theta = dict(zip(pars, h.values()))
        mapping = card["upsilon"]
        names = mapping["parameter_names"].asstr()[:]
        reference = mapping["reference"][:]
        value = reference + mapping["scale"][:] * np.array([theta[n] for n in names])
        indices = mapping["fine_to_fit"][:]
        fine = mapping["fine_truth_cells"][:]
        stat = result["minimizer_status"]
        covariance = result["cov"].get().values()
        np.linalg.cholesky(covariance)
        deviance = float(2 * result["nllvalreduced"])
        ndf = int(result["ndfsat"])
        report = dict(input="upsilon_rabbit.hdf5", fitresult=result_path.name, parameters=len(pars),
                      integrated_luminosity_pb_inverse=float(mapping.attrs["luminosity_pb_inverse"]),
                      edm=float(result["edmval"]), minimizer_status=stat, saturated_deviance=deviance,
                      saturated_ndf=ndf, approximate_chi2_pvalue=float(chi2.sf(deviance, ndf)))
        # Independently reproduce the Poisson + profiled nominal BB-lite gamma
        # saturated deviance and identify where the disagreement arises.
        obs = card["hdata_obs"][:]
        nom = array_from_card(card, "hnorm").sum(axis=1)
        mc_variance = array_from_card(card, "hsumw2").sum(axis=1)
        kstat = nom**2 / mc_variance
        jac = array_from_card(card, "hlogk").sum(axis=1).reshape(len(obs), len(theta))
        mu = nom + jac @ np.array([theta[n] for n in card["hsysts"].asstr()[:]])
        beta = (obs + kstat) / (mu + kstat)
        if np.any(mu <= 0) or np.any(beta <= 0):
            raise ValueError("Nonpositive detector expectation in observed fit")
        from scipy.special import xlogy
        postfit = mu * beta
        d = 2 * (postfit - obs + xlogy(obs, obs / postfit) + kstat * (beta - 1 - np.log(beta)))
        np.testing.assert_allclose(d.sum(), deviance, rtol=2e-8)
        cells = mapping["detector_cells"][:]
        cell_dev = d.reshape(len(cells), -1).sum(axis=1)
        report["deviance_by_detector_category"] = dict(
            barrel=float(cell_dev[cells[:, 0] == 1].sum()), high_pt=float(cell_dev[cells[:, 0] == 2].sum()))
        report["deviance_by_detector_mass_bin"] = np.bincount(
            cells[:, 5].astype(int), weights=cell_dev).tolist()
        report["minimum_detector_expectation"] = float(mu.min())

    # In each truth cell the angular yield / unpolarized prior is r + n^T Q n.
    # The equivalent unnormalized Cartesian spin density matrix has trace r
    # and obeys W(n) = (3/2)(r - n^T rho n). PSD is stronger than W(n)>=0.
    groups = []
    for state, mapping in enumerate(indices, 1):
        for keys in np.unique(mapping, axis=0):
            rows = np.flatnonzero(np.all(mapping == keys, axis=1))
            rate_index, itheta, iphi, imix = keys
            r = value[rate_index] / reference[rate_index]
            t, ph, mix = value[[itheta, iphi, imix]]
            quadrupole = np.array([[ph,0.,mix], [0.,-ph,0.], [mix,0.,t]]) - (t/3.) * np.eye(3)
            eigen = np.linalg.eigvalsh(quadrupole)
            min_angular_yield = r + eigen[0]
            min_spin_eigenvalue = (r - 2*eigen[-1]) / 3.
            hi = fine[rows[-1], 3]
            groups.append(dict(state=state, abs_y=fine[rows[0], :2].tolist(),
                               pt_GeV=[fine[rows[0], 2], hi if np.isfinite(hi) else None],
                               n_fine_cells=len(rows), positive_rate=bool(r>0),
                               minimum_angular_yield_relative_to_reference=float(min_angular_yield),
                               minimum_eigenvalue_spin_density_relative_to_reference=float(min_spin_eigenvalue)))
    report["physicality_orientation"] = ("Unnormalized Cartesian rho, trace r = sigma_fit/sigma_reference. "
        "Angular yield / isotropic reference = 3/2 (r - n^T rho n). "
        "The spin amplitudes multiply the reference rate; exact lambda_i = a_i/(r - a_theta/3).")
    report["truth_regions"] = groups
    for name, test in (("negative_rate", lambda g: not g["positive_rate"]),
                       ("negative_angular_yield", lambda g: g["minimum_angular_yield_relative_to_reference"] < -1e-10),
                       ("non_psd", lambda g: g["minimum_eigenvalue_spin_density_relative_to_reference"] < -1e-10)):
        bad = [g for g in groups if test(g)]
        report[f"{name}_regions"] = len(bad)
        report[f"{name}_fine_state_cells"] = sum(g["n_fine_cells"] for g in bad)
    out = directory / "plots" / "rabbit_observed_diagnostic.json"
    out.parent.mkdir(exist_ok=True)
    out.write_text(json.dumps(report, indent=2, allow_nan=False) + "\n")
    plot_observed_mass(directory, result_path, cells, obs, nom, postfit, report)
    print({k:v for k,v in report.items() if k != "truth_regions"})


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    sub = parser.add_subparsers(dest="command", required=True)
    setup = sub.add_parser("build")
    setup.add_argument("directory", type=Path)
    setup.add_argument("--jacobian", type=Path, help="Alternative grouped truth_fit_jacobian.hdf5")
    setup.add_argument("--luminosity", type=float, default=1000 * LUMINOSITY_FB, help="Integrated luminosity in inverse pb")
    verify = sub.add_parser("check")
    verify.add_argument("directory", type=Path)
    verify.add_argument("--fitresult", type=Path)
    diag = sub.add_parser("observed")
    diag.add_argument("directory", type=Path)
    diag.add_argument("--fitresult", type=Path)
    args = parser.parse_args()
    if args.command == "build":
        build(args.directory, args.jacobian, args.luminosity)
    elif args.command == "check":
        check(args.directory, args.fitresult)
    else:
        observed(args.directory, args.fitresult)
