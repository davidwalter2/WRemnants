"""Measure the local position and width of the central Υ(1S) peak relative to its MC template."""
import argparse
import hashlib
import json
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import mplhep as hep
import numpy as np
import uproot
from scipy.ndimage import gaussian_filter1d
from scipy.optimize import least_squares
from scipy.special import xlogy
from wums import output_tools, plot_tools

from plot_upsilon_unfolding import REPO, source_diff
from wremnants.upsilon_samples import PB_PER_GEN_WEIGHT

PT = [(13, 20), (16, 18), (20, 24)]
WINDOWS = [(9.20, 9.72), (9.24, 9.68), (9.28, 9.64)]
EDGES = np.linspace(8.8, 10.8, 1001)
CENTER = (EDGES[1:] + EDGES[:-1]) / 2
PIVOT = 9.46
STEM = "fine_mass_Y1S"


def fill(data_dir, mc_dir):
    files = {}
    hist = np.zeros((2, len(PT), len(CENTER)))
    for name in ["data", *PB_PER_GEN_WEIGHT]:
        data = name == "data"
        paths = sorted((data_dir if data else mc_dir).glob(f"{name}_*of*.root"))
        if not paths or len(paths) != int(paths[0].stem.split("of")[-1]):
            raise ValueError(f"Incomplete compact shards for {name}")
        files[name] = [str(path) for path in paths]
        fields = ["cat", "pt", "y", "mass"]
        if not data:
            fields += ["matched", "state", "weight", "prefireNom"]
        for path in paths:
            with uproot.open(path, num_workers=1) as f:
                for rec in f["Events"].iterate(fields, library="np", step_size=200000):
                    selected = (rec["cat"] == 1) & (abs(rec["y"]) < .55)
                    if not data:
                        selected &= rec["matched"] & (rec["state"] == 1)
                    for i, (low, high) in enumerate(PT):
                        cut = selected & (rec["pt"] >= low) & (rec["pt"] < high)
                        weights = None if data else (
                            rec["weight"][cut] * PB_PER_GEN_WEIGHT[name] * rec["prefireNom"][cut]
                        )
                        hist[int(not data), i] += np.histogram(rec["mass"][cut], EDGES, weights=weights)[0]
    return hist, files


def fit(obs, signal, window, order, shape):
    select = (CENTER > window[0]) & (CENTER < window[1])
    mass = np.r_[EDGES[:-1][select], EDGES[1:][select][-1]]
    data = obs[select]
    x = (CENTER[select] - window[0]) / (window[1] - window[0])
    bkg = np.stack([1-x, x] if order == 1 else [(1-x)**2, 2*x*(1-x), x**2])
    # A two-MeV Gaussian smooths template fluctuations on scales much smaller than the peak.
    cdf = np.r_[0., gaussian_filter1d(signal, 1.).cumsum()] / signal.sum()
    shift = shape in ("shift", "both")
    stretch = shape in ("width", "both")
    n_amplitudes = len(bkg) + 1

    def parameters(p):
        return (p[n_amplitudes] if shift else 0., p[-1] if stretch else 1.)

    def model(p):
        delta, width = parameters(p)
        transformed = PIVOT + (mass - PIVOT - delta) / width
        return p[0] * np.diff(np.interp(transformed, EDGES, cdf)) + p[1:n_amplitudes] @ bkg

    def residual(p):
        pred = model(p)
        value = 2 * (pred - data + xlogy(data, data / pred))
        return np.sign(pred - data) * np.sqrt(np.maximum(value, 0.))

    start = [data.sum()*.9, *([np.quantile(data, .1)] * len(bkg))]
    low = [1e-10] * n_amplitudes
    high = [np.inf] * n_amplitudes
    if shift:
        start.append(0.)
        low.append(-.03)
        high.append(.03)
    if stretch:
        start.append(1.)
        low.append(.7)
        high.append(1.4)
    result = least_squares(residual, start, bounds=(low, high), x_scale="jac")
    if not result.success:
        raise RuntimeError(result.message)
    delta, width = parameters(result.x)
    numbers = dict(window_GeV=list(window), continuum_degree=order, floated_shape=shape,
                   shift_MeV=float(1000 * delta), width_scale=float(width), events=int(data.sum()),
                   poisson_deviance=float(np.sum(result.fun**2)),
                   ndof=len(data)-len(result.x), signal_amplitude=float(result.x[0]),
                   continuum_bernstein_coefficients=result.x[1:n_amplitudes].tolist())
    return numbers, (mass, data, model(result.x))


def plot(out, log_args, metadata, curves, best):
    hep.style.use(hep.style.ROOT)
    fig, (ax, rax) = plt.subplots(2, 1, sharex=True, figsize=(8.2, 7.8),
                                   gridspec_kw=dict(height_ratios=[3, 1], hspace=.045))
    edges, data, _ = curves["fixed"]
    # Display in ten-MeV bins, fit the original two-MeV bins.
    edges = edges[::5]
    x = (edges[1:] + edges[:-1]) / 2
    data = data.reshape(-1, 5).sum(axis=1)
    ax.errorbar(x, data, yerr=np.sqrt(data), fmt="o", ms=3.5, color="black", lw=.8, label="MuOnia data", zorder=5)
    for shape, label, color, line in (("fixed", "Nominal MC line shape", "#0072B2", "--"),
                                      ("both", "Shift and width fitted", "#D55E00", "-")):
        model = curves[shape][2].reshape(-1, 5).sum(axis=1)
        ax.stairs(model, edges, label=label, color=color, ls=line, lw=2.0)
        rax.stairs(model/data, edges, color=color, ls=line, lw=1.7, baseline=None)
    frac = 1 / np.sqrt(data)
    rax.fill_between(edges, np.r_[1-frac,1-frac[-1]], np.r_[1+frac,1+frac[-1]],
                     step="post", color=".8", alpha=.55, lw=0, label="Data stat.")
    rax.axhline(1., color=".3", lw=.65, zorder=0)
    ax.set_ylabel("Events / 10 MeV")
    rax.set_ylabel("Model / data")
    rax.set_xlabel(r"$m_{\mu\mu}$ [GeV]")
    rax.set_ylim(.78, 1.26)
    ax.set_xlim(*WINDOWS[0])
    ax.set_ylim(0, 1.28 * data.max())
    ax.ticklabel_format(axis="y", style="sci", scilimits=(0, 0), useMathText=True)
    ax.legend(loc="upper right", fontsize=12)
    ax.text(.025, .95, r"$\Upsilon(1\mathrm{S}),\ |Y|<0.55$" + "\n" + r"$13 \leq p_{\mathrm{T}} < 20$ GeV",
            ha="left", va="top", transform=ax.transAxes, fontsize=14)
    ax.text(.025, .79, f"Shift {best['shift_MeV']:+.1f} MeV\nWidth scale {best['width_scale']:.3f}",
            transform=ax.transAxes, va="top", fontsize=12)
    rax.legend(fontsize=10, loc="upper right")
    for axis in (ax, rax):
        axis.tick_params(axis="both", which="both", labelsize=13)
    fig.subplots_adjust(left=.16, right=.97, bottom=.12)
    plot_tools.save_pdf_and_png(str(out), STEM, fig)
    output_tools.write_logfile(str(out), STEM, args=log_args, wd=str(REPO), meta_info=metadata)
    plt.close(fig)


def main():
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--data", type=Path, default=Path(".upsilon_kalman"))
    p.add_argument("--mc", type=Path, default=Path(".upsilon_barrel/prefire_signal/inputs"))
    p.add_argument("-o", "--outdir", type=Path, required=True)
    a = p.parse_args()
    a.outdir.mkdir(parents=True, exist_ok=True)
    hist, files = fill(a.data, a.mc)
    meta = dict(inputs=files, mc_pb_per_generator_weight=PB_PER_GEN_WEIGHT,
                histogram_sha256=hashlib.sha256(hist.tobytes()).hexdigest(),
                selection="Pre-highPurity Kalman compact skims; cat=1, |Y_reco|<0.55; MC truth-matched 1S",
                weighting="Stored generator weight times production-slice pb per weight and mapped muon prefiring. "
                          "Signal amplitude and continuum freely profiled in each fit.",
                method="Conditional Poisson fit to 2 MeV data bins, MC CDF smoothed by 2 MeV, affine signal "
                       "mass shift and stretch about 9.46 GeV. Positive linear or quadratic Bernstein continuum. "
                       "No template statistical or calibration uncertainties profiled. pT samples overlap.",
                git_diff=source_diff([Path(__file__)]))
    checks, curves = [], {}
    for i, interval in enumerate(PT):
        for window in WINDOWS:
            for order in (1, 2):
                main_case = (i == 0 and window == WINDOWS[0] and order == 1)
                for shape in (("fixed", "width", "shift", "both") if main_case else ("both",)):
                    record, model = fit(*hist[:, i], window, order, shape)
                    checks.append(dict(reco_pt_GeV=list(interval), **record))
                    if main_case:
                        curves[shape] = model
                        if shape == "both":
                            best = record
    results = {key: val for key,val in meta.items() if key != "git_diff"}
    results["fits"] = checks
    (a.outdir / (STEM + ".json")).write_text(json.dumps(results, indent=2, allow_nan=False) + "\n")
    plot(a.outdir, argparse.Namespace(**{k:str(v) for k,v in vars(a).items()}), meta, curves, best)


if __name__ == "__main__":
    main()
