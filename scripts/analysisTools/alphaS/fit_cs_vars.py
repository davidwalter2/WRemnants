import numpy as np
import matplotlib.pyplot as plt
from scipy.optimize import curve_fit

import h5py
from wremnants.utilities.io_tools import base_io

colors = [
    "#1f77b4",  # muted blue
    "#ff7f0e",  # orange
    "#2ca02c",  # green
    "#d62728",  # red
    "#9467bd",  # purple
    "#8c564b",  # brown
    "#e377c2",  # pink
    "#7f7f7f",  # gray
    "#bcbd22",  # yellow-green
    "#17becf"   # cyan
]

infile = "/home/submit/david_w/scratch/results_histmaker/250421_mz_test_binning/mz_dilepton_scetlib_dyturboCorr_maxFiles_m1.hdf5"
h5file = h5py.File(infile, "r")
results = base_io.load_results_h5py(h5file)

h_full = results["ZmumuPostVFP"]["output"]["nominal"].get()

# Fit model: physics (1 + x^2) × sigmoid efficiency
def model_sig(x, N, k, x0):
    return N * (1 + x**2) / (1 + np.exp(k * (x - x0)))

# Fit model: polynimal
def model_pol(x, a, b, c):
    return a * x**2 + b * x + c

def model_k(x, a, b, c, d):
    return a * np.exp(-b*x) + c + d * x

def sigmoid_decay(pt, a, b, c):
    return a / (1 + np.exp((pt - b) / c))

def modified_powerlaw(pt, a, b, c):
    pt = np.clip(pt, 1e-6, None)  # prevent (0 / b)**c if c < 1
    return a / (1 + (pt / b)**c)

def gaussian_with_tail(pt, A, mu, sigma, c):
    return A * np.exp(-0.5 * ((pt - mu) / sigma) ** 2) + c

def crystal_ball(x, alpha, n, mu, sigma, N):
    x = np.asarray(x)
    z = (x - mu) / sigma
    abs_alpha = np.abs(alpha)
    
    A = (n / abs_alpha)**n * np.exp(-0.5 * abs_alpha**2)
    B = n / abs_alpha - abs_alpha

    f = np.empty_like(z)

    mask = z > -abs_alpha
    f[mask] = np.exp(-0.5 * z[mask]**2)
    f[~mask] = A * (B - z[~mask])**(-n)

    return N * f

def shifted_double_powerlaw(x, a, b, n, m, c):
    x = np.clip(x, 1e-6, None)
    return a * (x / b)**n / (1 + (x / b)**m) + c

for var, model, mirror in (
    ("absCosThetaStarll", model_sig, False),
    ("absPhiStarll", model_pol, True),
    ):

    bin_edges = h_full.axes[var].edges
    bin_centers = h_full.axes[var].centers

    params = np.zeros((h_full.axes["ptll"].size, h_full.axes["absYll"].size, 3))
    perr = np.zeros((h_full.axes["ptll"].size, h_full.axes["absYll"].size, 3))

    if mirror:
        bin_centers = bin_centers[:len(bin_centers)//2]

    for i, ibin in enumerate(h_full.axes["ptll"]):

        fig = plt.figure()
        ax = fig.add_subplot()
        x_plot = np.linspace(bin_centers[0], bin_centers[-1], 200)

        for j, jbin in enumerate(h_full.axes["absYll"]):

            h_bin = h_full[{"ptll":i, "absYll":j}].project(var)

            counts = h_bin.values()
            variances = h_bin.variances()# / counts.sum()
            # variances /= counts.sum()

            if mirror:
                counts = counts[:len(counts)//2][::-1] + counts[len(counts)//2:]
                variances = variances[:len(variances)//2][::-1] + variances[len(variances)//2:]
            
            errors = variances**0.5

            # assign minimum error of 1
            errors = np.maximum(errors, np.ones(errors.shape))

            # Fit
            if var == "absCosThetaStarll":
                # Initial guesses: [normalization, steepness, drop location]
                p0 = [counts.sum()/len(bin_centers), 60, 0.825]
                # bounds = ([0, 0, 0],[2*p0[0], 100, 1])
                popt, pcov = curve_fit(model, bin_centers, counts, p0=p0, sigma=errors, absolute_sigma=True)
            else:
                popt, pcov = curve_fit(model, bin_centers, counts, sigma=errors, absolute_sigma=True)
             
            params[i,j] = popt
            perr[i,j] = np.diag(pcov)

            # Print fit results
            print(f"Fit parameters:\n N = {popt[0]:.2f}\n k = {popt[1]:.2f}\n x0 = {popt[2]:.2f}")

            # Plot
            ax.errorbar(bin_centers, counts, yerr=errors, fmt='o', label='Data', color=colors[j])
            ax.plot(x_plot, model(x_plot, *popt), label='Fit', color=colors[j])
        
        ax.set_xlabel(r'$|\cos\theta^*_{\mu\mu}|$' if var == 'absCosThetaStarll' else r'$|\phi^*_{\mu\mu}|$')
        ax.set_ylabel('Events / bin')
        ax.grid(True)
        ax.legend()
        for ext in ["pdf","png"]:
            fig.savefig(f"/home/submit/david_w/public_html/AlphaS/250421_fit_csv_vars/{var}_pt{i}.{ext}")


    p0 = [60, 4, 2, 5, 10]  # a, b, n, m, c
    bounds = ([0, 0.1, 0, 0, 0], [300, 100, 10, 20, 50])

    # make a plot of all parameters in dependence of the pT and |Y|
    bin_centers = h_full.axes["ptll"].centers
    x_plot = np.linspace(bin_centers[0], bin_centers[-1], 200)

    for n, p, e, model, p0, bounds in [
        ("k", params[...,1], perr[...,1], shifted_double_powerlaw, p0, bounds), 
        ("x0", params[...,2], perr[...,2], model_pol, [0, 0, 0.5], None)
    ]:
        print(f"Now at {n}")
        fig = plt.figure()
        ax = fig.add_subplot()

        for j, jbin in enumerate(h_full.axes["absYll"]):

            values = p[...,j]
            errors = e[...,j]

            if bounds is not None:
                popt, pcov = curve_fit(model, bin_centers, values, p0=p0, sigma=errors, bounds=bounds, absolute_sigma=True)
            else:
                popt, pcov = curve_fit(model, bin_centers, values, p0=p0, sigma=errors, absolute_sigma=True)

            # print(f"Fit parameters:\n a = {popt[0]:.2f}\n b = {popt[1]:.2f}\n c = {popt[2]:.2f}\n d = {popt[3]:.2f}")

            ax.errorbar(bin_centers, values, yerr=errors, fmt='o', label=f'{jbin[0]} |Y| < {jbin[1]}', color=colors[j])
            if j==0:
                ax.plot(x_plot, model(x_plot, *popt), label='Fit', color="black")
            ax.plot(x_plot, model(x_plot, *popt), color=colors[j])

        ax.set_xlabel(r'ptll')
        ax.set_ylabel(n)
        ax.grid(True)
        ax.legend()

        for ext in ["pdf","png"]:
            fig.savefig(f"/home/submit/david_w/public_html/AlphaS/250421_fit_csv_vars/param_{n}_{var}_pt{i}.{ext}")

    exit()