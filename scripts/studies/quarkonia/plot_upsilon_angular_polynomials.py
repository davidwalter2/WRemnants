"""Draw the four pre-FSR Collins–Soper polynomials and their full-angle means."""

import argparse
import inspect
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.ticker import NullLocator
import mplhep as hep
import numpy as np
from wums import output_tools, plot_tools

from build_upsilon_barrel import basis
from plot_upsilon_unfolding import REPO, source_diff


C = r"$\cos\theta^*$"
PHI = r"$\phi^*$ [rad]"
PHI_TICKS = np.linspace(-np.pi, np.pi, 5)
PHI_LABELS = [r"$-\pi$", r"$-\pi/2$", "$0$", r"$\pi/2$", r"$\pi$"]
C_TICKS = [-1, -0.5, 0, 0.5, 1]
COMPONENTS = [
    ("UL", r"P_{\rm UL}", r"1+\cos^2\theta^*"),
    ("0", "P_0", r"(1-3\cos^2\theta^*)/2"),
    ("1", "P_1", r"\sin(2\theta^*)\cos\phi^*"),
    ("2", "P_2", r"\sin^2\theta^*\cos(2\phi^*)/2"),
]


def polynomials(c, phi):
    # The template weights include 3/4 relative to isotropic MC.
    return basis(*np.broadcast_arrays(c, phi)) / 0.75


def projections(c, phi):
    azimuth = np.linspace(-np.pi, np.pi, 64, endpoint=False)
    c_mean = polynomials(c[:, None], azimuth[None, :]).mean(axis=1)
    nodes, weights = np.polynomial.legendre.leggauss(32)
    phi_mean = np.einsum("i,ijk->jk", weights / 2, polynomials(nodes[:, None], phi[None, :]))

    # Guard both the averaging measure and cancellations in the plotted projections.
    zero_c = np.zeros_like(c)
    zero_phi = np.zeros_like(phi)
    np.testing.assert_allclose(c_mean, np.column_stack((1 + c*c, (1 - 3*c*c)/2,
                                                        zero_c, zero_c)), atol=1e-13, rtol=0)
    np.testing.assert_allclose(phi_mean, np.column_stack((np.full_like(phi, 4/3),
                                                          zero_phi, zero_phi,
                                                          np.cos(2*phi)/3)), atol=1e-13, rtol=0)
    return c_mean, phi_mean


def projection_plot(x, means, *, polar):
    fig, ax = plt.subplots(figsize=(8, 5.8))
    fig.subplots_adjust(left=0.14, right=0.97, top=0.88, bottom=0.28)
    if polar:
        curves = [(0, r"$P_{\rm UL}=1+c^2$", "#18456c"),
                  (1, r"$P_0=(1-3c^2)/2$", "#b34e15")]
        zeros = r"$P_1=P_2=0$"
        ax.set_xlabel(C)
        ax.set_xticks(C_TICKS)
        ax.set_ylim(-1.12, 2.15)
        ax.set_ylabel(r"$\langle P_i\rangle_{\phi^*}$")
        title = "Collins–Soper polar projection"
        measure = r"Uniform average over $-\pi\leq\phi^*\leq\pi$   ·   $c=\cos\theta^*$"
    else:
        curves = [(0, r"$P_{\rm UL}=4/3$", "#18456c"),
                  (3, r"$P_2=\cos(2\phi^*)/3$", "#007968")]
        zeros = r"$P_0=P_1=0$"
        ax.set_xlabel(PHI)
        ax.set_xticks(PHI_TICKS, labels=PHI_LABELS)
        ax.set_ylim(-0.52, 1.55)
        ax.set_ylabel(r"$\langle P_i\rangle_{\cos\theta^*}$")
        title = "Collins–Soper azimuthal projection"
        measure = r"Uniform average over $-1\leq\cos\theta^*\leq 1$"
    ax.set_title(title, loc="left", fontsize=18, pad=25)
    ax.text(0, 1.012, measure, transform=ax.transAxes, fontsize=12, va="bottom")
    for index, label, color in curves:
        ax.plot(x, means[:, index], color=color, lw=2.7, label=label)
    ax.axhline(0, color="#525961", ls="--", lw=1.8, label=zeros)
    ax.set_xlim(x[0], x[-1])
    ax.legend(loc="upper center", bbox_to_anchor=(0.5, -0.24), ncol=3, frameon=False,
              columnspacing=1.4, handlelength=2.0, fontsize=13)
    return fig


def color_plot(index, values):
    key, label, formula = COMPONENTS[index]
    fig, ax = plt.subplots(figsize=(8, 5.8), layout="constrained")
    if key == "UL":
        cmap, limits, ticks = "viridis", (1, 2), np.linspace(1, 2, 5)
    else:
        cmap, limits, ticks = "RdBu_r", (-1, 1), np.linspace(-1, 1, 5)
    img = ax.imshow(values.T, extent=(-1, 1, -np.pi, np.pi), origin="lower",
                    aspect="auto", interpolation="nearest", cmap=cmap,
                    vmin=limits[0], vmax=limits[1])
    ax.set_xlabel(C)
    ax.set_ylabel(PHI)
    ax.set_xticks(C_TICKS)
    ax.set_yticks(PHI_TICKS, labels=PHI_LABELS)
    ax.xaxis.set_minor_locator(NullLocator())
    ax.yaxis.set_minor_locator(NullLocator())
    ax.set_title(f"${label}={formula}$", loc="left", fontsize=18, pad=12)
    ax.set_title("Collins–Soper", loc="right", fontsize=12, pad=12)
    colorbar = fig.colorbar(img, ax=ax, pad=0.025, ticks=ticks)
    colorbar.set_label(f"${label}$", loc="center")
    return fig


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("outdir", help="Output directory for PDFs, PNGs and provenance logs")
    args = parser.parse_args()
    Path(args.outdir).mkdir(parents=True, exist_ok=True)
    hep.style.use(hep.style.ROOT)
    plt.rcParams.update({"axes.labelsize": 16, "xtick.labelsize": 13, "ytick.labelsize": 13,
                         "figure.dpi": 125})
    c = np.linspace(-1, 1, 513)
    phi = np.linspace(-np.pi, np.pi, 721)
    c_mean, phi_mean = projections(c, phi)
    c_mid = (c[:-1] + c[1:]) / 2
    phi_mid = (phi[:-1] + phi[1:]) / 2
    values = polynomials(c_mid[:, None], phi_mid[None, :])
    meta = {
        "git_diff": source_diff([Path(__file__)]),
        "Template function used": inspect.getsource(basis),
        "Convention": "Dimensionless P_i in physical Collins-Soper angles. Projections average with dphi/(2 pi) or dcos(theta)/2 over the full range.",
    }

    def save(fig, name):
        plot_tools.save_pdf_and_png(args.outdir, name, fig)
        output_tools.write_logfile(args.outdir, name, args=args, meta_info=meta, wd=str(REPO))
        plt.close(fig)

    save(projection_plot(c, c_mean, polar=True), "projection_costheta")
    save(projection_plot(phi, phi_mean, polar=False), "projection_phi")
    for i, (key, _, _) in enumerate(COMPONENTS):
        save(color_plot(i, values[..., i]), f"polynomial_{key}")


if __name__ == "__main__":
    main()
