"""ID MC efficiency of the in-situ method in (eta, pT) per charge, for W and Z, and
their ratio. These are the bins in which the fit looks up the ID efficiency."""

import argparse
import os

import h5py
import matplotlib.pyplot as plt
import mplhep as hep
import numpy as np
from matplotlib.colors import TwoSlopeNorm
from plot_insitu_effMC_projections import CATS, PROCS, efficiency, load, read_pkl

from wums import ioutils, logging, output_tools, plot_tools

hep.style.use(hep.style.ROOT)


def load_unbiased(path, samples):
    """Tag-free Z counts: every generator-matched leg, no mass window or tag."""
    n, v = {}, {}
    with h5py.File(path) as f:
        for s in samples:
            r = ioutils.pickle_load_h5py(f[s])
            scale = r["dataset"]["xsec"] / r["weight_sum"]
            for c in CATS:
                for q in ("minus", "plus"):
                    h = r["output"][f"effMCprobeUnbiased_{c}_{q}"].get()
                    n[c] = n.get(c, 0) + h.values() * scale
                    v[c] = v.get(c, 0) + h.variances() * scale**2
    return n, v


def summary(r, dr):
    p = np.percentile(r, [0, 5, 50, 95, 100])
    return f"min/5%/median/95%/max = {np.round(p, 4).tolist()}, chi2/bins vs 1 = {(((r - 1) / dr) ** 2).sum():.0f}/{r.size}, median stat unc {np.median(dr):.5f}"


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--zFile", required=True)
    parser.add_argument("--wFile", required=True)
    parser.add_argument("--zEffMC", required=True, help="insitu_effMC pkl used in the fit, for validation")
    parser.add_argument("--wEffMC", required=True, help="insitu_effMC pkl used in the fit, for validation")
    parser.add_argument("-o", "--outpath", required=True)
    args = parser.parse_args()
    logger = logging.setup_logger("plot_insitu_effMC_id_maps", 3)
    os.makedirs(args.outpath, exist_ok=True)

    eff = {}
    for p, path, pkl in (("Z", args.zFile, args.zEffMC), ("W", args.wFile, args.wEffMC)):
        n, v, edges = load(path, PROCS[p]["samples"])
        eff[p] = efficiency(n, v, "idip", (0, 1, 2))
        logger.info(f"{p}: max |diff| to fit input {np.abs(eff[p][0] - read_pkl(pkl)['idip'].values()).max():.1e}")
    (w, dw), (z, dz) = eff["W"], eff["Z"]
    ratio, dratio = w / z, w / z * np.hypot(dw / w, dz / z)
    u, du = efficiency(*load_unbiased(args.zFile, PROCS["Z"]["samples"]), "idip", (0, 1, 2))
    ru, dru = w / u, w / u * np.hypot(dw / w, du / u)
    eta = 0.5 * (edges[0][1:] + edges[0][:-1])
    for q, tag in ((0, "minus"), (1, "plus")):
        logger.info(f"W/Z {tag}: {summary(ratio[..., q], dratio[..., q])}")
        logger.info(f"W/Z(tag-free) {tag}: {summary(ru[..., q], dru[..., q])}")
        for lo, hi in ((0, 1), (1, 2), (2, 2.4)):
            m = (abs(eta) > lo) & (abs(eta) < hi)
            logger.info(f"   {lo}<|eta|<{hi}: mean W/Z {ratio[m][..., q].mean():.4f}, W/Z(tag-free) {ru[m][..., q].mean():.4f}")

    lo = min(w.min(), z.min())
    half = np.abs(ratio - 1).max()
    for q, tag, sign in ((0, "minus", "-"), (1, "plus", "+")):
        maps = {
            f"effMC_idip_W_{tag}": (w[..., q], rf"W$^{{{sign}}}$ ID efficiency", dict(cmap="viridis", vmin=lo, vmax=1)),
            f"effMC_idip_Z_{tag}": (z[..., q], rf"Z ($\mu^{{{sign}}}$) ID efficiency", dict(cmap="viridis", vmin=lo, vmax=1)),
            f"effMC_idip_ratio_{tag}": (
                ratio[..., q],
                rf"W / Z ID efficiency ($\mu^{{{sign}}}$)",
                dict(cmap="RdBu_r", norm=TwoSlopeNorm(1, 1 - half, 1 + half)),
            ),
        }
        for name, (vals, label, kw) in maps.items():
            fig, ax = plt.subplots(figsize=(12, 9))
            mesh = ax.pcolormesh(edges[0], edges[1], vals.T, rasterized=True, **kw)
            cb = fig.colorbar(mesh, ax=ax, pad=0.02)
            cb.set_label(label)
            cb.ax.ticklabel_format(useOffset=False)
            ax.set_xlabel(r"Muon $\eta$")
            ax.set_ylabel(r"Muon $p_{T}$ (GeV)")
            hep.cms.label(llabel="Simulation Work in progress", data=False, ax=ax, com=13, fontsize=22)
            plot_tools.save_pdf_and_png(args.outpath, name, fig)
            output_tools.write_logfile(args.outpath, name, args=args, wd=os.path.dirname(os.path.abspath(__file__)))
            plt.close(fig)
