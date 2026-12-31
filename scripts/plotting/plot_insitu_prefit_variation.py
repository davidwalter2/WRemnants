"""Prefit distributions of the in-situ efficiency fit with the up and down variation of the scale factor of one
step, read from the rabbit input: N(n) = N_nom exp(n lnK), applied in every fit bin and process.

One parameter in its eta (and charge) bin, and the same coefficient moved coherently in all eta bins and charges."""

import argparse
import os

import h5py
import matplotlib.pyplot as plt
import mplhep as hep
import numpy as np
from wums import ioutils, logging, output_tools, plot_tools

from wremnants.utilities.styles import styles

hep.style.use(hep.style.ROOT)

CHANNELS = {"Z": "ch0", "Z_failIso": "ch1", "Z_failHLT": "ch2", "Z_failID": "ch3", "W": "ch4"}
TITLES = {
    "Z": "Z, all pass",
    "Z_failIso": "Z, probe fails isolation",
    "Z_failHLT": "Z, probe fails HLT",
    "Z_failID": "Z, probe fails ID",
}
BLOCK = 2000  # fit bins per read of the lnK tensor


def label(var):
    l = styles.axis_labels[var]
    return l if isinstance(l, str) else f"{l['label']} ({l['unit']})"


def plot(outdir, name, args, x, xlabel, procs, nom, up, down, data, title, text):
    """nom, up, down: yields per process; data: None for simulation only"""
    width = np.diff(x)
    procs = [p for p in procs if nom[p].sum() > 1e-4 * sum(v.sum() for v in nom.values())]
    labels, colors, procs = styles.get_labels_colors_procs_sorted(procs)
    tot, tup, tdn = (sum(d.values()) for d in (nom, up, down))
    scale = 1e3 if (tot / width).max() > 3e3 else 1
    fig, (ax, rax) = plt.subplots(2, 1, figsize=(10, 10), sharex=True, gridspec_kw=dict(height_ratios=[2.4, 1], hspace=0.06))
    order = np.argsort([nom[p].sum() for p in procs])
    hep.histplot([nom[procs[i]] / width / scale for i in order], x, stack=True, histtype="fill", alpha=0.7, ax=ax,
                 label=[labels[i] for i in order], color=[colors[i] for i in order])
    for y, ls, l in ((tup, "-", r"Up ($n=+1$)"), (tdn, "--", r"Down ($n=-1$)")):
        hep.histplot(y / width / scale, x, ax=ax, color="black", ls=ls, lw=2, label=l)
        hep.histplot(y / tot, x, ax=rax, color="black", ls=ls, lw=2, edges=False)
    rax.axhline(1, color="grey", lw=1)
    dev = max(np.abs(tup / tot - 1).max(), np.abs(tdn / tot - 1).max())
    if data is not None:
        c = (x[1:] + x[:-1]) / 2
        kw = dict(color=styles.process_colors["Data"], marker="o", ms=6, ls="", capsize=0)
        ax.errorbar(c, data / width / scale, yerr=np.sqrt(data) / width / scale, label="Data", **kw)
        rax.errorbar(c, data / tot, yerr=np.sqrt(data) / tot, **kw)
        dev = max(dev, np.quantile(np.abs(data / tot - 1) + np.sqrt(data) / tot, 0.9))
    rax.set_ylim(max(0, 1 - 1.25 * dev), 1 + 1.25 * dev)
    rax.ticklabel_format(axis="y", useOffset=False)
    ax.set_ylim(0, 1.8 * max((tup / width).max(), (tdn / width).max()) / scale)
    ax.set_xlim(x[0], x[-1])
    ax.legend(loc="upper right", fontsize=20)
    ax.text(0.04, 0.95, title, transform=ax.transAxes, fontsize=21, fontweight="bold", va="top")
    ax.text(0.04, 0.88, text, transform=ax.transAxes, fontsize=19, va="top")
    unit = " / GeV" if "GeV" in xlabel else " / unit"
    ax.set_ylabel(f"Events{unit}" + (r" ($\times 10^{3}$)" if scale > 1 else ""))
    rax.set_ylabel("Ratio to nominal", loc="center", fontsize=22)
    rax.set_xlabel(xlabel)
    fig.align_ylabels()
    hep.cms.label(llabel="Work in progress" if data is not None else "Simulation Work in progress", data=data is not None, lumi=16.8 if data is not None else None, com=13, ax=ax, fontsize=20)
    plot_tools.save_pdf_and_png(outdir, name)
    output_tools.write_logfile(outdir, name, args=args, wd=os.path.dirname(__file__))
    plt.close(fig)
    r = lambda a: f"{(a / tot).min():.4f} to {(a / tot).max():.4f}"
    logger.info(f"{name}: up {r(tup)}, down {r(tdn)}" + (f", data/pred. {data.sum() / tot.sum():.4f}" if data is not None else ""))


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--infile", required=True, help="rabbit input")
    parser.add_argument("--etaBin", type=int, default=29)
    parser.add_argument("--coeff", default="cPt0_cUt0")
    parser.add_argument("-o", "--outpath", required=True)
    args = parser.parse_args()
    logger = logging.setup_logger(__file__, 3)
    outdir = output_tools.make_plot_dir(args.outpath)
    b, coeff = args.etaBin, args.coeff

    with h5py.File(args.infile) as f:
        meta = ioutils.pickle_load_h5py(f["meta"])
        assert meta["systematic_type"] == "log_normal"
        procs = [p.decode() for p in f["hprocs"][...]]
        systs = [s.decode() for s in f["hsysts"][...]]
        np_, ns = len(procs), len(systs)
        norm_all, data_all = f["hnorm"][...].reshape(-1, np_), f["hdata_obs"][...]
        # the variations: one parameter, and the coefficient moved in all eta bins and charges
        short = {"Iso": coeff, "HLT": coeff, "ID": coeff.split("_")[0]}
        single = {"Iso": f"effInsituIso_eta{b}_{coeff}", "HLT": f"effInsituHLT_eta{b}_qplus_{coeff}", "ID": f"effInsituID_eta{b}_qplus_{short['ID']}"}
        coherent = {s: [i for i, n in enumerate(systs) if n.startswith(f"effInsitu{s}_") and n.endswith("_" + short[s])] for s in short}
        assert [len(coherent[s]) for s in ("Iso", "HLT", "ID")] == [48, 96, 96], {s: len(v) for s, v in coherent.items()}
        insitu = sum(coherent.values(), [])
        H = {}
        offset = 0
        for c, info in meta["channel_info"].items():
            axes = info["axes"]
            shape = [a.size for a in axes]
            n = int(np.prod(shape))
            for key, ch in CHANNELS.items():
                if ch != c:
                    continue
                logk = {k: np.empty((n, np_)) for k in [*single, *(f"{s}_all" for s in coherent)]}
                n_dummy, y_dummy = 0, 0.0
                for i in range(0, n, BLOCK):
                    m = min(BLOCK, n - i)
                    t = f["hlogk"][(offset + i) * np_ * ns : (offset + i + m) * np_ * ns].reshape(m, np_, ns)
                    # rabbit stores log(1e-3) where the template is empty or changes sign with the variation: no
                    # physical variation, and it would add up in the coherent sum
                    dummy = np.isclose(t, np.log(1e-3))
                    filled = norm_all[offset + i : offset + i + m] != 0
                    n_dummy += (dummy[..., insitu].any(-1) & filled).sum()
                    y_dummy += np.abs(norm_all[offset + i : offset + i + m][dummy[..., insitu].any(-1) & filled]).sum()
                    t = np.where(dummy, 0.0, t)
                    for s in single:
                        logk[s][i : i + m] = t[..., systs.index(single[s])]
                        logk[f"{s}_all"][i : i + m] = t[..., coherent[s]].sum(-1)
                logger.info(f"{key}: {n_dummy} filled (bin, process) entries without a valid variation, {y_dummy:.2f} events in total")
                H[key] = (axes, shape, norm_all[offset : offset + n], data_all[offset : offset + n], logk)
            offset += n

    def project(key, sel, var_axis, variation, exclude=()):
        """sel: axis name -> bin; returns the edges, the yields per process (nominal, up, down) and the data"""
        axes, shape, norm, data, logk = H[key]
        names = [a.name for a in axes]
        idx = tuple(sel.get(n, slice(None)) for n in names)
        left = [n for n in names if n not in sel]
        s = tuple(i for i, n in enumerate(left) if n != var_axis)
        res = [{p: (norm[:, k] * np.exp(m * logk[variation][:, k])).reshape(shape)[idx].sum(s) for k, p in enumerate(procs) if p not in exclude} for m in (0, 1, -1)]
        return np.asarray(axes[names.index(var_axis)].edges), res, data.reshape(shape)[idx].sum(s)

    lo, hi = H["W"][0][0].edges[b : b + 2]
    bin_text = rf"${lo:.1f}<\mathit{{\eta}}^{{\mu}}<{hi:.1f}$"
    sf = {"Iso": "isolation", "HLT": "HLT", "ID": "ID"}
    for s in ("Iso", "HLT", "ID"):
        key = f"Z_fail{s}"
        sel = {"eta": b} if s == "Iso" else {"eta": b, "charge": 1}
        x, v, d = project(key, sel, "pt", s)
        plot(outdir, f"{key}_{single[s]}", args, x, label("pt"), procs, *v, d, TITLES[key],
             bin_text + ("" if s == "Iso" else r", $\mu^{+}$") + f"\n{sf[s]} SF, one parameter")
        text = f"{sf[s]} SF, all $\\mathit{{\\eta}}^{{\\mu}}$ bins together"
        x, v, d = project(key, {}, "pt", f"{s}_all")
        plot(outdir, f"{key}_effInsitu{s}_allEta_{short[s]}", args, x, label("pt"), procs, *v, d, TITLES[key], text)
        x, v, d = project("Z", {}, "ptll", f"{s}_all")
        x[-1] = min(x[-1], 100)
        plot(outdir, f"Z_pass_effInsitu{s}_allEta_{short[s]}", args, x, label("ptll"), procs, *v, d, TITLES["Z"], text)
    # the nonprompt background of the W channel is a function of the fit parameters, not in the prefit templates
    for iso, t in ((0, "W, isolated"), (1, "W, not isolated")):
        x, v, _ = project("W", {"eta": b, "relIso": iso, "mt": 2}, "pt", "Iso", exclude=("Fake",))
        plot(outdir, f"W_{'failIso' if iso else 'pass'}_{single['Iso']}", args, x, label("pt"), [p for p in procs if p != "Fake"], *v, None, t,
             bin_text + ", " + r"$\mathit{m}_{T}>40$ GeV" + "\nisolation SF, one parameter")
