"""Compare unfolded W and Z cross sections between fits with different efficiency models.

Each fit is a pair of rabbit input and fit result with the masked channels chW_masked and
chZ_masked. The masked channels must depend only on log-normal nuisance parameters and
independent MC statistics. Cards with beta variations require the full rabbit prediction
covariance. The reported projections exclude generator flow bins except for the inclusive
Z transverse momentum sum in the rapidity distribution.

Constrained nuisance groups use Gaussian global impacts (cov(sigma, theta_i) for unit
priors). The in-situ impact is the quadratic reduction of the uncertainty with the
unconstrained efficiency parameters fixed, including their statistical contribution.
"""

import argparse
import os
from types import SimpleNamespace

import h5py
import matplotlib.pyplot as plt
import mplhep as hep
import numpy as np
import tensorflow as tf

from rabbit.bbstat.bbstat import BinByBinStat
from rabbit.direct_hessian import _mthetaalpha_derivs
from rabbit.inputdata import FitInputData
from rabbit.io_tools import get_fitresult
from wums import logging, output_tools, plot_tools

hep.style.use(hep.style.ROOT)

VARIABLES = {
    "chW_masked": [
        ("ptGen", r"$p_{T}^{\mu}$ (GeV)", "qGen"),
        ("absEtaGen", r"$|\eta^{\mu}|$", "qGen"),
    ],
    "chZ_masked": [
        ("ptVGen", r"$p_{T}^{\mu\mu}$ (GeV)", None),
        ("absYVGen", r"$|Y^{\mu\mu}|$", None),
    ],
}
GROUPS = {
    "Muon eff. (prior)": "muon_eff_all",
    "Muon calibration": "muonCalibration",
    "Theory": "theory",
    "Backgrounds": "CMS_background",
    "Luminosity": "luminosity",
}
COLORS = ["#5790fc", "#e42536", "#964a8b", "#f89c20"]


class Fit:
    def __init__(self, card, result, label, name):
        self.label, self.name = label, name
        # Check before loading the potentially large response and logk tensors.
        with h5py.File(card, "r") as f:
            if "hbetavariations" in f:
                raise ValueError(
                    "Cards with beta variations require the reco-gen MC correlations "
                    "from rabbit. Use rabbit projections with --computeHistCov."
                )
        d = FitInputData(card, host_memory=True)
        if d.systematic_type != "log_normal":
            raise ValueError("The comparison requires log_normal systematics")
        r, meta = get_fitresult(result, result=name, meta=True)
        options = meta["meta_info"]["args"]
        if options.get("covarianceFit"):
            raise ValueError("The comparison does not support --covarianceFit")
        self.edm = float(r["edmval"])
        h = r["parms"].get()
        names = np.array(h.axes["parms"]).astype(str)
        index = {n: i for i, n in enumerate(names)}
        self.systs = np.asarray(d.systs).astype(str)
        sel = np.array([index[n] for n in self.systs], dtype=int)
        self.theta = h.values()[sel]
        self.cov = r["cov"].get().values()[np.ix_(sel, sel)]
        self.constrained = np.asarray(d.constraintweights) > 0
        self.groups = {
            g.decode(): np.asarray(i) for g, i in zip(d.systgroups, d.systgroupidxs)
        }
        self.channels = {}
        for ch in VARIABLES:
            if ch not in d.channel_info:
                continue
            info = d.channel_info[ch]
            flow = bool(info.get("flow"))
            start, stop = info["start"], info["stop"]
            norm, lnk = self.channel(d, start, stop)
            y0 = norm.sum(1)
            yp, jac = self.postfit(d, norm, lnk, self.theta)
            axes = info["axes"]
            y = yp.sum(1)
            mc = self.mc_variance(d, slice(start, stop), yp, options)
            self.channels[ch] = dict(axes=axes, flow=flow, y0=y0, y=y, mc=mc, jac=jac)
            self.validate(r, ch)
        lumi = [i for i, n in enumerate(self.systs) if n == "lumi"]
        print(label, "lumi", self.theta[lumi], np.sqrt(self.cov[lumi, lumi]))

    def validate(self, r, ch):
        """compare with the projections stored by rabbit, flow bins included"""
        c = self.channels[ch]
        names = [a.name for a in c["axes"]]
        shape = [a.extent if c["flow"] else a.size for a in c["axes"]]
        checked = 0
        for key, m in r.get("mappings", {}).items():
            fields = key.split()
            if fields[:2] != ["Project", ch]:
                continue
            # Project returns the axes in the requested order.
            keep = [names.index(n) for n in fields[2:]]
            drop = tuple(range(len(keep), len(names)))
            y, mc, jac = [
                np.moveaxis(
                    a.reshape(*shape, *a.shape[1:]), keep, range(len(keep))
                ).sum(axis=drop)
                for a in (c["y"], c["mc"], c["jac"])
            ]
            y, mc, jac = y.ravel(), mc.ravel(), jac.reshape(y.size, len(self.systs))
            err = np.sqrt(np.einsum("bi,ij,bj->b", jac, self.cov, jac) + mc)
            hp = m["channels"][ch]["hist_postfit_inclusive"].get()
            v = hp.values(flow=c["flow"]).ravel()
            variance = hp.variances(flow=c["flow"])
            if variance is None:
                raise ValueError(f"{key} needs rabbit --computeHistErrors")
            e = np.sqrt(variance.ravel())
            if v.shape != y.shape or not np.allclose(v, y, rtol=1e-6):
                raise ValueError(f"{key} yields disagree with rabbit")
            if not np.allclose(e, err, rtol=1e-3):
                raise ValueError(f"{key} uncertainties disagree with rabbit")
            checked += 1
        if not checked:
            raise ValueError(f"Need a rabbit Project mapping for {ch}")
        print(self.label, ch, "agrees with", checked, "projections of rabbit")

    @staticmethod
    def channel(d, start, stop):
        """Read one channel with average and optional half-difference columns."""
        width = d.nsyst if d.symmetric_tensor else 2 * d.nsyst
        if not d.sparse:
            norm = np.asarray(d.norm[start:stop])
            lnk = np.asarray(d.logk[start:stop]).reshape(*norm.shape, width)
            return norm, lnk
        # Both sparse tensors are row-sorted. Rows of logk index nonzero
        # entries of norm. Only expand the masked channel being plotted.
        rows = np.asarray(d.norm.indices)
        first, last = np.searchsorted(rows[:, 0], [start, stop])
        bins, procs = rows[first:last].T
        bins = bins - start
        norm = np.zeros((stop - start, d.nproc), dtype=d.dtype.as_numpy_dtype)
        norm[bins, procs] = d.norm.values[first:last]
        idx = np.asarray(d.logk.indices)
        lo, hi = np.searchsorted(idx[:, 0], [first, last])
        row, col = idx[lo:hi].T
        row = row - first
        lnk = np.zeros((*norm.shape, width), dtype=norm.dtype)
        lnk[bins[row], procs[row], col] = d.logk.values[lo:hi]
        return norm, lnk

    @staticmethod
    def postfit(d, norm, lnk, theta):
        """Use the fitter's interpolation and its derivative for asymmetric logk."""
        coefficients, derivative, _ = _mthetaalpha_derivs(
            SimpleNamespace(indata=d), tf.convert_to_tensor(theta, dtype=d.dtype)
        )
        yp = norm * np.exp(lnk @ coefficients.numpy().ravel())
        jac = np.einsum("bp,bpi->bi", yp, lnk)
        if derivative is not None:
            jac = jac[:, : d.nsyst] + jac[:, d.nsyst :] * derivative.numpy()
        return yp, jac

    @staticmethod
    def mc_variance(d, bins, yp, options):
        """Independent masked-bin variances at the fitted process yields."""
        if options.get("noBinByBinStat"):
            return np.zeros(len(yp))
        channel = SimpleNamespace(
            sumw=d.sumw[bins], sumw2=d.sumw2[bins], dtype=d.dtype, betavar=None
        )
        stat = BinByBinStat(
            channel,
            argparse.Namespace(**options),
            chisqFit=options.get("chisqFit", False),
            covarianceFit=False,
            data_cov_inv=None,
        )
        # The masked bins are unprofiled. Each beta shifts just one bin, so
        # differentiating their sum gives all bin derivatives in one pass.
        norm = tf.convert_to_tensor(yp, dtype=d.dtype)
        with tf.GradientTape() as tape:
            tape.watch(stat.ubeta)
            yields, _, _ = stat.profile_and_apply(
                tf.reduce_sum(norm, axis=1), norm, None, None, None, profile=False
            )
        shift = tape.gradient(yields, stat.ubeta) * stat._constraint_width()
        return np.square(shift.numpy()).reshape(len(yp), -1).sum(axis=1)

    def project(self, ch, var, split):
        """per split bin: prediction, cross section and jacobian over reported bins"""
        c = self.channels[ch]
        shape = [a.extent if c["flow"] else a.size for a in c["axes"]]
        names = [a.name for a in c["axes"]]
        # the Z cross section is inclusive in pT, the overflow is part of |Y|
        inner = tuple(
            (
                slice(None)
                if ch == "chZ_masked" and var == "absYVGen" and a.name == "ptVGen"
                else slice(lo, lo + a.size)
            )
            for a in c["axes"]
            for lo in [int(c["flow"] and a.traits.underflow)]
        )
        i, s = names.index(var), names.index(split) if split else None
        if split and c["axes"][s].size != 2:
            raise ValueError(f"{ch} needs both charge bins in {split}")
        out = []
        for k in range(c["axes"][s].size) if split else [None]:
            arrs = []
            for a in (c["y0"], c["y"], c["mc"], c["jac"]):
                a = a.reshape(*shape, *a.shape[1:])[inner]
                if split:
                    a = np.take(a, [k], axis=s)
                arrs.append(a.sum(axis=tuple(j for j in range(len(shape)) if j != i)))
            out.append((k, *arrs))
        return c["axes"][i].edges, out

    def errors(self, y, mc, jac):
        jac = jac / y[:, None]
        cj = jac @ self.cov
        res = {"Total": np.sqrt(np.einsum("bi,bi->b", cj, jac) + mc / y**2)}
        for label, g in GROUPS.items():
            if g in self.groups:
                i = self.groups[g][self.constrained[self.groups[g]]]
                res[label] = np.sqrt((cj[:, i] ** 2).sum(1))
        if "muonInsituEff" in self.groups:
            i = self.groups["muonInsituEff"]
            i = i[np.abs(self.cov[i, i]) > 0]
            x = np.linalg.solve(self.cov[np.ix_(i, i)], cj[:, i].T).T
            res["In-situ eff."] = np.sqrt(np.einsum("bi,bi->b", x, cj[:, i]))
        const = np.flatnonzero(self.constrained)
        syst2 = (cj[:, const] ** 2).sum(1)
        res["Stat. + unconstrained"] = np.sqrt(
            np.clip(res["Total"] ** 2 - syst2, 0, None)
        )
        return res


def step(ax, edges, y, **kw):
    ax.stairs(y, edges, baseline=None, linewidth=2, **kw)


def finish(fig, ax, args, name):
    plot_tools.add_decor(
        ax, "CMS", "Work in progress", data=args.result != "asimov", lumi=16.8, loc=0
    )
    plot_tools.save_pdf_and_png(args.outpath, name)
    output_tools.write_logfile(
        args.outpath, name, args=args, wd=os.path.dirname(os.path.abspath(__file__))
    )
    plt.close(fig)


def main():
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument(
        "--fit",
        nargs=3,
        action="append",
        metavar=("CARD", "RESULT", "LABEL"),
        required=True,
    )
    p.add_argument("--result", default=None, help="result key in the file, e.g. asimov")
    p.add_argument("-o", "--outpath", required=True)
    p.add_argument("--postfix", default="")
    args = p.parse_args()
    if len(args.fit) > len(COLORS):
        p.error(f"Up to {len(COLORS)} fits can be compared")
    logging.setup_logger(__file__)
    os.makedirs(args.outpath, exist_ok=True)
    fits = [Fit(c, r, label, args.result) for c, r, label in args.fit]
    post = f"_{args.postfix}" if args.postfix else ""
    for f in fits:
        print(f.label, "edm", f.edm)

    for ch, variables in VARIABLES.items():
        if any(ch not in f.channels for f in fits):
            print(f"{ch} is not in all fits, skip it")
            continue
        for var, xlabel, split in variables:
            projections = [f.project(ch, var, split) for f in fits]
            if any(
                not np.array_equal(edges, projections[0][0]) for edges, _ in projections
            ):
                raise ValueError(f"Cannot compare different bin edges for {ch} {var}")
            for n in range(len(projections[0][1])):
                k = projections[0][1][n][0]
                suffix = {None: "", 0: "_minus", 1: "_plus"}[k]
                boson = {None: "Z", 0: "$W^{-}$", 1: "$W^{+}$"}[k]
                fig, (a1, a3, a2) = plt.subplots(
                    3,
                    1,
                    sharex=True,
                    figsize=(10, 14),
                    gridspec_kw=dict(hspace=0.08, height_ratios=[3, 2, 3]),
                )
                ratios = []
                for f, (edges, out), color in zip(fits, projections, COLORS):
                    _, y0, y, mc, jac = out[n]
                    if np.any(y0 <= 0) or np.any(y <= 0):
                        raise ValueError(
                            f"{f.label} needs positive yields for {ch} {var}{suffix}"
                        )
                    e = f.errors(y, mc, jac)
                    r, s = y / y0, y / y0 * e["Total"]
                    ratios.append(r)
                    step(a1, edges, r, color=color, label=f"{boson}, {f.label}")
                    if len(ratios) > 1:
                        q = r / ratios[0]
                        step(a3, edges, 100 * (q - 1), color=color)
                        print(ch, var, suffix, f"{f.label} / {fits[0].label} - 1 (%)")
                        print("  ", np.round(100 * (q - 1), 2))
                    a1.stairs(
                        r + s, edges, baseline=r - s, fill=True, color=color, alpha=0.25
                    )
                    step(
                        a2,
                        edges,
                        100 * e["Total"],
                        color=color,
                        label=f"{f.label}, total",
                    )
                    eff = "In-situ eff." if "In-situ eff." in e else "Muon eff. (prior)"
                    if eff not in e:
                        raise ValueError(
                            f"{f.label} lacks the muonInsituEff or muon_eff_all group"
                        )
                    step(
                        a2,
                        edges,
                        100 * e[eff],
                        color=color,
                        linestyle="--",
                        label=f"{f.label}, efficiency",
                    )
                    print(ch, var, suffix, f.label, "sigma/pred", np.round(r, 4))
                    for g, v in e.items():
                        print(f"   {g:24s} %", np.round(100 * v, 3))
                a1.axhline(1, color="grey", linewidth=1)
                a3.axhline(0, color="grey", linewidth=1)
                a3.set_ylabel("Shift (%)")
                a1.set_ylabel("Unfolded / prediction")
                a2.set_ylabel("Relative uncertainty (%)")
                a2.set_xlabel(xlabel)
                a2.set_ylim(0, 1.5 * a2.get_ylim()[1])
                a2.set_xlim(edges[0], edges[-1])
                for a in (a1, a2):
                    a.legend(fontsize=16, loc="upper right")
                lo, hi = a1.get_ylim()
                a1.set_ylim(lo, hi + 0.4 * (hi - lo))
                finish(fig, a1, args, f"xsec_{ch[2]}_{var}{suffix}{post}")


if __name__ == "__main__":
    main()
