"""Compare unfolded W and Z cross sections between fits with different efficiency models.

Each fit is a pair of rabbit input and fit result with the masked channels chW_masked and
chZ_masked. The cross sections in the masked channels depend on the log-normal nuisance
parameters only, sigma_b = sum_p N_bp exp(sum_i lnk_bpi theta_i), so projections, covariances
and impacts are computed here from the parameter covariance of the fit. Generator flow bins
are fitted but not part of the reported projections.

Impacts: groups of constrained nuisances as gaussian global impacts (cov(sigma, theta_i) for
unit priors); 'in-situ eff.' as the quadratic reduction of the uncertainty with the
unconstrained in-situ efficiency parameters fixed, which includes their statistical part.
"""

import argparse
import os

import matplotlib.pyplot as plt
import mplhep as hep
import numpy as np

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
        d = FitInputData(card)
        r = get_fitresult(result, result=name)
        self.edm = float(r["edmval"])
        h = r["parms"].get()
        names = np.array(h.axes["parms"]).astype(str)
        index = {n: i for i, n in enumerate(names)}
        self.systs = np.asarray(d.systs).astype(str)
        sel = np.array([index[n] for n in self.systs])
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
            norm, lnk = self.channel(d, info["start"], info["stop"])
            y0 = norm.sum(1)
            yp = norm * np.exp(np.einsum("bpi,i->bp", lnk, self.theta))
            jac = np.einsum("bp,bpi->bi", yp, lnk)
            axes = info["axes"]
            y = yp.sum(1)
            # MC statistical variance of the masked bins, uncorrelated with the fit
            mc = np.asarray(d.sumw2)[info["start"] : info["stop"]]
            mc = mc.reshape(len(mc), -1).sum(1)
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
        for key, m in r["mappings"].items():
            keep = key.split()[2:]
            if not key.startswith(f"Project {ch}") or keep != [
                n for n in names if n in keep
            ]:
                continue
            drop = tuple(i for i, n in enumerate(names) if n not in keep)
            y, mc, jac = [
                a.reshape(*shape, *a.shape[1:]).sum(axis=drop)
                for a in (c["y"], c["mc"], c["jac"])
            ]
            y, mc, jac = y.ravel(), mc.ravel(), jac.reshape(-1, len(self.systs))
            err = np.sqrt(np.einsum("bi,ij,bj->b", jac, self.cov, jac) + mc)
            hp = m["channels"][ch]["hist_postfit_inclusive"].get()
            v = hp.values(flow=c["flow"]).ravel()
            e = hp.variances(flow=c["flow"]).ravel() ** 0.5
            assert np.allclose(v, y, rtol=1e-6), key
            assert np.allclose(e, err, rtol=1e-3), (key, np.abs(e / err - 1).max())
            checked += 1
        assert checked, f"no projection of {ch} to compare with in the fit result"
        print(self.label, ch, "agrees with", checked, "projections of rabbit")

    @staticmethod
    def channel(d, start, stop):
        """norm [bins, procs] and dense lnk [bins, procs, systs] of a bin range"""
        import tensorflow as tf

        norm = d.norm if not d.sparse else tf.sparse.to_dense(tf.sparse.reorder(d.norm))
        norm = norm.numpy()[start:stop]
        if not d.sparse:
            lnk = d.logk.numpy()[start:stop]
            return norm, (lnk[..., 0, :] if lnk.ndim == 4 else lnk)
        # rows of logk are the non-zero entries of norm
        rows = d.norm.indices.numpy()
        pos = np.full(len(rows), -1)
        inside = (rows[:, 0] >= start) & (rows[:, 0] < stop)
        pos[inside] = np.arange(inside.sum())
        idx, val = d.logk.indices.numpy(), d.logk.values.numpy()
        keep = pos[idx[:, 0]] >= 0
        idx, val = idx[keep], val[keep]
        lnk = np.zeros((*norm.shape, d.nsyst))
        lnk[rows[idx[:, 0], 0] - start, rows[idx[:, 0], 1], idx[:, 1]] = val
        return norm, lnk

    def project(self, ch, var, split):
        """per split bin: prediction, cross section and jacobian over reported bins"""
        c = self.channels[ch]
        shape = [a.extent if c["flow"] else a.size for a in c["axes"]]
        names = [a.name for a in c["axes"]]
        # the Z cross section is inclusive in pT, the overflow is part of |Y|
        inner = tuple(
            (
                slice(None)
                if ch == "chZ_masked" and a.name != var
                else slice(lo, lo + a.size)
            )
            for a in c["axes"]
            for lo in [int(c["flow"] and a.traits.underflow)]
        )
        i, s = names.index(var), names.index(split) if split else None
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
                errs, ratios = [], []
                for f, (edges, out), color in zip(fits, projections, COLORS):
                    _, y0, y, mc, jac = out[n]
                    e = f.errors(y, mc, jac)
                    errs.append(e)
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
