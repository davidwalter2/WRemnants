"""Is there a combination of the dimuon kinematics in which the MC trigger and isolation efficiencies of
a muon are the same function for all event topologies (Z, low-mass Drell-Yan, Upsilon, J/psi)?

Input: mz_dilepton.py output with --muonEfficiencyHists, histograms (muons passing the medium ID)
  muonEffKin_trigMuon:   eta, pt, ut, ptll, passTrigger, passIso, mll
  muonEffKinDR_trigMuon: eta, pt, ut, dRll, passTrigger, passIso, mll
with the mass in fine logarithmic bins; ut is the muon pt projected on the reconstructed dimuon pt.
Recoil-based versions (coarse mass bins):
  muonEffKinRecoil{DeepMETPVRobust,RawMET}_trigMuon: eta, pt, ut, utRec, passTrigger, passIso, mll
  muonEffKinRecoilBoson_trigMuon:                    eta, pt, ptll, uparB, passTrigger, passIso, mll
utRec is ut with the boson taken from the hadronic recoil (MET + both muons) instead of the dimuon,
i.e. minus the recoil component parallel to the muon; uparB is minus the recoil component along the
dimuon direction (equal to ptll for a perfectly measured recoil).

The same in the single-muon W selection, split by the low-mass dimuon veto (mw_with_mu_eta_pt.py
--makeMCefficiency --noLowMassDimuonVeto of the study worktree; sample sets 'defaultW' and 'w_*'):
  yieldsForWeffMC_kin_{passVeto,failVeto}:   eta, pt, ut, prod, passMT, passTrigger, passIso, mll
  yieldsForWeffMC_kinDR_{passVeto,failVeto}: eta, pt, ut, dRll, ptRatio, passMT, passTrigger, passIso, mll
where the partner muon is in general not reconstructed, so the pair is the generated one: ut is the
pt of the generated muon pair projected on the direction of the muon, mll the mass of the pair (for
the W, in the first histogram only: the generated boson for both), dRll the separation of the two
generated muons and ptRatio the generated partner pt over the muon pt. Several --hist are summed
(pass + fail = no veto); --select passMT=1 keeps the events with mT > 40 GeV.

A variable is an expression of the axes between pt and mll of the histogram (ut, ptll, dR, utRec,
uparB), of m and of pt, evaluated at the bin centres, e.g. "ut/m". Several expressions separated by ';' make a multi-dimensional map.

For each variable x:
  - the efficiency of every sample vs x, for a fixed muon pt range (the curves coincide if the
    efficiency depends on the topology only through x);
  - a closure matrix: the efficiency map of a reference sample R in (eta, pt, x), applied to the
    population of sample S, against the efficiency of S: eps_S / eps_R->S, with the fraction of S
    that falls in bins populated by R (a map can only be transferred where R has events).
"""

import argparse
import datetime
import os

import h5py
import matplotlib
import matplotlib.pyplot as plt
import mplhep as hep
import numpy as np

from compare_muon_efficiency_activity import arrays, dims
from wums import ioutils, logging, output_tools, plot_tools

hep.style.use(hep.style.ROOT)
logger = logging.child_logger(__name__)

_DY = ["Zmumu_2016PostVFP", "Zmumu10to50_2016PostVFP", "Zmumu2to10_2016PostVFP"]
_DY02 = "Zmumu0p2to2_2016PostVFP"  # DY 2m_mu < m < 2 GeV
_Y = "Upsilon{}SToMuMu_2016PostVFP"
_JPSI, _PSI2S = "JPsiToMuMu_2016PostVFP", "Psi2SToMuMu_2016PostVFP"
_WY, _WJPSI, _WPSI2S = (8.5, 11.5), (2.7, 3.4), (3.4, 4.1)
# production of the onium ('prod' axis of muonEffKinProd_trigMuon)
DIRECT, FROM_CHI, FROM_S = {"prod": 0}, {"prod": 1}, {"prod": 2}
# nominal masses: for a sample of a single resonance the expressions use these instead of the
# reconstructed mass (whose bins cut through the peaks and separate e.g. the radiative tail)
MASS = {
    _JPSI: 3.0969,
    _PSI2S: 3.6861,
    _Y.format(1): 9.4603,
    _Y.format(2): 10.0233,
    _Y.format(3): 10.3552,
}
# bin edges for known variables (otherwise equal-population bins of the pooled samples)
DEFAULT_EDGES = {
    "ut/m": [-1, 0, 0.25, 0.5, 1, 1.5, 2, 2.5, 3, 3.5, 4, 4.5, 5, 5.5, 6, 7, 8, 9, 10, 11, 12, 14, 16, 20, 25, 30, 40, 60, 80, 100, 130, 170, 250, 400],
    "ut/pt": [-1.5, 0, 0.25, 0.5, 0.75, 0.9, 1.0, 1.1, 1.2, 1.35, 1.5, 1.75, 2, 2.5, 3, 4],
    "ut": [-40, -15, 0, 10, 20, 25, 30, 35, 40, 45, 50, 55, 60, 70, 80, 101],
}


# fixed edges on the granularity of the axes of yieldsForWeffMC_kinDR, for one-dimensional variables
# only (the same bins for all selections; maps in several variables use equal-population bins)
DEFAULT_EDGES_1D = {
    "dR": [0.001, 0.005, 0.01, 0.02, 0.03, 0.05, 0.07, 0.1, 0.15, 0.2, 0.3, 0.4, 0.6, 1.0, 2.0, 3.0, 4.0, 5.0, 5.5],
    "ptRatio": [0.003, 0.01, 0.02, 0.03, 0.04, 0.06, 0.08, 0.1, 0.15, 0.2, 0.3, 0.5, 0.7, 1.0, 1.5, 1.75],
}


def nominal_mass(sample):
    """The nominal mass of a sample made of a single resonance, else None."""
    datasets = sample[1]
    return MASS.get(datasets[0]) if len(datasets) == 1 else None
# sample: (label, datasets, mll window by bin centre, color, marker, selection {axis: bin index})
SAMPLE_SETS = {
    "default": {
        "Z": (r"DY $m_{\mu\mu}$ 60-120", _DY[:1], (60, 128), "black", "o", {}),
        "DY10to50": (r"DY 10-50", _DY[1:2], (10.5, 50), "#5790fc", "o", {}),
        "DY2to10": (r"DY 2-10", _DY[2:], (2, 10.5), "#964a8b", "o", {}),
        "DY0p2to2": (r"DY $2m_\mu$-2", [_DY02], (0.19, 2), "#a96b59", "o", {}),
        "Upsilon": (
            r"$\Upsilon$(1S,2S,3S)",
            [_Y.format(i) for i in (1, 2, 3)],
            _WY,
            "#e42536",
            "o",
            {},
        ),
        "JPsi": (r"J/$\psi$", [_JPSI], _WJPSI, "#f89c20", "o", {}),
    },
    # each resonance on its own; Y(3S) and psi(2S) are direct only, Y(2S) has the Y(3S) feed-down,
    # Y(1S) and J/psi all feed-down
    "resonances": {
        "DY": (r"DY, all $m_{\mu\mu}$", _DY, (2, 128), "black", "o", {}),
        "Upsilon1S": (r"$\Upsilon$(1S)", [_Y.format(1)], _WY, "#e42536", "o", {}),
        "Upsilon2S": (r"$\Upsilon$(2S)", [_Y.format(2)], _WY, "#e42536", "s", {}),
        "Upsilon3S": (r"$\Upsilon$(3S), direct only", [_Y.format(3)], _WY, "#e42536", "^", {}),
        "JPsi": (r"J/$\psi$", [_JPSI], _WJPSI, "#f89c20", "o", {}),
        "Psi2S": (r"$\psi$(2S), direct only", [_PSI2S], _WPSI2S, "#f89c20", "^", {}),
    },
    # split by the generator-level origin of the onium
    "charmonium": {
        "DY": (r"DY, all $m_{\mu\mu}$", _DY, (2, 128), "black", "o", {}),
        "JPsi_direct": (r"J/$\psi$ direct", [_JPSI], _WJPSI, "#f89c20", "o", DIRECT),
        "JPsi_chi": (r"J/$\psi$ from $\chi_c$", [_JPSI], _WJPSI, "#e42536", "s", FROM_CHI),
        "JPsi_psi2S": (r"J/$\psi$ from $\psi$(2S)", [_JPSI], _WJPSI, "#964a8b", "D", FROM_S),
        "Psi2S": (r"$\psi$(2S) (direct)", [_PSI2S], _WPSI2S, "#5790fc", "^", {}),
    },
    "bottomonium": {
        "DY": (r"DY, all $m_{\mu\mu}$", _DY, (2, 128), "black", "o", {}),
        "Upsilon1S_direct": (r"$\Upsilon$(1S) direct", [_Y.format(1)], _WY, "#f89c20", "o", DIRECT),
        "Upsilon1S_chi": (r"$\Upsilon$(1S) from $\chi_b$", [_Y.format(1)], _WY, "#e42536", "s", FROM_CHI),
        "Upsilon1S_higherS": (r"$\Upsilon$(1S) from $\Upsilon$(2S,3S)", [_Y.format(1)], _WY, "#964a8b", "D", FROM_S),
        "Upsilon2S_direct": (r"$\Upsilon$(2S) direct", [_Y.format(2)], _WY, "#9c9ca1", "v", DIRECT),
        "Upsilon2S_3S": (r"$\Upsilon$(2S) from $\Upsilon$(3S)", [_Y.format(2)], _WY, "#7a21dd", "P", FROM_S),
        "Upsilon3S": (r"$\Upsilon$(3S) (direct)", [_Y.format(3)], _WY, "#5790fc", "^", {}),
    },
}
# direct production only, all five states
SAMPLE_SETS["direct"] = {
    "DY": SAMPLE_SETS["resonances"]["DY"],
    "JPsi_direct": (r"J/$\psi$ direct", [_JPSI], _WJPSI, "#f89c20", "o", DIRECT),
    "Psi2S": (r"$\psi$(2S) (direct)", [_PSI2S], _WPSI2S, "#f89c20", "^", {}),
    "Upsilon1S_direct": (r"$\Upsilon$(1S) direct", [_Y.format(1)], _WY, "#e42536", "o", DIRECT),
    "Upsilon2S_direct": (r"$\Upsilon$(2S) direct", [_Y.format(2)], _WY, "#e42536", "s", DIRECT),
    "Upsilon3S": (r"$\Upsilon$(3S) (direct)", [_Y.format(3)], _WY, "#e42536", "^", {}),
}
# the single-muon W selection: the mass is that of the generated pair, so there are no mass windows
# (single resonances use the nominal mass anyway), and the DY spectrum starts at the threshold.
# A sample without a marker is not drawn (closure table only).
_WALL = (0.2, 133)
_DYW = [*_DY, "Zmumu0p2to2_2016PostVFP"]
_W = ["Wplusmunu_2016PostVFP", "Wminusmunu_2016PostVFP"]


def _w_selection(samples):
    out = {}
    for k, (label, datasets, _, color, marker, selection) in samples.items():
        if k == "DY":
            label, datasets = r"DY, all $m_{\mu\mu}$", _DYW
        out[k] = (label, datasets, _WALL, color, marker, selection)
    return out


for _set in ("resonances", "charmonium", "bottomonium", "direct"):
    SAMPLE_SETS[f"w_{_set}"] = _w_selection(SAMPLE_SETS[_set])
SAMPLE_SETS["w_resonances"]["W"] = (r"W", _W, _WALL, "#9c9ca1", None, {})
# the default samples with the mass windows on the generated pair mass, and the W
SAMPLE_SETS["defaultW"] = {
    "W": (r"W", _W, (40, 128), "#9c9ca1", "s", {}),
    **SAMPLE_SETS["default"],
}
# references for the closure matrix: {name: samples whose sum makes the reference map}
REFERENCE_SETS = {
    "default": {
        "Z": ["Z"],
        "DYall": ["Z", "DY10to50", "DY2to10", "DY0p2to2"],
        "DY10to50": ["DY10to50"],
        "DY2to10": ["DY2to10"],
        "DY0p2to2": ["DY0p2to2"],
        "Upsilon": ["Upsilon"],
        "JPsi": ["JPsi"],
    },
    "resonances": {"DY": ["DY"], "Upsilon3S": ["Upsilon3S"], "Psi2S": ["Psi2S"]},
    "charmonium": {"DY": ["DY"], "Psi2S": ["Psi2S"], "JPsi_direct": ["JPsi_direct"]},
    "bottomonium": {"DY": ["DY"], "Upsilon3S": ["Upsilon3S"], "Upsilon1S_direct": ["Upsilon1S_direct"]},
    "direct": {
        "DY": ["DY"],
        "Psi2S": ["Psi2S"],
        "JPsi_direct": ["JPsi_direct"],
        "Upsilon3S": ["Upsilon3S"],
        "Upsilon_direct": ["Upsilon1S_direct", "Upsilon2S_direct", "Upsilon3S"],
    },
}
for _set in ("resonances", "charmonium", "bottomonium", "direct"):
    REFERENCE_SETS[f"w_{_set}"] = REFERENCE_SETS[_set]
REFERENCE_SETS["defaultW"] = {"W": ["W"], **REFERENCE_SETS["default"]}
STEPS = {
    "trigger": "P(trigger | ID)",
    "iso": "P(iso | ID, trigger)",
    "trigiso": "P(trigger, iso | ID)",
}
# names of the axes in the expressions (default: the axis name)
NAMES = {"dRll": "dR", "mll": "m"}


def parse_args():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("infile")
    parser.add_argument(
        "--hist", nargs="+", default=["muonEffKin_trigMuon"], help="Histogram(s), summed"
    )
    parser.add_argument(
        "--select",
        nargs="*",
        default=[],
        help="Keep one bin of an axis for all samples, as <axis>=<bin index> (e.g. passMT=1)",
    )
    parser.add_argument(
        "--xlim", type=float, nargs=2, default=None, help="x range of the efficiency plots"
    )
    parser.add_argument(
        "--ylim", type=float, nargs=2, default=[0.2, 1.05], help="y range of the efficiency plots"
    )
    parser.add_argument(
        "--xscale",
        default=None,
        choices=["linear", "log", "symlog"],
        help="x scale of the efficiency plots (default: log for positive x over more than a factor "
        "30, else linear; symlog is linear within |x| < 1)",
    )
    parser.add_argument("--noSummary", action="store_true", help="Plots only, no closure tables")
    parser.add_argument("--legendTitle", default=None, help="Title of the legend")
    parser.add_argument(
        "--fixedEdges",
        action="store_true",
        help="Fixed bin edges for dR and ptRatio (axes of yieldsForWeffMC_kinDR) instead of "
        "equal-population bins",
    )
    parser.add_argument(
        "--sampleSet",
        default="default",
        choices=list(SAMPLE_SETS),
        help="Samples to compare ('charmonium' and 'bottomonium' need muonEffKinProd_trigMuon)",
    )
    parser.add_argument(
        "--vars",
        nargs="+",
        default=["ut", "ut/m", "m*ut", "ut+m", "ptll/m"],
        help="Expressions of ut, m, pt, ptll (or dR); ';' separates the dimensions of a map",
    )
    parser.add_argument("--nbins", type=int, default=20, help="Bins in x (per dimension)")
    parser.add_argument(
        "--edges",
        type=float,
        nargs="+",
        default=None,
        help="Bin edges in x for a one-dimensional variable (default: built-in edges for ut/m, "
        "ut/pt and ut, else equal-population bins)",
    )
    parser.add_argument(
        "--minNeff",
        type=float,
        default=20,
        help="Effective number of events a reference needs in a map bin",
    )
    parser.add_argument(
        "--ptRange",
        type=float,
        nargs=2,
        default=[30, 42],
        help="Muon pt range of the efficiency-vs-x plots",
    )
    parser.add_argument("--steps", nargs="+", default=list(STEPS), choices=list(STEPS))
    parser.add_argument("--outpath", default=None)
    parser.add_argument("--postfix", default="", help="Postfix of the plot and summary files")
    parser.add_argument("--title", default="CMS")
    parser.add_argument("--subtitle", default="Work in progress")
    return parser.parse_args()


def centers(ax):
    """Bin centres including flow bins (geometric centres for the mass)."""
    e = ax.edges
    c = list(np.sqrt(e[1:] * e[:-1]) if ax.name == "mll" else 0.5 * (e[1:] + e[:-1]))
    if ax.traits.underflow:
        c = [e[0] - 2 * (e[1] - e[0])] + c
    if ax.traits.overflow:
        c = c + [e[-1] + 0.25 * (e[-1] - e[-2])]
    return np.array(c)


def load(infile, histnames, steps, samples, select=None):
    """{sample: {step: (pass, total, w2 pass, w2 total)}} vs (eta, pt, ut, ptll|dRll, mll), and the
    axes. Mass bins outside the window of a sample, and the bins outside its selection, are emptied."""
    out, axes = {}, None
    with h5py.File(infile, "r") as f:
        for s, (_, datasets, (lo, hi), _, _, selection) in samples.items():
            h = None
            for d in datasets:
                r = ioutils.pickle_load_h5py(f[d])
                hd = sum(r["output"][n].get() for n in histnames)
                hd = hd * (r["dataset"]["xsec"] / r["weight_sum"])
                h = hd if h is None else h + hd
            if axes is None:
                axes = {a.name: a for a in h.axes}
                alldims = dims(h)
                assert alldims[-1] == "mll" and alldims[:2] == ["eta", "pt"], alldims
            m = centers(h.axes["mll"])
            keep = (m >= lo) & (m < hi)
            for name, index in {**(select or {}), **selection}.items():
                # keep one bin of an axis (no flow bins on such axes)
                k = alldims.index(name)
                shape = [1] * len(alldims)
                shape[k] = -1
                onehot = np.zeros(len(centers(h.axes[name])))
                onehot[index] = 1
                keep = keep * onehot.reshape(shape)
            out[s] = {}
            for step in steps:
                p, t = arrays(h, step)
                w2p, w2t = arrays(h, step, variances=True)
                out[s][step] = tuple(a * keep for a in (p, t, w2p, w2t))
    return out, axes, alldims


def evaluate(exprs, axes, alldims, mass=None):
    """The expressions on the grid of bin centres of (pt, ut, ptll|dRll, mll): list of arrays.
    With `mass`, m is that constant instead of the reconstructed mass."""
    grid = alldims[1:]
    ns = {"np": np, "abs": np.abs, "sqrt": np.sqrt, "log": np.log, "maximum": np.maximum}
    for i, d in enumerate(grid):
        shape = [1] * len(grid)
        shape[i] = -1
        ns[NAMES.get(d, d)] = centers(axes[d]).reshape(shape)
    if mass is not None:
        ns["m"] = np.full_like(ns["m"], mass, dtype=float)
    full = tuple(len(centers(axes[d])) for d in grid)
    return [np.broadcast_to(eval(e, {"__builtins__": {}}, ns), full) for e in exprs]


def quantile_edges(x, weights, nbins):
    """Bin edges with equal populations of the pooled, per-sample normalised weights (x and weights
    per sample)."""
    xs = np.concatenate([a.ravel() for a in x])
    ws = np.concatenate([w.ravel() / w.sum() for w in weights])
    order = np.argsort(xs, kind="stable")
    xs, cdf = xs[order], np.cumsum(ws[order])
    cdf /= cdf[-1]
    edges = np.unique(np.interp(np.linspace(0, 1, nbins + 1), cdf, xs))
    # x takes discrete values (bin centres): keep edges between distinct values
    return edges


def rebin(arrs, index, nx):
    """Sum (eta, pt, kinematic grid) arrays into (eta, pt, x bin) with the x bin index (pt, grid)."""
    out = []
    for a in arrs:
        neta, npt = a.shape[:2]
        r = np.zeros((neta, npt, nx))
        for j in range(npt):
            idx = index[j].ravel()
            for i in range(neta):
                r[i, j] = np.bincount(idx, weights=a[i, j].ravel(), minlength=nx)
        out.append(r)
    return out


def main():
    args = parse_args()
    today = datetime.date.today().strftime("%y%m%d")
    outdir = output_tools.make_plot_dir(
        args.outpath
        or os.path.expanduser(f"~/public_html/CMS/WMass/{today}_muonEfficiencyMC_kinematics/")
    )
    wd = os.path.dirname(os.path.abspath(__file__))
    SAMPLES, REFERENCES = SAMPLE_SETS[args.sampleSet], REFERENCE_SETS[args.sampleSet]
    setname = args.sampleSet.removeprefix("w_")
    select = {k: int(v) for k, v in (x.split("=") for x in args.select)}
    data, axes, alldims = load(args.infile, args.hist, args.steps, SAMPLES, select)
    pt_edges = axes["pt"].edges
    ptsel = (pt_edges[:-1] >= args.ptRange[0]) & (pt_edges[1:] <= args.ptRange[1])
    lines = []
    for var in args.vars:
        exprs = var.split(";")
        # the expressions per sample (nominal mass for single resonances)
        xs = {s: evaluate(exprs, axes, alldims, nominal_mass(SAMPLES[s])) for s in SAMPLES}
        nb = args.nbins if len(exprs) == 1 else max(4, int(round(args.nbins ** (1.5 / len(exprs)) / 2)))
        # population of each sample on the (pt, grid), summed over eta, for the binning
        step0 = args.steps[0]
        pops = {s: data[s][step0][1].sum(axis=0) for s in SAMPLES}
        index, nx, edges = {s: 0 for s in SAMPLES}, 1, []
        for i, expr in enumerate(exprs):
            if args.edges and len(exprs) == 1:
                e = np.array(args.edges)
            elif expr.replace(" ", "") in DEFAULT_EDGES:
                e = np.array(DEFAULT_EDGES[expr.replace(" ", "")], dtype=float)
            elif args.fixedEdges and len(exprs) == 1 and expr.replace(" ", "") in DEFAULT_EDGES_1D:
                e = np.array(DEFAULT_EDGES_1D[expr.replace(" ", "")], dtype=float)
            else:
                e = quantile_edges([xs[s][i] for s in SAMPLES], [pops[s] for s in SAMPLES], nb)
            for s in SAMPLES:
                k = np.clip(np.digitize(xs[s][i], e[1:-1]), 0, len(e) - 2)
                index[s] = index[s] * (len(e) - 1) + k
            nx *= len(e) - 1
            edges.append(e)
        tag = (
            var.replace("/", "_over_").replace("*", "_times_").replace("+", "_plus_")
            .replace("-", "_minus_").replace(";", "__").replace("(", "").replace(")", "")
            .replace(" ", "")
        )
        lines += [f"## x = {var}", ""]
        if len(exprs) == 1:
            lines += ["x bin edges: " + ", ".join(f"{v:.3g}" for v in edges[0]), ""]

        binned = {
            s: {step: rebin(data[s][step], index[s], nx) for step in args.steps}
            for s in SAMPLES
        }
        if len(exprs) == 1:
            fig, axs = plt.subplots(
                len(args.steps), 1, figsize=(9, 2.4 + 2.9 * len(args.steps)), sharex=True, squeeze=False
            )
            axs = axs[:, 0]
            e = edges[0]
            xc = 0.5 * (e[1:] + e[:-1])
            use_log = e[0] > 0 and e[-1] / e[0] > 30
            if use_log:
                xc = np.sqrt(e[1:] * e[:-1])
        for istep, step in enumerate(args.steps):
            lines += [
                f"### {step}: {STEPS[step]}",
                "",
                "eps_S / eps_R->S (fraction of S in bins populated by R); map of R in (eta, pt, x)",
                "",
                "| S \\ R | eps_S | " + " | ".join(REFERENCES) + " |",
                "|---|---|" + "---|" * len(REFERENCES),
            ]
            for s in SAMPLES:
                sp, st, sw2p, sw2t = binned[s][step]
                row = [f"{sp.sum() / st.sum():.3f}"]
                for rname, members in REFERENCES.items():
                    if members == [s]:
                        row.append("-")
                        continue
                    rp, rt, _, rw2t = (sum(binned[m][step][i] for m in members) for i in range(4))
                    with np.errstate(divide="ignore", invalid="ignore"):
                        eps_r = np.nan_to_num(rp / rt)
                        neff = np.nan_to_num(rt**2 / rw2t)
                    sel = (neff >= args.minNeff) & (st > 0)
                    cov = st[sel].sum() / st.sum()
                    if cov < 0.02:
                        row.append(f"n/a ({100 * cov:.0f}%)")
                        continue
                    row.append(f"{sp[sel].sum() / (st[sel] * eps_r[sel]).sum():.3f} ({100 * cov:.0f}%)")
                lines.append(f"| {s} | " + " | ".join(row) + " |")
            lines.append("")
            if len(exprs) == 1:
                ax = axs[istep]
                for s, (label, _, _, color, marker, _) in SAMPLES.items():
                    if marker is None:
                        continue
                    sp, st, sw2p, sw2t = (a[:, ptsel].sum(axis=(0, 1)) for a in binned[s][step])
                    with np.errstate(divide="ignore", invalid="ignore"):
                        eff = sp / st
                        err = np.sqrt(sw2p * (1 - eff) ** 2 + (sw2t - sw2p) * eff**2) / st
                        neff = st**2 / sw2t
                    ok = np.nan_to_num(neff) >= 50
                    ax.errorbar(
                        xc[ok], eff[ok], yerr=err[ok], fmt=marker + "-", ms=5, lw=0.8, color=color, label=label
                    )
                ax.set_ylabel(STEPS[step], fontsize=15)
                ax.set_ylim(*args.ylim)
        if len(exprs) == 1:
            if args.xscale == "symlog":
                axs[-1].set_xscale("symlog", linthresh=1, linscale=0.5)
                axs[-1].set_xlim(e[0] - 0.2, e[-1] * 1.1)
                ticks = [t for t in (-1, 0, 1, 10, 100, 1000) if e[0] - 0.2 <= t <= e[-1] * 1.1]
                axs[-1].set_xticks(ticks, [f"{t:g}" for t in ticks])
                axs[-1].xaxis.set_minor_locator(
                    matplotlib.ticker.SymmetricalLogLocator(base=10, linthresh=1, subs=range(2, 10))
                )
            elif args.xscale == "log" or (args.xscale is None and use_log):
                axs[-1].set_xscale("log")
            if args.xlim:
                axs[-1].set_xlim(*args.xlim)
            axs[-1].set_xlabel(f"x = {var}   (ut, ptll, m, pt in GeV)")
            ptlabel = rf"${args.ptRange[0]:g} < p_T^\mu < {args.ptRange[1]:g}$ GeV"
            legend = axs[-1].legend(
                fontsize=13,
                ncols=3,
                loc="upper center",
                bbox_to_anchor=(0.5, -0.42),
                frameon=False,
                title=f"{args.legendTitle}\n{ptlabel}" if args.legendTitle else None,
                title_fontsize=13,
            )
            if args.legendTitle:
                # the pt range below the legend title (the curves of the W selection reach the
                # corners of the first panel)
                legend.get_title().set_multialignment("center")
            else:
                axs[0].text(0.03, 0.07, ptlabel, transform=axs[0].transAxes, fontsize=14)
            plot_tools.add_decor(axs[0], args.title, args.subtitle, data=False, lumi=None, loc=0)
            name = f"eff_vs_{tag}" + ("" if args.sampleSet in ("default", "defaultW") else f"_{setname}")
            name += f"_{args.postfix}" if args.postfix else ""
            plot_tools.save_pdf_and_png(outdir, name)
            output_tools.write_logfile(outdir, name, args=args, wd=wd)
            plt.close(fig)
    text = "\n".join(lines)
    print(text)
    if args.noSummary:
        return
    postfix = "" if args.hist == ["muonEffKin_trigMuon"] else "_" + args.hist[0].split("_")[0]
    if args.hist[0].startswith("yieldsForWeffMC_"):
        postfix = "" if args.sampleSet.startswith("w_") else "_" + args.hist[0].split("_")[1]
    if args.sampleSet not in ("default", "defaultW"):
        postfix += "_" + setname
    if args.postfix:
        postfix += "_" + args.postfix
    with open(os.path.join(outdir, f"summary{postfix}.md"), "w") as fo:
        fo.write(text + "\n")
    output_tools.write_logfile(outdir, f"summary{postfix}", args=args, wd=wd)


if __name__ == "__main__":
    main()
