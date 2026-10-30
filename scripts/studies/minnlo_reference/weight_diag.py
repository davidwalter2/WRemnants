"""Sign weights vs true weights in the MiNNLO DY samples, at LHE level and at pre-FSR level.

POWHEG is run with ubexcess_correct 1: events whose B-tilde value exceeds the upper bounding envelope carry
|weight| = r * w0 with r > 1, which compensates the envelope violation. WRemnants uses copysign(1, genWeight) and
drops r. This script fills, per sample chunk, (mass, |Y|, pT) histograms of the LHE-level and pre-FSR boson with
  w_sign : copysign(1, genWeight)                      (the WRemnants nominal weight)
  w_true : genWeight / w0, events with |r| > rmax removed (numerically pathological "monster" weights)
  w_sign_nm : w_sign with the same monster events removed
and records the weight-ratio spectrum. w0 is the modal |genWeight| of the first file. The pre-FSR boson is that of
generator_level_definitions.define_prefsr_vars (tau mass restored); gst_w_sign is the same with the stored GenPart_mass.
Run in the WRemnants environment (source setup.sh), e.g.
  python3 weight_diag.py --paths <dir or xrootd dir> ... --every 5 --chunk 2 0 -j 16 --out out.pkl
"""

import argparse
import pickle
import time

import hist
import numpy as np
import ROOT
import uproot

import narf  # noqa: F401  (HistoBoost)
from wremnants.production import generator_level_definitions as gld
from wremnants.production.datasets.dataset_tools import buildFileList

MASS = [
    2,
    4,
    6,
    8,
    10,
    20,
    30,
    40,
    50,
    60,
    70,
    76,
    80,
    84,
    86,
    87,
    88,
    89,
    90,
    91,
    92,
    93,
    94,
    95,
    96,
    98,
    100,
    106,
    112,
    120,
    130,
    150,
    200,
    13000,
]
ABSY = [
    0.0,
    0.2,
    0.4,
    0.6,
    0.8,
    1.0,
    1.2,
    1.4,
    1.6,
    1.8,
    2.0,
    2.2,
    2.5,
    3.0,
    3.5,
    4.0,
    5.0,
]
PT = [
    0.0,
    0.5,
    1.0,
    1.5,
    2.0,
    2.5,
    3.0,
    3.5,
    4.0,
    4.5,
    5,
    6,
    7,
    8,
    9,
    10,
    11,
    12,
    13,
    14,
    15,
    16,
    18,
    20,
    22,
    25,
    28,
    32,
    36,
    40,
    44,
    50,
    56,
    60,
    70,
    80,
    100,
    120,
    150,
    200,
    300,
    13000,
]

p = argparse.ArgumentParser()
p.add_argument("--paths", nargs="+", required=True)
p.add_argument("--every", type=int, default=1, help="use one file every N")
p.add_argument(
    "--chunk",
    type=int,
    nargs=2,
    default=[1, 0],
    metavar=("N", "K"),
    help="process chunk K of N",
)
p.add_argument(
    "--rmax",
    type=float,
    default=1000.0,
    help="|r| above which an event counts as a monster weight",
)
p.add_argument(
    "--excludeFiles",
    nargs="+",
    default=[],
    help="input files to skip (e.g. corrupt files)",
)
p.add_argument("-j", type=int, default=16)
p.add_argument("--out", required=True)
a = p.parse_args()

files = sorted(f for path in a.paths for f in buildFileList(path))[:: a.every]
files = [f for f in files[a.chunk[1] :: a.chunk[0]] if f not in a.excludeFiles]
w = uproot.open(files[0])["Events"]["genWeight"].array(library="np", entry_stop=200000)
vals, cnt = np.unique(np.abs(w.astype(np.float64)), return_counts=True)
w0 = float(vals[np.argmax(cnt)])
print(
    f"{len(files)} files, w0 = {w0!r} (modal fraction {cnt.max() / len(w):.4f})",
    flush=True,
)

ROOT.EnableImplicitMT(a.j)
df = ROOT.RDataFrame("Events", files)
df = df.Define("isEvenEvent", "event % 2 == 0")
df = gld.define_prefsr_vars(df)
df = df.Define("r", f"double(genWeight) / {w0!r}")
df = df.Define("monster", f"std::fabs(r) > {a.rmax!r}")
df = df.Define("excess", "std::fabs(r) > 1. + 1e-5")
df = df.Define("w_sign", "std::copysign(1.0, double(genWeight))")
df = df.Define("w_sign_nm", "monster ? 0. : w_sign")
df = df.Define("w_true", "monster ? 0. : r")
df = df.Define(
    "w_excess", "monster ? 0. : r - w_sign"
)  # the part of the weight that w_sign drops
df = df.Define(
    "lheV",
    """
    auto idx = ROOT::VecOps::Nonzero(LHEPart_status == 1 && (abs(LHEPart_pdgId) == 11 || abs(LHEPart_pdgId) == 13 ||
                                                             abs(LHEPart_pdgId) == 15));
    if (idx.size() < 2) return ROOT::Math::PxPyPzEVector();
    ROOT::Math::PtEtaPhiMVector l1(LHEPart_pt[idx[0]], LHEPart_eta[idx[0]], LHEPart_phi[idx[0]], LHEPart_mass[idx[0]]);
    ROOT::Math::PtEtaPhiMVector l2(LHEPart_pt[idx[1]], LHEPart_eta[idx[1]], LHEPart_phi[idx[1]], LHEPart_mass[idx[1]]);
    return ROOT::Math::PxPyPzEVector(l1) + ROOT::Math::PxPyPzEVector(l2);
    """,
)
df = (
    df.Define("massVlhe", "lheV.mass()")
    .Define("absYVlhe", "std::fabs(lheV.Rapidity())")
    .Define("ptVlhe", "lheV.pt()")
)
# pre-FSR boson from the stored GenPart_mass (0 for leptons in NanoAOD), i.e. without the tau-mass restoration
df = df.Define(
    "genVst",
    """
    ROOT::Math::PtEtaPhiMVector l1(GenPart_pt[prefsrLeps[0]], GenPart_eta[prefsrLeps[0]], GenPart_phi[prefsrLeps[0]],
                                   GenPart_mass[prefsrLeps[0]]);
    ROOT::Math::PtEtaPhiMVector l2(GenPart_pt[prefsrLeps[1]], GenPart_eta[prefsrLeps[1]], GenPart_phi[prefsrLeps[1]],
                                   GenPart_mass[prefsrLeps[1]]);
    return ROOT::Math::PxPyPzEVector(l1) + ROOT::Math::PxPyPzEVector(l2);
    """,
)
df = df.Define("massVgst", "genVst.mass()").Define(
    "absYVgst", "std::fabs(genVst.Rapidity())"
)
df = df.Define("ptVgst", "genVst.pt()")
df = df.Define("log10absr", "std::log10(std::max(std::fabs(r), 1e-30))")


def axes(level):
    return [
        hist.axis.Variable(MASS, name=f"massV{level}"),
        hist.axis.Variable(ABSY, name=f"absYV{level}"),
        hist.axis.Variable(PT, name=f"ptV{level}"),
    ]


res = {}
for level in ["gen", "lhe"]:
    cols = [f"massV{level}", f"absYV{level}", f"ptV{level}"]
    for wname in ["w_sign", "w_sign_nm", "w_true", "w_excess"]:
        res[f"{level}_{wname}"] = df.HistoBoost(
            f"{level}_{wname}", axes(level), [*cols, wname]
        )
res["gst_w_sign"] = df.HistoBoost(
    "gst_w_sign", axes("gst"), ["massVgst", "absYVgst", "ptVgst", "w_sign"]
)
df = df.DefinePerSample("one", "1.")
res["log10absr"] = df.HistoBoost(
    "log10absr",
    [hist.axis.Regular(180, -1, 17, name="log10absr")],
    ["log10absr", "one"],
)
sums = {k: df.Sum(k) for k in ["w_sign", "w_sign_nm", "w_true", "w_excess"]}
counts = {
    "all": df.Count(),
    "monster": df.Filter("monster").Count(),
    "excess": df.Filter("excess && !monster").Count(),
}
monsters = df.Filter("monster").Take["double"]("r")
t0 = time.time()
out = dict(
    files=files,
    w0=w0,
    rmax=a.rmax,
    hists={k: v.GetValue() for k, v in res.items()},
    sums={k: v.GetValue() for k, v in sums.items()},
    counts={k: v.GetValue() for k, v in counts.items()},
    monster_r=list(monsters.GetValue()),
)
out["event_loop_s"] = time.time() - t0
with open(a.out, "wb") as f:
    pickle.dump(out, f)
print(
    "events",
    out["counts"],
    "sums",
    out["sums"],
    f"loop {out['event_loop_s']:.0f} s",
    flush=True,
)
