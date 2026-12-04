"""Compare the folded resolution templates of mw_with_mu_eta_pt.py --resolutionFolded with the point-weight ones.

For each process and folded tag, in the signal region (passIso and passMT, or relIso < 0.15 and the last mT bin; other non-template axes summed),
the differences D = T_var - T_nom of nominal_muonResolutionSyst_folded_<tag> and of
nominal_muonResolutionSyst_responseWeights are compared per family of variations and |eta| region:
  noise ratio      summed noise variance (from the scatter over the MC-stat folds) of folded / point weights
  consistency      sum (D_folded - D_point)^2 / summed noise variance of the difference (1 if they agree)
  signal fraction  sum (D_folded - D_point)^2 / sum D_folded^2

  python scripts/studies/resolution_folded_check_histmaker.py OUTPUT.hdf5 [--procs ...]
"""

import argparse

import h5py
import numpy as np

from wums import ioutils

parser = argparse.ArgumentParser(description=__doc__.split("\n")[0])
parser.add_argument("infile")
parser.add_argument(
    "--procs", nargs="+", default=["Wplusmunu_2016PostVFP", "Wminusmunu_2016PostVFP"]
)
parser.add_argument("--fold-axis", dest="fold_axis", default="mcStatFold")
args = parser.parse_args()

POINT = "nominal_muonResolutionSyst_responseWeights"
FAMILIES = {"0-23": slice(0, 24), "24-47": slice(24, 48), "48-71": slice(48, 72)}
REGIONS = {"|eta|<0.8": (0.0, 0.8), "0.8-1.6": (0.8, 1.6), "1.6-2.4": (1.6, 2.4)}
KEEP = ("eta", "pt", "charge", args.fold_axis, "smearing_variation")


def reduce_hist(h):
    """Signal region (passIso / passMT, or relIso < 0.15 and mT > 40 GeV), other axes summed; returns values
    [eta, pt, charge, fold, var]."""
    sel = {}
    for ax in h.axes:
        if ax.name in ("passIso", "passMT"):
            sel[ax.name] = 1 if len(ax) == 2 else True
        elif ax.name == "relIso":
            sel[ax.name] = 0
        elif ax.name == "mt":
            sel[ax.name] = len(ax) - 1
        elif ax.name not in KEEP:
            sel[ax.name] = sum
    h = h[sel]
    return (
        h.project(*[n for n in KEEP if n in h.axes.name]).values(),
        h.axes["eta"].centers,
    )


hists = {}
with h5py.File(args.infile, "r") as f:
    for proc in args.procs:
        out = ioutils.pickle_load_h5py(f[proc])["output"]
        nom, eta = reduce_hist(out["nominal"].get())
        tags = [
            k for k in out.keys() if k.startswith("nominal_muonResolutionSyst_folded_")
        ]
        for name in [POINT, *tags]:
            v, _ = reduce_hist(out[name].get())
            d = v - nom[..., None]
            hists[name] = hists.get(name, 0) + d

abseta = np.abs(eta)
nf = hists[POINT].shape[3]


def noise(d):
    return nf * np.var(d, axis=3, ddof=1)


print(f"input {args.infile}, procs {args.procs}, {nf} folds, signal region")
for name in [k for k in hists if k != POINT]:
    print(f"\n{name} vs point weights")
    print(
        f"{'family':>6} {'region':>10} | {'noise ratio':>11} {'consistency':>11} {'diff/sig':>9}"
    )
    for fam, fs in FAMILIES.items():
        for reg, (lo, hi) in REGIONS.items():
            m = (abseta >= lo) & (abseta < hi)
            df_, dp = hists[name][m][..., fs], hists[POINT][m][..., fs]
            dd = df_ - dp
            num = (dd.sum(axis=3) ** 2).sum()
            print(
                f"{fam:>6} {reg:>10} | {noise(df_).sum() / noise(dp).sum():11.3f} {num / noise(dd).sum():11.3f} "
                f"{num / (df_.sum(axis=3) ** 2).sum():9.3f}"
            )
