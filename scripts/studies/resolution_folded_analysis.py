"""Noise of the resolution variation templates per estimator, from the output of resolution_folded_templates.py.

For every estimator X (tflite = existing point weights, table = point weights from the response table,
binavg = bin-averaged, folded) and every template bin (eta, pT, charge) and variation k, the change with
respect to the nominal is d_X,f in each of the nF statistical folds. The noise variance of the full-sample
template is nF * s^2, with s^2 the sample variance over the folds. Per family of variations and |eta|
region the script reports
  noise(X) / noise(tflite)   ratio of the summed noise variances
  noise(X) / signal          summed noise variance over the summed signal^2, with the signal taken from
                             the folded full-sample template minus its own noise
  consistency X vs Y         sum of (D_X - D_Y)^2 over the summed noise variance of the difference
                             (expected 1 if they agree within the noise), and the same over the signal
and the closure of the folded nominal against the actual nominal template.

  python scripts/studies/resolution_folded_analysis.py OUTPUT.hdf5
"""

import argparse

import h5py
import numpy as np

from wums import ioutils

parser = argparse.ArgumentParser(description=__doc__.split("\n")[0])
parser.add_argument("infile", help="output of resolution_folded_templates.py")
parser.add_argument(
    "--procs",
    nargs="+",
    default=["Wplusmunu_2016PostVFP", "Wminusmunu_2016PostVFP"],
    help="processes to sum",
)
args = parser.parse_args()

ESTIMATORS = ("tflite", "table", "binavg", "folded")
FAMILIES = {"0-23": slice(0, 24), "24-47": slice(24, 48), "48-71": slice(48, 72)}
REGIONS = {"|eta|<0.8": (0.0, 0.8), "0.8-1.6": (0.8, 1.6), "1.6-2.4": (1.6, 2.4)}


def load(infile, procs):
    """Sum the histograms of the processes; arrays ordered [eta, pt, charge, fold(, var)]."""
    hists, nevt, wsum, counts = {}, 0.0, 0.0, 0.0
    with h5py.File(infile, "r") as f:
        for proc in procs:
            r = ioutils.pickle_load_h5py(f[proc])
            nevt += r["event_count"]
            wsum += r["weight_sum"]
            out = r["output"]
            counts = counts + out["count_recoPt"].get().values()
            cur = {
                "nominal": out["nominal"].get().values(),
                "nominal_var": out["nominal"].get().variances(),
                "tflite": out["res_tflite"].get().values(),
                "table": out["res_table"].get().values(),
                "binavg": out["res_binavg"].get().values(),
                # folded histograms are [eta, charge, fold, pt(, var)]
                "folded": np.moveaxis(out["res_folded"].get().values(), 3, 1),
                "nominal_folded": np.moveaxis(
                    out["nominal_folded"].get().values(), 3, 1
                ),
                "eta_centers": out["nominal"].get().axes["eta"].centers,
            }
            for k, v in cur.items():
                hists[k] = v if k not in hists or k == "eta_centers" else hists[k] + v
    return hists, nevt, wsum, counts


def noise_var(d):
    """Noise variance of the full-sample template per bin from the scatter over the folds (fold axis 3)."""
    nf = d.shape[3]
    return nf * np.var(d, axis=3, ddof=1)


def main():
    h, nevt, wsum, counts = load(args.infile, args.procs)
    nf = h["nominal"].shape[3]
    print(f"input: {args.infile}")
    print(f"generated events {nevt:.4g} (sum of sign weights {wsum:.4g}), {nf} folds")
    print(
        f"selected muons by reco pT: <26 {counts[0]:.4g}, 26-56 {counts[1]:.4g}, >56 {counts[2]:.4g} (sign-weighted)"
    )

    full = {x: h[x].sum(axis=3) for x in ESTIMATORS}
    nvar = {x: noise_var(h[x]) for x in ESTIMATORS}
    abseta = np.abs(h["eta_centers"])

    # noise ratios and noise/signal
    print(
        "\nnoise variance relative to tflite (i) and noise^2/signal^2 (signal = folded full sample minus its noise)"
    )
    header = (
        f"{'family':>6} {'region':>10} | "
        + " ".join(f"{x:>8}" for x in ESTIMATORS)
        + " | "
        + " ".join(f"{'n/s ' + x:>12}" for x in ESTIMATORS)
    )
    print(header)
    for fam, fs in FAMILIES.items():
        for reg, (lo, hi) in REGIONS.items():
            m = (abseta >= lo) & (abseta < hi)
            n = {x: nvar[x][m][..., fs].sum() for x in ESTIMATORS}
            sig = (full["folded"][m][..., fs] ** 2).sum() - n["folded"]
            print(
                f"{fam:>6} {reg:>10} | "
                + " ".join(f"{n[x] / n['tflite']:8.3f}" for x in ESTIMATORS)
                + " | "
                + " ".join(f"{n[x] / sig:12.4f}" for x in ESTIMATORS)
            )

    # robust view: median over bins and variations of the per-bin noise ratio (each with 3 dof), and
    # the share of the summed tflite noise in the 0.1 % noisiest bins (heavy tails of the point weights)
    print(
        "\nmedian per-bin noise ratio to tflite, and share of the summed noise in the 0.1 % noisiest bins"
    )
    print(
        f"{'family':>6} {'region':>10} | "
        + " ".join(f"{x:>8}" for x in ESTIMATORS)
        + " | "
        + " ".join(f"{'top ' + x:>10}" for x in ESTIMATORS)
    )
    for fam, fs in FAMILIES.items():
        for reg, (lo, hi) in REGIONS.items():
            m = (abseta >= lo) & (abseta < hi)
            ref = nvar["tflite"][m][..., fs].ravel()
            ok = ref > 0
            med = {
                x: np.median(nvar[x][m][..., fs].ravel()[ok] / ref[ok])
                for x in ESTIMATORS
            }
            top = {}
            for x in ESTIMATORS:
                v = np.sort(nvar[x][m][..., fs].ravel())[::-1]
                top[x] = v[: max(1, len(v) // 1000)].sum() / v.sum()
            print(
                f"{fam:>6} {reg:>10} | "
                + " ".join(f"{med[x]:8.3f}" for x in ESTIMATORS)
                + " | "
                + " ".join(f"{top[x]:10.3f}" for x in ESTIMATORS)
            )

    # consistency between estimators
    pairs = [
        ("table", "tflite"),
        ("binavg", "tflite"),
        ("folded", "tflite"),
        ("binavg", "table"),
        ("folded", "table"),
    ]
    print("\nconsistency: sum (D_X - D_Y)^2 / sum noise var(X - Y)   [and / signal^2]")
    print(
        f"{'family':>6} {'region':>10} | "
        + " ".join(f"{x + '-' + y:>20}" for x, y in pairs)
    )
    for fam, fs in FAMILIES.items():
        for reg, (lo, hi) in REGIONS.items():
            m = (abseta >= lo) & (abseta < hi)
            sig = (full["folded"][m][..., fs] ** 2).sum() - nvar["folded"][m][
                ..., fs
            ].sum()
            cells = []
            for x, y in pairs:
                dd = h[x][m][..., fs] - h[y][m][..., fs]
                num = (dd.sum(axis=3) ** 2).sum()
                den = noise_var(dd).sum()
                cells.append(f"{num / den:9.3f} [{num / sig:7.4f}]")
            print(f"{fam:>6} {reg:>10} | " + " ".join(f"{c:>20}" for c in cells))

    # closure of the folded nominal
    print("\nnominal closure: sum F(hi)-F(lo) over muons vs the nominal template")
    nom = h["nominal"].sum(axis=3)
    nomf = h["nominal_folded"].sum(axis=3)
    var_diff = noise_var(h["nominal_folded"] - h["nominal"])
    for reg, (lo, hi) in REGIONS.items():
        m = (abseta >= lo) & (abseta < hi)
        a, b = nomf[m], nom[m]
        chi2 = ((a - b) ** 2).sum() / var_diff[m].sum()
        # ratio per pT bin, summed over eta and charge
        rpt = a.sum(axis=(0, 2)) / b.sum(axis=(0, 2))
        print(
            f"{reg:>10}: total folded/nominal = {a.sum() / b.sum():.5f}, "
            f"sum (diff)^2 / noise var(diff) = {chi2:.3f}, "
            f"per-pT ratio min {rpt.min():.4f} max {rpt.max():.4f} (26-27 GeV {rpt[0]:.4f}, 55-56 GeV {rpt[-1]:.4f})"
        )
    tot = nomf.sum() / nom.sum()
    print(f"all: total folded/nominal = {tot:.5f}")


if __name__ == "__main__":
    main()
