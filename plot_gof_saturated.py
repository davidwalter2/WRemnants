#!/usr/bin/env python3
"""Plot distributions of goodness-of-fit test statistics from rabbit toys
and overlay each with the chi-squared expectation.

Supports the global saturated test statistic (2*nllvalreduced vs chi2(ndfsat))
and per-projection saturated and linear chi-squared values stored under
result["mappings"][<mapping_name>]."""

import argparse
import os

import h5py
import matplotlib.pyplot as plt
import numpy as np
from scipy.stats import chi2, kstest

from wums.ioutils import pickle_load_h5py


def read_observed(path):
    """Read a single fit result (data fit, group 'results') and return the
    same scalars/per-mapping values that read_toys collects per toy.
    """
    with h5py.File(path, "r") as f:
        if "results" not in f:
            raise RuntimeError(
                f"{path}: no 'results' group; not a data fit output"
            )
        res = pickle_load_h5py(f["results"])
    out = {
        "edmval": float(res["edmval"]),
        "nllvalreduced": float(res["nllvalreduced"]),
        "ndfsat": int(res["ndfsat"]),
        "mappings": {},
    }
    for mname, mval in res.get("mappings", {}).items():
        out["mappings"][mname] = {
            "chi2_prefit": float(mval["chi2_prefit"]),
            "ndf_prefit": int(mval["ndf_prefit"]),
            "chi2": float(mval["chi2"]),
            "ndf": int(mval["ndf"]),
            "chi2_saturated": float(mval["chi2_saturated"]),
            "ndf_saturated": int(mval["ndf_saturated"]),
        }
    return out


def read_toys(path):
    """Return per-toy dict of arrays.

    Keys: edmval (global), nllvalreduced, ndfsat,
    plus per-mapping (chi2, ndf, chi2_saturated, ndf_saturated) when present.
    """
    out = {"edmval": [], "nllvalreduced": [], "ndfsat": [], "mappings": {}}
    with h5py.File(path, "r") as f:
        keys = sorted(
            [k for k in f.keys() if k.startswith("results_toy")],
            key=lambda s: int(s.replace("results_toy", "")),
        )
        for k in keys:
            res = pickle_load_h5py(f[k])
            out["edmval"].append(float(res["edmval"]))
            out["nllvalreduced"].append(float(res["nllvalreduced"]))
            out["ndfsat"].append(int(res["ndfsat"]))

            for mname, mval in res.get("mappings", {}).items():
                d = out["mappings"].setdefault(
                    mname,
                    {
                        "chi2_prefit": [],
                        "ndf_prefit": [],
                        "chi2": [],
                        "ndf": [],
                        "chi2_saturated": [],
                        "ndf_saturated": [],
                        "edmval_saturated": [],
                    },
                )
                d["chi2_prefit"].append(float(mval["chi2_prefit"]))
                d["ndf_prefit"].append(int(mval["ndf_prefit"]))
                d["chi2"].append(float(mval["chi2"]))
                d["ndf"].append(int(mval["ndf"]))
                d["chi2_saturated"].append(float(mval["chi2_saturated"]))
                d["ndf_saturated"].append(int(mval["ndf_saturated"]))
                # edmval for the per-projection saturated fit; NaN when not stored
                # (older toy files predate the persistence fix in rabbit_fit.py).
                d["edmval_saturated"].append(
                    float(mval["edmval_saturated"])
                    if "edmval_saturated" in mval
                    else float("nan")
                )
    for k in ("edmval", "nllvalreduced", "ndfsat"):
        out[k] = np.array(out[k])
    for mname, d in out["mappings"].items():
        for k in d:
            d[k] = np.array(d[k])
    return out


def plot_distribution(values, ndf, outpath, xlabel, n_dropped=0, observed=None):
    n = len(values)
    if n == 0:
        print(f"no toys to plot for {outpath}")
        return
    if not np.all(ndf == ndf[0]):
        raise RuntimeError(f"ndf varies across toys for {outpath}: {np.unique(ndf)}")
    ndf = int(ndf[0])

    ks = kstest(values, "chi2", args=(ndf,))

    lo = max(0.0, min(values.min(), chi2.ppf(0.001, ndf)) - 0.1 * ndf)
    hi = max(values.max(), chi2.ppf(0.999, ndf)) + 0.1 * ndf
    if observed is not None:
        lo = min(lo, observed - 0.05 * ndf)
        hi = max(hi, observed + 0.05 * ndf)
    nbins = max(10, int(np.sqrt(n)))
    edges = np.linspace(lo, hi, nbins + 1)
    centers = 0.5 * (edges[:-1] + edges[1:])
    width = edges[1] - edges[0]

    counts, _ = np.histogram(values, bins=edges)
    err = np.sqrt(counts)

    x = np.linspace(lo, hi, 400)
    expected = chi2.pdf(x, ndf) * n * width

    fig, ax = plt.subplots(figsize=(7, 5))
    legend_label = f"toys (n={n})"
    if n_dropped:
        legend_label += f", {n_dropped} dropped"
    ax.errorbar(
        centers, counts, yerr=err, fmt="o", color="black",
        capsize=2, label=legend_label,
    )
    ax.plot(x, expected, color="C0", lw=2, label=rf"$\chi^2$(ndf={ndf})")
    legend_title = (
        f"mean: {values.mean():.1f} (exp {ndf})\n"
        f"var: {values.var(ddof=1):.1f} (exp {2*ndf})\n"
        f"KS p = {ks.pvalue:.2f}"
    )
    if observed is not None:
        # empirical right-tail p-value from the toys, and asymptotic chi2 p-value
        p_emp = float(np.mean(values >= observed))
        p_chi2 = float(chi2.sf(observed, ndf))
        ax.axvline(
            observed,
            color="red",
            lw=2,
            label=f"observed = {observed:.1f}",
        )
        legend_title += (
            f"\nobs p (toys) = {p_emp:.2f}"
            f"\nobs p ($\\chi^2$) = {p_chi2:.2f}"
        )
    ax.set_xlabel(xlabel)
    ax.set_ylabel(f"toys / {width:.2f}")
    ax.set_xlim(lo, hi)
    ax.set_ylim(bottom=0)
    ax.legend(title=legend_title, loc="best")
    fig.tight_layout()

    for ext in ("png", "pdf"):
        out = f"{outpath}.{ext}"
        fig.savefig(out, dpi=150)
        print("wrote", out)
    plt.close(fig)


def main():
    p = argparse.ArgumentParser()
    p.add_argument("inputs", nargs="+", help="toy fitresults hdf5 files")
    p.add_argument("-o", "--outdir", required=True)
    p.add_argument(
        "--prefix",
        default="gof",
        help="filename prefix; full names append _<plot>",
    )
    p.add_argument(
        "--edmMax",
        type=float,
        default=1e-6,
        help="discard toys with global edmval above this threshold",
    )
    p.add_argument(
        "--data",
        default=None,
        help="path to fitresults_data.hdf5; draws a red line at the observed value",
    )
    args = p.parse_args()

    os.makedirs(args.outdir, exist_ok=True)

    merged = {"edmval": [], "nllvalreduced": [], "ndfsat": [], "mappings": {}}
    for path in args.inputs:
        d = read_toys(path)
        if len(d["edmval"]) == 0:
            continue
        for k in ("edmval", "nllvalreduced", "ndfsat"):
            merged[k].append(d[k])
        for mname, md in d["mappings"].items():
            mm = merged["mappings"].setdefault(
                mname,
                {
                    "chi2_prefit": [],
                    "ndf_prefit": [],
                    "chi2": [],
                    "ndf": [],
                    "chi2_saturated": [],
                    "ndf_saturated": [],
                    "edmval_saturated": [],
                },
            )
            for kk, vv in md.items():
                mm[kk].append(vv)
        print(f"{path}: {len(d['edmval'])} toys")

    for k in ("edmval", "nllvalreduced", "ndfsat"):
        merged[k] = np.concatenate(merged[k])
    for mname, mm in merged["mappings"].items():
        for kk in mm:
            mm[kk] = np.concatenate(mm[kk])

    obs = read_observed(args.data) if args.data else None
    if obs is not None:
        print(
            f"observed (data): 2*nllvalreduced={2*obs['nllvalreduced']:.1f}, "
            f"ndfsat={obs['ndfsat']}, edmval={obs['edmval']:.2e}"
        )

    n_total = len(merged["edmval"])
    good_global = merged["edmval"] < args.edmMax
    n_dropped_global = int((~good_global).sum())
    print(
        f"Total {n_total} toys; "
        f"global edm filter (< {args.edmMax:g}): "
        f"dropping {n_dropped_global} (max global edm = {merged['edmval'].max():.2e})"
    )

    # 1) global saturated
    ts_global = 2.0 * merged["nllvalreduced"][good_global]
    plot_distribution(
        ts_global,
        merged["ndfsat"][good_global],
        os.path.join(args.outdir, f"{args.prefix}_saturated_global"),
        r"saturated test statistic $2\,\mathrm{NLL}_{\mathrm{red}}$ (global)",
        n_dropped=n_dropped_global,
        observed=2.0 * obs["nllvalreduced"] if obs is not None else None,
    )

    # 2..n) per-mapping saturated, linear postfit, linear prefit
    for mname, mm in merged["mappings"].items():
        slug = mname.replace(" ", "_")

        # For the per-projection saturated test, additionally require the
        # projection's own saturated minimization to have converged. Toys
        # without a stored edmval_saturated (NaN) come from older runs and
        # cannot be checked, so they fall back to the global filter only.
        edm_proj = mm["edmval_saturated"]
        if np.all(np.isnan(edm_proj)):
            good_sat = good_global
            sat_filter_msg = "[no per-projection edm available]"
        else:
            edm_ok = np.isnan(edm_proj) | (edm_proj < args.edmMax)
            good_sat = good_global & edm_ok
            n_dropped_proj = int((~edm_ok & good_global).sum())
            max_edm = np.nanmax(edm_proj)
            sat_filter_msg = (
                f"projection edm filter: dropped {n_dropped_proj} more "
                f"(max projection edm = {max_edm:.2e})"
            )
        n_dropped_sat = int((~good_sat).sum())
        print(f"{mname} — {sat_filter_msg}; total dropped {n_dropped_sat}")

        obs_m = obs["mappings"].get(mname) if obs is not None else None
        plot_distribution(
            mm["chi2_saturated"][good_sat],
            mm["ndf_saturated"][good_sat],
            os.path.join(args.outdir, f"{args.prefix}_saturated_{slug}"),
            rf"saturated $\chi^2$ — {mname}",
            n_dropped=n_dropped_sat,
            observed=obs_m["chi2_saturated"] if obs_m else None,
        )
        plot_distribution(
            mm["chi2"][good_global],
            mm["ndf"][good_global],
            os.path.join(args.outdir, f"{args.prefix}_linear_{slug}"),
            rf"linear $\chi^2$ postfit — {mname}",
            n_dropped=n_dropped_global,
            observed=obs_m["chi2"] if obs_m else None,
        )
        plot_distribution(
            mm["chi2_prefit"][good_global],
            mm["ndf_prefit"][good_global],
            os.path.join(args.outdir, f"{args.prefix}_linear_prefit_{slug}"),
            rf"linear $\chi^2$ prefit — {mname}",
            n_dropped=n_dropped_global,
            observed=obs_m["chi2_prefit"] if obs_m else None,
        )


if __name__ == "__main__":
    main()
