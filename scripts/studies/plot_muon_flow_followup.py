"""Show matched W fold noise, W mass projections, and held-out Z pixel closure."""

import argparse
import hashlib
import json
from pathlib import Path

import matplotlib.pyplot as plt
import mplhep as hep
import numpy as np
from wums import output_tools, plot_tools


def save(fig, name, args, sources):
    plt.figure(fig.number)
    plot_tools.save_pdf_and_png(args.outdir, name)
    script = Path(__file__).resolve()
    checksums = {p.name: hashlib.sha256(p.read_bytes()).hexdigest() for p in [script, *sources]}
    output_tools.write_logfile(args.outdir, name, args=args, wd=str(script.parent),
                               meta_info={"source_sha256": checksums,
                                          "git_diff": "Reproducible plot script and input hashes recorded below."})
    plt.close(fig)


def noise(args, study):
    source = study / "w/fold_summary.json"
    data = json.loads(source.read_text())
    keys = ("onnx", "splines", "hybrid", "binavg", "cdf", "object10", "object")
    names = ("Direct ONNX", "Point splines", "Point flow + fallback", "Bin-averaged flow + fallback",
             "Integrated object smearing", "Object draw (10 units / 10)", "Object draw (1 unit)")
    fig, ax = plt.subplots(figsize=(9.0, 5.8))
    for charge, label, color, shift, sign in (("plus", r"$W^+$", "#007680", -.12,"o"),
                                            ("minus", r"$W^-$", "#a94718", .12,"s")):
        groups = data[charge]["metrics"]["all"]
        v = [groups[k]["noise_vs_onnx"] for k in keys]
        err = [groups[k]["noise_vs_onnx_jackknife_se"] for k in keys]
        ax.errorbar(v, np.arange(len(keys))+shift, xerr=err, fmt=sign, ms=6, color=color, label=label)
    ax.axvline(1, color="0.45", lw=1, ls="--")
    ax.set(yticks=np.arange(len(keys)), yticklabels=names, xscale="log", xlim=(.35,32))
    ax.invert_yaxis()
    ax.set_xlabel("RMS fold noise relative to direct ONNX", fontsize=16)
    ax.set_xticks([.5, 1, 2, 5, 10, 20], labels=["0.5","1","2","5","10","20"])
    ax.tick_params(labelsize=14)
    ax.legend(loc="lower center", fontsize=14, ncol=2)
    ax.set_title("W muon templates · 72 resolution modes", loc="left", fontsize=18)
    save(fig, "w_flow_fold_noise", args, [source])


def projection(args, study):
    source = study / "w/mass_score.json"
    data = json.loads(source.read_text())
    methods = (("onnx", "Direct ONNX", "#a94718", -.20),
               ("hybrid", "Point flow", "#007680", 0.0),
               ("binavg", "Bin-averaged flow", "#46318e", .20))
    fig, axs = plt.subplots(2, 1, figsize=(11.8, 7.5), sharex=True)
    for ax, charge, label in zip(axs, ("plus","minus"), (r"$W^+$", r"$W^-$")):
        d = data[charge]
        ref = np.array(d["projections"]["cdf"][:24])
        for m, title, color, shift in methods:
            val = np.array(d["projections"][m][:24]) - ref
            err = d["per_mode_residual_se_MeV"][m][:24]
            ax.errorbar(np.arange(24)+shift, val, yerr=err, fmt="o", ms=4, color=color, lw=1, label=title)
        ax.axhline(0, color="0.45", lw=1.0)
        ax.set_ylabel(label+" projection residual\n[MeV per nuisance unit]", fontsize=14)
        ax.tick_params(labelsize=13)
    axs[0].legend(ncol=3, fontsize=13)
    axs[1].set(xlim=(-.65,23.65), xticks=np.arange(0,24,2))
    axs[1].set_xlabel(r"Resolution eigenvariation of the $p_{\rm T}^2$ term", fontsize=16)
    axs[0].set_title("W mass direction relative to integrated object smearing", loc="left", fontsize=18)
    fig.subplots_adjust(hspace=.14)
    save(fig, "w_flow_mass_projections", args, [source])


def pixel(args, study):
    source = study / "pixel/closure.json"
    data = json.loads(source.read_text())["samples"]["selected_pairs"]["methods"]
    fig, ax = plt.subplots(figsize=(11., 5.5))
    for k, label, color, offset in (("pilot","Earlier calibration","#a94718",-.14),
                                    ("calibrated","New calibration","#007680",.14)):
        row = data[k]
        # The last variation is coherent across eta. Show the 48 individual bins.
        ax.errorbar(np.arange(48)+offset, np.array(row["mean_difference"])[:48]*1e4,
                    np.array(row["combined_se"])[:48]*1e4, fmt="o", ms=4.5, color=color, label=label)
    ax.axhline(0, color="0.45", lw=1)
    ax.axvspan(45.55,46.45,color="0.85",zorder=-1)
    ax.set(xlim=(-.65,47.65), xticks=np.arange(0,48,4))
    ax.set_xlabel("Pixel-hit variation by reconstructed η bin", fontsize=16)
    ax.set_ylabel(r"$10^4\,(\langle w_{\rm model}-w_{\rm flag}\rangle)$", fontsize=16)
    ax.legend(loc="upper left",fontsize=13)
    ax.tick_params(labelsize=13)
    ax.set_title("Z dilepton event weights · 739,163 selected pairs", loc="left", fontsize=18)
    save(fig, "z_pixel_event_closure", args, [source])


def main():
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--study", required=True)
    p.add_argument("--outdir", required=True)
    p.add_argument("--figure", choices=("noise", "mass", "pixel", "all"), default="all")
    args = p.parse_args()
    hep.style.use(hep.style.ROOT)
    Path(args.outdir).mkdir(exist_ok=True,parents=True)
    funcs = {"noise": noise, "mass": projection, "pixel": pixel}
    for name, func in funcs.items():
        if args.figure in ("all",name):
            func(args, Path(args.study))


if __name__ == "__main__":
    main()
