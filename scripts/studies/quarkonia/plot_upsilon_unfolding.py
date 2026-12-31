"""Plot Upsilon skim projections and screen candidate truth and detector binnings.

Run with the cms-plots environment. Specify the directory of compact output
trees from scripts/histmakers/upsilon_unfolding.py. --stitching-factors accepts
Arne's JSON of pb per input generator weight and requires complete MC coverage.
"""
import argparse
import datetime
import hashlib
import json
from pathlib import Path
import re
import sys
import subprocess

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import mplhep as hep
import numpy as np
import uproot
from wums import output_tools, plot_tools

from upsilon_binning import DetectorGrid, RECO_TRIALS, TRUTH_TRIALS, TruthGrid

REPO = Path(__file__).resolve().parents[3]
sys.path.insert(0, str(REPO))
from wremnants.upsilon_samples import SAMPLES, discover

hep.style.use(hep.style.ROOT)
VARIABLES = {
    "mass": (np.linspace(8.8, 10.8, 101), r"$m_{\mu\mu}$ [GeV]", "GeV"),
    "pt": (np.r_[np.arange(8, 20, 0.5), np.arange(20, 41, 1), 42, 45, 50, 60, 75, 100], r"$p_{\mathrm{T}}^{\mu\mu}$ [GeV]", "GeV"),
    "y": (np.linspace(-2.4, 2.4, 49), r"$Y_{\mu\mu}$", ""),
    "costheta": (np.linspace(-1, 1, 41), r"$\cos\theta^*_{\mathrm{CS}}$", ""),
    "phi": (np.linspace(-np.pi, np.pi, 49), r"$\phi^*_{\mathrm{CS}}$ [rad]", "rad"),
}
MC_STATES = ["Unmatched", r"$\Upsilon$(1S)", r"$\Upsilon$(2S)", r"$\Upsilon$(3S)"]
COLORS = ("#696969", "#18719b", "#c35a0c", "#008365")
TITLES = {"data": "MuOnia data", "stitched": "Stitched signal simulation",
          "pt0to8": r"MC $0$–$8$ GeV", "pt8to13": r"MC $8$–$13$ GeV", "pt13toInf": r"MC $13$ GeV and above"}


class Spectra:
    def __init__(self):
        self.sumw = {k: np.zeros((2, 4, len(edges)-1)) for k, (edges, _, _) in VARIABLES.items()}
        self.sumw2 = {k: np.zeros_like(v) for k, v in self.sumw.items()}
        self.total = np.zeros((2, 4))

    def fill(self, a, weight):
        selected = a["cat"] > 0
        cat = a["cat"][selected] - 1
        state = np.where(a["matched"][selected], a["state"][selected], 0)
        group = 4*cat + state
        w = weight[selected]
        self.total += np.bincount(group, weights=w, minlength=8).reshape(2, 4)
        for name, (edges, _, _) in VARIABLES.items():
            x = a[name][selected]
            if name == "phi":
                x = (x + np.pi) % (2*np.pi) - np.pi
            nb = len(edges) - 1
            index = np.searchsorted(edges, x, side="right") - 1
            index[x == edges[-1]] = nb - 1
            keep = (index >= 0) & (index < nb)
            key = group[keep]*nb + index[keep]
            for dest, weights in ((self.sumw, w[keep]), (self.sumw2, w[keep]**2)):
                dest[name] += np.bincount(key, weights=weights, minlength=8*nb).reshape(2, 4, nb)


GEN_VARIABLES = {
    "genpt": (np.r_[np.arange(0, 20), np.arange(20, 41, 2), 45, 50, 60, 75, 100], r"$p_{\mathrm{T}}$ [GeV]"),
    "geny": (np.linspace(0, 3, 31), r"$|Y|$"),
    "gencostheta": (VARIABLES["costheta"][0], VARIABLES["costheta"][1]),
    "genphi": (VARIABLES["phi"][0], VARIABLES["phi"][1]),
}


def fill_gen(h, a, w):
    ok = (a["state"] > 0) & (a["state"] <= 3)
    for k, (edges, _) in GEN_VARIABLES.items():
        v = np.abs(a[k]) if k == "geny" else a[k]
        nb = len(edges) - 1
        i = np.searchsorted(edges, v, side="right") - 1
        i[v == edges[-1]] = nb - 1
        keep = ok & (i >= 0) & (i < nb)
        key = (a["state"][keep] - 1)*nb + i[keep]
        h[k] += np.bincount(key, weights=w[keep], minlength=3*nb).reshape(3, nb)


def draw_gen(histograms, directory, args, meta):
    for sample, h in histograms.items():
        fig, axes = plt.subplots(2, 2, figsize=(10.5, 7.6), layout="constrained")
        for ax, (k, (edges, label)) in zip(axes.flat, GEN_VARIABLES.items()):
            for j in range(3):
                ax.stairs(h[k][j] / np.diff(edges), edges, color=COLORS[j+1], label=MC_STATES[j+1], lw=1.8)
            ax.set_xlim(edges[0], edges[-1])
            ax.set_xlabel(label, fontsize=15)
            unit = "GeV" if k == "genpt" else ("rad" if k == "genphi" else "unit")
            ax.set_ylabel(("pb" if sample == "stitched" else "Decays") + " / " + unit, fontsize=14)
            ax.tick_params(labelsize=11)
            if k == "genpt" and h[k].max() > 0:
                ax.set_yscale("log")
                ax.legend(fontsize=11, frameon=True)
            else:
                ax.set_ylim(bottom=0)
        fig.suptitle(f"Pre-FSR   ·   {TITLES[sample]}   ·   Generator filter and ALCARECO skim", fontsize=16)
        stem = "gen_spectra_" + sample
        plot_tools.save_pdf_and_png(directory, stem, fig)
        output_tools.write_logfile(directory, stem, args=args, wd=str(REPO), meta_info=meta)
        plt.close(fig)


def source_files(directory, stitch):
    groups = {}
    origins = {}
    for sample in SAMPLES:
        paths = sorted(directory.glob(f"{sample}_*.root"))
        paths = [p for p in paths if re.fullmatch(sample+r"_\d+of\d+\.root", p.name)]
        if not paths:
            continue
        groups[sample] = paths
        files = []
        for p in paths:
            with uproot.open(p, handler=uproot.source.file.MultithreadedFileSource, num_workers=1) as f:
                meta = json.loads(str(f["metadata"]))
                if f["Events"].num_entries != meta["rows"]:
                    raise ValueError(f"Row count disagrees with metadata in {p}")
                files.extend(meta["files"])
        if len(files) != len(set(files)):
            raise ValueError(f"Repeated input in {sample}")
        origins[sample] = sorted(files)
    if not groups:
        raise ValueError(f"No compact Upsilon output shards in {directory}")
    if stitch:
        for sample in SAMPLES[1:]:
            if set(origins.get(sample, [])) != set(discover(sample)):
                raise ValueError(f"Stitching requires every source file of {sample}")
    return groups, origins


def mass_widths(spectra):
    edges = VARIABLES["mass"][0]
    widths = {}
    for sample, h in spectra.items():
        if sample == "data":
            continue
        values = np.zeros((2, 3))
        for i in range(2):
            for j in range(3):
                cdf = np.r_[0, h.sumw["mass"][i, j+1].cumsum()]
                if cdf[-1] > 0 and np.all(np.diff(cdf) >= 0):
                    q = np.interp([0.16, 0.84], cdf/cdf[-1], edges)
                    values[i, j] = (q[1]-q[0])/2
        widths[sample] = values.tolist()
    return widths


def draw(spectra, directory, args, meta):
    for var, (edges, xlabel, unit) in VARIABLES.items():
        n = len(spectra)
        fig, axes = plt.subplots(2, n, squeeze=False, sharex=True, figsize=(5.0*n + 1.2, 7.6),
                                 layout="constrained")
        for col, (sample, spec) in enumerate(spectra.items()):
            for row, cat in enumerate(("Barrel", "High")):
                ax = axes[row, col]
                density = spec.sumw[var][row] / np.diff(edges)
                if sample == "data":
                    y = density.sum(axis=0)
                    error = np.sqrt(spec.sumw2[var][row].sum(axis=0))/np.diff(edges)
                    ax.errorbar((edges[1:]+edges[:-1])/2, y, yerr=error, fmt=".", ms=3, color="black")
                else:
                    for i in (1, 2, 3, 0):
                        if np.any(density[i]):
                            ax.stairs(density[i], edges, color=COLORS[i], label=MC_STATES[i], lw=1.7)
                    if row == 0 and np.any(density):
                        ax.legend(fontsize=10, ncol=2, loc="upper right", frameon=True,
                                  framealpha=0.9)
                ax.set_xlim(edges[0], edges[-1])
                if var == "pt":
                    if np.any(density > 0):
                        ax.set_yscale("log")
                else:
                    ax.set_ylim(bottom=0)
                    ax.margins(y=0.28)
                suffix = f" / {unit}" if unit else " / unit"
                ax.set_ylabel(("pb" if sample == "stitched" else "Candidates") + suffix, fontsize=14)
                ax.set_title(f"{cat}   ·   {TITLES[sample]}", fontsize=15, loc="left")
                ax.tick_params(labelsize=12)
                if row == 1:
                    ax.set_xlabel(xlabel, fontsize=17)
        fig.suptitle(r"CMS Work in progress    ·    2016 postVFP    ·    $\sqrt{s} = 13$ TeV", fontsize=18)
        stem = "reco_" + var
        plot_tools.save_pdf_and_png(directory, stem, fig)
        output_tools.write_logfile(directory, stem, args=args, wd=str(REPO), meta_info=meta)
        plt.close(fig)


def draw_truth(studies, directory, args, meta):
    from matplotlib.colors import LogNorm, Normalize

    for sample, study in studies.items():
        chosen = study["candidate"]
        trial = study["trials"][chosen if chosen is not None else 0]
        fig, axes = plt.subplots(3, 3, sharex=True, sharey=True, figsize=(12, 9), layout="constrained")
        columns = (("effective_matched", r"Matched $N_{\mathrm{eff}}$"), ("purity", "Purity"),
                   ("stability", "Stability"))
        for j, (field, label) in enumerate(columns):
            values = np.array(trial[field])
            den = np.array(trial["matched_reco_sumw" if field == "purity" else "matched_truth_sumw"])
            norm = LogNorm(1, max(values.max(), 2)) if j == 0 else Normalize(0, 1)
            for i, ax in enumerate(axes[:, j]):
                z = np.ma.array(values[i].T, mask=den[i].T <= 0)
                mesh = ax.pcolormesh(trial["pt_edges"], trial["abs_y_edges"], z, norm=norm, cmap="viridis")
                ax.set_facecolor("#ececec")
                ax.set_xscale("log")
                ax.set_xticks([8, 13, 20, 40, 100], labels=["8","13","20","40","100"])
                ax.tick_params(labelsize=12)
                if j == 0:
                    ax.set_ylabel(rf"$\Upsilon$({i+1}S)     $|Y|$", fontsize=14)
                if i == 2:
                    ax.set_xlabel(r"$p_{\mathrm{T}}$ [GeV]", fontsize=15)
                if i == 0:
                    ax.set_title(label, fontsize=17, loc="left")
            cb = fig.colorbar(mesh, ax=axes[:, j], location="bottom", shrink=.8, aspect=25)
            cb.ax.tick_params(labelsize=11)
        description = "Selected trial" if chosen is not None else "Coarsest trial (coverage cut failed)"
        fig.suptitle(f"{TITLES[sample]}    ·    {description}    ·    Matched candidates in the NanoAOD skim", fontsize=17)
        stem = f"truth_grid_{sample}"
        plot_tools.save_pdf_and_png(directory, stem, fig)
        output_tools.write_logfile(directory, stem, args=args, wd=str(REPO), meta_info=meta)
        plt.close(fig)


def source_diff(paths):
    patches = []
    for path in paths:
        rel = str(path.resolve().relative_to(REPO))
        tracked = subprocess.run(["git", "ls-files", "--error-unmatch", "--", rel], cwd=REPO,
                                 stdout=subprocess.DEVNULL, stderr=subprocess.DEVNULL).returncode == 0
        cmd = ["git", "diff", "HEAD", "--", rel] if tracked else ["git", "diff", "--no-index", "/dev/null", rel]
        result = subprocess.run(cmd, cwd=REPO, capture_output=True, text=True)
        if result.returncode not in (0, 1):
            raise RuntimeError(result.stderr)
        patches.append(result.stdout)
    return "".join(patches)


def summarize(truth, detector, spectra, args):
    result = dict(
        definitions=dict(
            truth_dimensions=["state (1S,2S,3S)", "pre-FSR pT", "pre-FSR |Y|"],
            purity="same truth and reco cell / matched reco in cell",
            stability="same truth and reco cell / matched truth in cell",
            skim_selection_fraction="matched selected / identifiable retained truth in skim cell",
            common_mask="Each state passes minimum effective matched MC, purity and stability.",
            coverage="Fraction of all selected matched signal (including fiducial flow) in common cells, per state.",
            detector_fraction="Fraction of all selected data in full 5D cells meeting minimum count, per category.",
            mass_half_width="Half the central 68% interval in matched MC, in GeV; arrays are [category][state].",
        ),
        mass_half_width=mass_widths(spectra), truth={}, detector=[],
    )
    for group, grids in truth.items():
        trials = [g.metrics(args.min_effective, args.min_diagonal) for g in grids]
        eligible = [i for i,t in enumerate(trials) if min(t["fraction_of_all_matched_in_common_cells"]) >= args.min_coverage]
        result["truth"][group] = dict(trials=trials, candidate=max(
            eligible, key=lambda i: trials[i]["common_usable_cells"], default=None))
    if detector[0].total.sum():
        result["detector"] = [g.metrics(args.min_data) for g in detector]
        # Require at least two mass bins per narrowest measured peak half-width.
        widths = [w for rows in result["mass_half_width"].values() for row in rows for w in row if w > 0]
        limit = min(widths)/2 if widths else None
        eligible = [i for i,t in enumerate(result["detector"]) if
                    min(c["fraction_in_populated_cells"] for c in t["counts"].values()) >= args.min_coverage and
                    limit is not None and max(np.diff(t["edges"]["mass"])) <= limit + 1e-8]
        result["detector_candidate"] = max(eligible, default=None)
        result["detector_mass_bin_width_limit"] = limit
    # A detector bin spanning several independent truth cells loses the direct
    # kinematic separation, even when the projected truth migration is diagonal.
    d = result.get("detector_candidate")
    if d is not None:
        edges = result["detector"][d]["edges"]
        for scan in result["truth"].values():
            scan["candidate_before_reco_constraint"] = scan["candidate"]
            trials = scan["trials"]
            eligible = [i for i,t in enumerate(trials)
                        if min(t["fraction_of_all_matched_in_common_cells"]) >= args.min_coverage
                        and set(t["pt_edges"]) <= set(edges["pt"])
                        and set(t["abs_y_edges"]) <= set(edges["y"])]
            scan["candidate"] = max(eligible, key=lambda i: trials[i]["common_usable_cells"], default=None)
    return result


def main():
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("input", help="Directory containing compact Upsilon Events trees")
    p.add_argument("--outdir", default=str(Path.home() / "public_html/CMS/Unfolding" /
                                           (datetime.date.today().strftime("%y%m%d") + "_upsilon")))
    p.add_argument("--stitching-factors", metavar="JSON")
    p.add_argument("--min-effective", type=float, default=100, help="Minimum matched effective MC per truth cell and state")
    p.add_argument("--min-diagonal", type=float, default=0.5, help="Minimum purity and stability in each truth cell")
    p.add_argument("--min-data", type=int, default=10, help="Minimum data entries for a populated detector cell")
    p.add_argument("--min-coverage", type=float, default=0.95, help="Minimum event coverage by usable cells")
    args = p.parse_args()
    if not (0 < args.min_coverage <= 1 and 0 < args.min_diagonal <= 1 and args.min_data > 0 and args.min_effective > 0):
        p.error("positive thresholds and fractions <= 1 required")
    groups, origins = source_files(Path(args.input), args.stitching_factors)
    factors = json.loads(Path(args.stitching_factors).read_text()) if args.stitching_factors else {}
    spectra, truth, gen_spectra, totals = {}, {}, {}, {}
    detector = [DetectorGrid(*trial) for trial in RECO_TRIALS]
    for sample, paths in groups.items():
        isdata = sample == "data"
        group = "stitched" if (factors and not isdata) else sample
        if group not in spectra:
            spectra[group] = Spectra()
        if not isdata and group not in truth:
            gen_spectra[group] = {k: np.zeros((3, len(edges)-1)) for k, (edges, _) in GEN_VARIABLES.items()}
            truth[group] = [TruthGrid(*trial) for trial in TRUTH_TRIALS]
        factor = factors[sample]["scale_pb_per_generator_weight"] if factors and not isdata else 1.
        totals[sample] = {"rows": 0, "barrel": 0, "high": 0, "gen_states": [0,0,0], "gen_angle_pairs": [0,0,0]}
        columns = [*VARIABLES, "cat", "state", "matched", "weight"]
        if not isdata:
            columns += ["genpt", "geny", "gencostheta", "genphi"]
        for a in uproot.iterate({str(p): "Events" for p in paths}, columns, step_size=250_000, library="np",
                                handler=uproot.source.file.MultithreadedFileSource, num_workers=1):
            w = a["weight"].astype(float) * factor
            spectra[group].fill(a, w)
            entry = totals[sample]
            entry["rows"] += len(w)
            entry["barrel"] += int(np.count_nonzero(a["cat"] == 1))
            entry["high"] += int(np.count_nonzero(a["cat"] == 2))
            if isdata:
                for grid in detector:
                    grid.fill(a)
            else:
                fill_gen(gen_spectra[group], a, w)
                for grid in truth[group]:
                    grid.fill(a, w)
                angles = np.isfinite(a["gencostheta"]) & np.isfinite(a["genphi"])
                for j in range(3):
                    state = a["state"] == j+1
                    entry["gen_states"][j] += int(state.sum())
                    entry["gen_angle_pairs"][j] += int((state & angles).sum())
        print(sample, totals[sample], flush=True)

    directory = Path(args.outdir)
    directory.mkdir(parents=True, exist_ok=True)
    result = summarize(truth, detector, spectra, args)
    provenance = dict(
        counts=totals, raw_inputs={s: len(f) for s, f in origins.items()},
        manifest_sha256={s: hashlib.sha256("\n".join(f).encode()).hexdigest() for s, f in origins.items()},
        factors=factors, parameters=vars(args),
        script_sha256={p.name:hashlib.sha256(p.read_bytes()).hexdigest() for p in
                       (Path(__file__), Path(__file__).with_name("upsilon_binning.py"))},
    )
    result["reco_outside_plot_range_sumw"] = {
        group: {k: (spec.total - h.sum(axis=-1)).round(6).tolist() for k, h in spec.sumw.items()}
        for group, spec in spectra.items()
    }
    result.update(provenance)
    (directory/"binning.json").write_text(json.dumps(result, indent=2, allow_nan=False) + "\n")
    sources = (Path(__file__), Path(__file__).with_name("upsilon_binning.py"),
               REPO/"scripts/histmakers/upsilon_unfolding.py", REPO/"wremnants/upsilon_samples.py",
               REPO/"wremnants/production/include/upsilon_unfolding.hpp")
    plot_meta = dict(**provenance, git_diff=source_diff(sources))
    draw(spectra, directory, args, plot_meta)
    draw_truth(result["truth"], directory, args, plot_meta)
    draw_gen(gen_spectra, directory, args, plot_meta)


if __name__ == "__main__":
    main()
