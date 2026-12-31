"""Expected best-case precision of candidate Υ generator pT intervals in the selected single-muon sample."""

import argparse
import csv
import json
from pathlib import Path

import numpy as np
import uproot

from singlemu_upsilon_binning import ABS_Y_EDGES, GEN_PT_EDGES, MASS_EDGES, RECO_PT_EDGES, power


# Compare the proposed high-pT intervals to alternatives that merge the tail.
BANDS = [(0,35), (35,40), (40,45), (45,50), (50,55), (55,65), (65,80), (80,np.inf),
         (55,80), (65,np.inf), (55,np.inf), (65,70), (70,np.inf), (65,75), (75,np.inf)]
NAMES = ["UL", "A0", "A1", "A2"]


def summarize(inventory, output, report=None, occupancy_inventory=None):
    info = json.loads(inventory.read_text())
    rows = []
    for state in ["Y1S", "Y2S", "Y3S"]:
        shards = [s for s in info["shards"] if s["process"] == state]
        if not shards:
            raise ValueError(f"No {state} sample")
        shape = (len(BANDS), len(ABS_Y_EDGES)-1)
        fisher = np.zeros((*shape, 4, 4))
        variance = np.zeros(shape)
        nevents = np.zeros(shape, dtype=int)
        retained = np.zeros(shape)
        for shard in shards:
            branches = ["singleMuTruthPt", "singleMuTruthAbsY", "singleMuTruthCos", "singleMuTruthPhi",
                        "singleMuTruthValid", "ptll", "absYll", "nominal_weight"]
            with uproot.open(shard["path"], handler=uproot.source.file.MemmapSource) as f:
                for batch in f["Events"].iterate(branches, step_size="32 MB", library="np"):
                    pt, y, c, phi, valid, r_pt, r_y, raw = (batch[k] for k in branches)
                    valid = valid.astype(bool) & np.isfinite(c) & np.isfinite(phi)
                    weights = raw * shard["pb_per_weight"] * info["lumi_fb"] * 1000
                    if np.any(weights[valid] < 0):
                        raise ValueError("Ideal signal Fisher estimate requires positive Υ weights")
                    sin_theta = np.sqrt(np.maximum(0, 1.-c*c))
                    # d log f / d(rate fraction, A0, A1, A2) evaluated at the
                    # native isotropic source (A0=2/3, A1=A2=0).
                    scores = np.stack([np.ones_like(c), .375*(1.-3.*c*c), 1.5*c*sin_theta*np.cos(phi),
                                       .375*(1.-c*c)*np.cos(2*phi)], axis=1)
                    for i,(lo,hi) in enumerate(BANDS):
                        for j,(yl,yh) in enumerate(zip(ABS_Y_EDGES[:-1], ABS_Y_EDGES[1:])):
                            mask = valid & (pt>=lo) & (pt<hi) & (y>=yl) & (y<yh)
                            w = weights[mask]
                            q = scores[mask]
                            fisher[i,j] += (q.T*w) @ q
                            variance[i,j] += (w*w).sum()
                            nevents[i,j] += mask.sum()
                            retained[i,j] += weights[mask & (r_pt>=lo) & (r_pt<hi) & (r_y>=yl) & (r_y<yh)].sum()
        for i,(lo,hi) in enumerate(BANDS):
            for j,(yl,yh) in enumerate(zip(ABS_Y_EDGES[:-1], ABS_Y_EDGES[1:])):
                F = fisher[i,j]
                rank = np.linalg.matrix_rank(F)
                if rank == 4:
                    cov = np.linalg.inv(F)
                    err = np.sqrt(np.diag(cov))
                    cor = cov/np.outer(err,err)
                    max_corr = np.max(np.abs(cor[np.triu_indices(4,1)]))
                else:
                    err, max_corr = [np.nan]*4, np.nan
                mu = F[0,0]
                rows.append([state,lo,hi,yl,yh,nevents[i,j],mu,mu**2/variance[i,j] if variance[i,j] else 0.,
                             retained[i,j]/mu if mu else np.nan, rank,*err,max_corr,
                             cor[0,3] if rank == 4 else np.nan])
    fields = ["state","gen_pt_low","gen_pt_high","absY_low","absY_high","matched_selected_MC_entries",
              "expected_matched_signal","effective_selected_MC","same_pt_and_y_reco_fraction",
              "ideal_rank",*(f"ideal_stat_error_{n}" for n in NAMES),"max_abs_ideal_corr","ideal_corr_UL_A2"]
    with output.open("w") as f:
        out = csv.writer(f)
        out.writerow(fields)
        out.writerows(rows)
    if report is not None:
        write_report(report, output, inventory, info, [dict(zip(fields,r)) for r in rows],
                     occupancy_inventory)


def tail_occupancy(inventory):
    info = json.loads(inventory.read_text())
    edges = [80., 95., np.inf]
    cells = np.zeros((2, 2, len(ABS_Y_EDGES)-1, len(MASS_EDGES)-1))
    for s in info["shards"]:
        if s["is_data"]:
            continue
        with uproot.open(s["path"], handler=uproot.source.file.MemmapSource) as f:
            for a in f["Events"].iterate(["ptll","absYll","mll","nominal_weight"], step_size="32 MB", library="np"):
                keep = (a["ptll"] >= edges[0]) & (a["absYll"] < ABS_Y_EDGES[-1])
                keep &= (a["mll"] >= MASS_EDGES[0]) & (a["mll"] < MASS_EDGES[-1])
                coord = tuple(np.searchsorted(e[1:-1],a[k][keep],side="right")
                              for k,e in zip(("ptll","absYll","mll"),(edges,ABS_Y_EDGES,MASS_EDGES)))
                w = a["nominal_weight"][keep].astype(float) * s["pb_per_weight"] * info["lumi_fb"] * 1000
                np.add.at(cells[0], coord, w)
                np.add.at(cells[1], coord, w*w)
    rejected = power(*cells[:,1])
    merged = power(*cells.sum(axis=1))
    return (f"<p>For reconstructed p<sub>T</sub> ≥ 95 GeV the signed MC mixture from "
            f"<code>{inventory.name}</code> gives expected statistical power below 10 in "
            f"{(rejected < 10).sum()} of {rejected.size} mass–rapidity cells, even after summing "
            f"all angles (minimum {rejected.min():.1f}). Combining [80, 95) GeV with the overflow "
            f"gives a minimum of {merged.min():.1f} and {(merged < 10).sum()} cells below 10. "
            "Here power is μ²/(μ + V<sub>MC</sub>), where μ is the expected event count "
            "and V<sub>MC</sub> is the sum of squared simulation weights.</p>")


def write_report(path, csv_path, inventory, info, rows, occupancy_inventory=None):
    def span(values, fmt):
        low, high = format(min(values),fmt), format(max(values),fmt)
        return low if low == high else f"{low}–{high}"

    def edges(values):
        return ", ".join(f"{x:g}" if np.isfinite(x) else "∞" for x in values)

    tail_table = []
    provenance = []
    occupancy = tail_occupancy(occupancy_inventory) if occupancy_inventory else ""
    for state in ["Y1S", "Y2S", "Y3S"]:
        shards = [s for s in info["shards"] if s["process"] == state]
        names = ", ".join(Path(s["path"]).parent.name for s in shards)
        s = shards[0]
        xsec = s["pb_per_weight"] * s["dataset_signed_denominator"]
        provenance.append(f"<tr><td>{s['sample']}</td><td>{names}</td><td>{xsec:g}</td>"
                          f"<td>{sum(r['selected'] for r in shards):,}</td></tr>")
        for low in (65, 70, 75, 80):
            selected = [r for r in rows if r["state"] == state and r["gen_pt_low"] == low
                        and np.isinf(r["gen_pt_high"])]
            items = [state.replace("Y","Υ(") + ")", f"≥{low}",
                     span([r["expected_matched_signal"] for r in selected], ".0f"),
                     span([100*r["ideal_stat_error_UL"] for r in selected], ".0f") + "%",
                     span([r["ideal_stat_error_A2"] for r in selected], ".2f"),
                     span([r["ideal_corr_UL_A2"] for r in selected], ".3f")]
            tail_table.append("<tr>"+"".join(f"<td>{x}</td>" for x in items)+"</tr>")
    path.write_text(f"""<!doctype html><html lang="en"><meta charset="utf-8">
<meta name="viewport" content="width=device-width"><title>SingleMuon Υ generator pT binning</title>
<style>body{{font:16px/1.5 system-ui,sans-serif;color:#26282b;max-width:62rem;margin:2rem auto;padding:0 1rem}}
table{{border-collapse:collapse}}td,th{{text-align:right;padding:.35rem .65rem;border-bottom:1px solid #ddd}}
td:first-child,th:first-child{{text-align:left}}section{{overflow:auto}}code{{font-size:.9em}}</style>
<h1>SingleMuon Υ generator p<sub>T</sub> binning</h1>
<p>The selected generator p<sub>T</sub> edges in GeV are <b>[{edges(GEN_PT_EDGES)}]</b>.
The detector edges are [{edges(RECO_PT_EDGES)}]. Both use |Y| edges [{edges(ABS_Y_EDGES)}].
The detector keeps three intervals above 65 GeV so the fit can use their different angular acceptances.</p>
{occupancy}
<p>A separate 80 GeV generator boundary makes the rate and A₂ nearly degenerate in each rapidity bin.
Extending the open bin down to 65 GeV improves both measurements. The lowest generator interval spans the single-muon trigger turn-on and extrapolates into an acceptance-limited region.</p>
<section><table><tr><th>Resonance</th><th>Generator p<sub>T</sub> [GeV]</th><th>Selected signal</th>
<th>Ideal σ(rate) / rate</th><th>Ideal σ(A₂)</th><th>Ideal ρ(rate, A₂)</th></tr>
{''.join(tail_table)}</table></section>
<p>Each range spans the three rapidity bins. The calculation uses all matched selected signal events in the specified generator interval at {info['lumi_fb']:.4f} fb<sup>−1</sup>.
It treats the three resonances as perfectly separated and measures the pre-FSR angles and generator bin of every event exactly. It profiles the rate and A₀, A₁ and A₂ simultaneously about an isotropic decay (A₀ = 2/3, A₁ = A₂ = 0). These statistical uncertainties are optimistic lower limits. The detector fit must also separate DY and the other resonances using reconstructed observables and propagate nuisance uncertainties.</p>
<h2>Signal samples</h2><section><table><tr><th>Dataset</th><th>Completed shard IDs</th><th>Literature σ [pb]</th><th>Selected MC entries</th></tr>
{''.join(provenance)}</table></section><p>Inputs are the complete Υ samples from <code>{inventory.name}</code>. The expected counts use the signed generator-weight denominator and the nominal detector weight.
The CSV gives each rapidity bin separately, including A₀ and A₁ uncertainties, effective MC counts and migration fractions.</p>
<p><a href="{csv_path.name}">Detailed bin table</a> · <a href="summary.html">Archived data and prediction</a></p></html>\n""")


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("inventory", type=Path)
    p.add_argument("output", type=Path)
    p.add_argument("--report", type=Path)
    p.add_argument("--occupancy-inventory", type=Path, help="All-process MC inventory for the reco overflow comparison")
    args = p.parse_args()
    summarize(args.inventory, args.output, args.report, args.occupancy_inventory)
