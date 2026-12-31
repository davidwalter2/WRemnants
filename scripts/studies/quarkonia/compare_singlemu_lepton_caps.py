"""Compare the 60 and 200 GeV single-muon selections on a common generator interval."""
import argparse
import csv
import hashlib
import json
from pathlib import Path

import h5py
import numpy as np

from export_upsilon_covariance import coefficient_covariance, ratios
from report_upsilon_phi_split import interval, table


PROCESS_LABEL = {"Y1S": "Υ(1S)", "Y2S": "Υ(2S)", "Y3S": "Υ(3S)", "DY": "DY"}
COMPONENTS = ("sigmaUL", "H0", "H1", "H2", "A0", "A1", "A2")
KINEMATIC_COLUMNS = ("ptll", "trigMuons_pt0", "nonTrigMuons_pt0", "singleMuTagEfficiencyPt",
                     "singleMuTagEfficiencySAPt", "singleMuTagEfficiencyUT", "nominal_weight")
OUTSIDE = ("tag_pt_below24", "tag_pt_ge65", "standalone_pt_below24", "standalone_pt_ge65",
           "ut_below_m30", "ut_ge100", "any_outside")
UT_DIAGNOSTICS = ("ut_zero", "abs_ut_below5")
REGIONS = ("all", "both_below60", "one_or_both_ge60", "reco_pt_ge65", "reco_pt_ge80",
           "reco_pt_ge100", "reco_pt_ge140")
REGION_LABELS = ("All selected", "Both muons below 60 GeV", "At least one muon at or above 60 GeV",
                 *(f"Dimuon pT ≥ {threshold} GeV" for threshold in (65, 80, 100, 140)))


def write_csv(path, rows):
    with path.open("w", newline="") as f:
        writer = csv.DictWriter(f, fieldnames=list(rows[0]))
        writer.writeheader()
        writer.writerows(rows)


def write_html(path, title, blocks):
    style = ("body{font:16px/1.5 system-ui,sans-serif;max-width:79rem;margin:2rem auto;padding:0 1rem}"
             ".scroll{overflow-x:auto}table{border-collapse:collapse}th,td{padding:.3rem .6rem;"
             "text-align:right;border-bottom:1px solid #ddd}td:first-child{text-align:left}")
    path.write_text(f'<!doctype html><html lang="en"><meta charset="utf-8"><meta name="viewport" '
                    f'content="width=device-width"><title>{title}</title><style>{style}</style>'
                    f'<main><h1>{title}</h1>\n' + "\n".join(blocks) + "</main></html>\n")


def project(path):
    with h5py.File(path) as f:
        states = f["resonances"].asstr()[:].tolist()
        np.testing.assert_array_equal(states, list(PROCESS_LABEL))
        np.testing.assert_array_equal(f["helicity/components"].asstr()[:], ["sigmaUL","sigma0","sigma1","sigma2"])
        pt = f["gen_pt_edges"][:]
        y = f["gen_absy_edges"][:]
        h = f["helicity/postfit"][:]
        covariance = f["helicity/covariance"][:]
    if h.shape != (len(states), len(pt)-1, len(y)-1, 4) or np.count_nonzero(pt == 65.) != 1 or not np.isposinf(pt[-1]):
        raise ValueError(f"The generator axes in {path} must cover [65, infinity) exactly")
    # Map all helicities on the fine grid to [state, rapidity, helicity] with a
    # linear sum. This preserves both bin-to-bin and helicity correlations.
    select_pt = (pt[:-1] >= 65.).astype(float)
    combine = np.kron(np.eye(len(states)), np.kron(select_pt[None,:], np.eye((len(y)-1)*4)))
    tail = (combine @ h.ravel()).reshape(len(states), len(y)-1, 4)
    joint = combine @ covariance @ combine.T
    result = {}
    for index, values in enumerate(tail.reshape(-1,4)):
        block = slice(4*index, 4*index+4)
        cov = joint[block,block]
        errors = np.sqrt(cov.diagonal())
        if values[0] == 0:
            angles = angle_errors = np.full(3, np.nan)
        else:
            angles = ratios(values)[1:]
            angle_errors = np.sqrt(coefficient_covariance(values, cov).diagonal())[1:]
        s, iy = divmod(index, len(y)-1)
        result[states[s], iy] = np.r_[values, angles], np.r_[errors, angle_errors]
    return y, result


def compare(args):
    out = args.outdir
    out.mkdir(parents=True, exist_ok=True)
    y, old = project(args.old)
    y_new, new = project(args.new)
    np.testing.assert_array_equal(y, y_new)
    np.testing.assert_array_equal(y, [0., 0.55, 1.25, 2.4])
    rows, rates, angle_tables = [], [], [[], [], []]
    unit = ("pb", "pb", "pb", "pb", "1", "1", "1")
    for (state, iy), (v60, e60) in old.items():
        v200, e200 = new[state, iy]
        weak60 = abs(v60[0]) <= e60[0]
        weak200 = abs(v200[0]) <= e200[0]
        label = [PROCESS_LABEL[state], interval(y[iy], y[iy+1])]
        frac60 = e60[0] / abs(v60[0]) if v60[0] else np.nan
        frac200 = e200[0] / abs(v200[0]) if v200[0] else np.nan
        rates.append([*label, f"{v60[0]:.4f} ± {e60[0]:.4f}", f"{100*frac60:.1f}%",
                      f"{v200[0]:.4f} ± {e200[0]:.4f}", f"{100*frac200:.1f}%"])
        for k, name in enumerate(COMPONENTS):
            gain = e60[k]/e200[k] if e200[k] else np.nan
            if k >= 4:
                if weak60 or weak200:
                    gain = np.nan
                angle_tables[k-4].append([*label, f"{v60[k]:.3g} ± {e60[k]:.2g}{' *' if weak60 else ''}",
                                          f"{v200[k]:.3g} ± {e200[k]:.2g}{' *' if weak200 else ''}",
                                          f"{gain:.2f}" if np.isfinite(gain) else "—"])
            rows.append(dict(process=state, absY_low=y[iy], absY_high=y[iy+1], gen_pt_low=65,
                             gen_pt_high="inf", observable=name, unit=unit[k], value_60=v60[k], error_60=e60[k],
                             value_200=v200[k], error_200=e200[k], error60_over_error200=gain,
                             rate_relative_error_60=frac60, rate_relative_error_200=frac200,
                             weak_UL_60=bool(weak60), weak_UL_200=bool(weak200)))
    write_csv(out/"lepton_pt_comparison.csv", rows)
    blocks = ["<p>Both fits measure the same pre-FSR pT ≥ 65 GeV cross section in each |Y| interval. "
              "The 200 GeV cap includes events from the 60 GeV selection. The central values and errors below "
              "come from each fit’s observed postfit covariance. A significance for their difference would "
              "require their cross-fit covariance.</p>",
              "<p>For each fit, the helicity cross sections are summed over pT with all correlations before "
              "forming Aᵢ = Hᵢ/σUL. The reported angular errors use first-order propagation, including their "
              "covariance with σUL. An asterisk marks a fitted rate whose one-sigma interval contains zero. "
              "A symmetric error on Aᵢ can be misleading in these cells.</p>",
              "<h2>Integrated rate</h2><p>Υ rates include the dimuon branching fraction. DY covers "
              "8–12 GeV before final-state radiation. Relative precision is the standard error divided by "
              "the magnitude of the fitted rate.</p>",
              table(["Process","|Y|","60 GeV cap [pb]","Relative error","200 GeV cap [pb]","Relative error"], rates)]
    previous, previous_errors = old["Y2S", 1]
    wider, wider_errors = new["Y2S", 1]
    blocks.append(f"<p>For Υ(2S) in 0.55 ≤ |Y| &lt; 1.25, the 60 GeV fit gives "
                  f"σUL = {previous[0]:.3f} ± {previous_errors[0]:.3f} pb and A₂ = {previous[6]:.1f} "
                  f"± {previous_errors[6]:.1f}. With the 200 GeV cut, σUL = {wider[0]:.3f} "
                  f"± {wider_errors[0]:.3f} pb and A₂ = {wider[6]:.3g} ± {wider_errors[6]:.2g}.</p>")
    for i, angle_rows in enumerate(angle_tables):
        blocks += [f"<h2>A{i}</h2>",table(["Process","|Y|","60 GeV cap","200 GeV cap","Error₆₀ / error₂₀₀"], angle_rows)]
    blocks.append('<p><a href="lepton_pt_comparison.csv">Values and uncertainties for σUL, each Hᵢ and each Aᵢ (CSV)</a> · '
                  '<a href="singlemu_unfolding.html">200 GeV unfolding</a> · '
                  '<a href="../261206_upsilon_singlemu/singlemu_unfolding.html">60 GeV unfolding</a></p>')
    for name, path in (("60",args.old),("200",args.new)):
        blocks.append(f"<small>{name} GeV covariance SHA-256 <code>{hashlib.sha256(path.read_bytes()).hexdigest()}</code></small><br>")
    write_html(out/"lepton_pt_comparison.html", "Effect of the lepton pT cap on the unfolded high-pT tail", blocks)


def coverage(args):
    import uproot

    out = args.outdir
    out.mkdir(parents=True, exist_ok=True)
    inventory = json.loads(args.inventory.read_text())
    if not inventory["complete"] or inventory["lepton_pt_max_GeV"] != 200:
        raise ValueError("The coverage report requires the complete 200 GeV inventory")
    mc = [r for r in inventory["shards"] if not r["is_data"]]
    if len(set(r["path"] for r in mc)) != len(mc):
        raise ValueError("Repeated MC shard")
    lumi = 1000 * inventory["lumi_fb"]
    processes = sorted(set(r["process"] for r in mc))
    totals = {(proc,region):np.zeros(3+len(OUTSIDE)+len(UT_DIAGNOSTICS)) for proc in processes for region in REGIONS}
    for row in mc:
        raw_count = 0
        with uproot.open(row["path"], handler=uproot.source.file.MemmapSource) as src:
            for a in src["Events"].iterate(KINEMATIC_COLUMNS, library="np", step_size="32 MB"):
                if not all(np.isfinite(a[k]).all() for k in KINEMATIC_COLUMNS):
                    raise ValueError(f"Nonfinite SF input or event weight in {row['path']}")
                pt, tag, probe, tnp, sta, ut, weight = (a[k] for k in KINEMATIC_COLUMNS)
                raw_count += len(pt)
                if np.any((tag <= 26) | (tag >= 200) | (probe <= 3) | (probe >= 200)):
                    raise ValueError(f"Unexpected 200 GeV selection in {row['path']}")
                w = weight.astype(float) * (lumi * row["pb_per_weight"])
                added = (tag >= 60) | (probe >= 60)
                edges = [tnp < 24, tnp >= 65, sta < 24, sta >= 65, ut < -30, ut >= 100]
                edges.append(np.logical_or.reduce(edges))
                conditions = [*edges, ut == 0, np.abs(ut) < 5]
                masks = (np.ones(len(pt),dtype=bool), ~added, added, pt >= 65, pt >= 80, pt >= 100, pt >= 140)
                for region, mask in zip(REGIONS, masks):
                    totals[row["process"],region] += [mask.sum(), w[mask].sum(), np.square(w[mask]).sum(),
                                                       *(w[mask & selected].sum() for selected in conditions)]
        if raw_count != row["selected"]:
            raise ValueError(f"Incorrect event count in {row['path']}")
    for region in REGIONS:
        totals["all_MC",region] = sum(totals[proc,region] for proc in processes)
    rows, summary, added_by_process = [], [], []
    for (proc,region), values in totals.items():
        raw, mu, variance = values[:3]
        row = dict(process=proc, region=region, entries=int(raw), expected=mu, mc_variance=variance)
        for key, value in zip((*OUTSIDE, *UT_DIAGNOSTICS), values[3:]):
            row[key+"_expected"] = value
            row[key+"_fraction"] = value/mu if mu else np.nan
        within = mu - row["any_outside_expected"]
        row["all_listed_axes_within_expected"] = within
        row["all_listed_axes_within_fraction"] = within/mu if mu else np.nan
        rows.append(row)
        if region == "one_or_both_ge60" and proc != "all_MC":
            keys = ("tag_pt_ge65", "standalone_pt_ge65", "ut_ge100", "any_outside")
            fractions = [f"{100*row[key+'_fraction']:.2f}%" if mu else "—" for key in keys]
            added_by_process.append([PROCESS_LABEL.get(proc,proc), f"{mu:,.1f}", *fractions])
        if proc == "all_MC":
            percentages = [f"{100*value/mu:.2f}%" if mu else "—" for value in (*values[3:3+len(OUTSIDE)], within)]
            summary.append([REGION_LABELS[REGIONS.index(region)], f"{mu:,.1f}", *percentages])
    write_csv(out/"muon_sf_coverage.csv", rows)
    upsilon_tail = [r for r in rows if r["process"] in ("Y1S","Y2S","Y3S") and r["region"] == "reco_pt_ge100"]
    tail_yield = sum(r["expected"] for r in upsilon_tail)
    ut_note = ""
    if tail_yield:
        at_zero = sum(r["ut_zero_expected"] for r in upsilon_tail) / tail_yield
        near_zero = sum(r["abs_ut_below5_expected"] for r in upsilon_tail) / tail_yield
        ut_note = (f" For Υ events with dimuon pT ≥ 100 GeV, {at_zero:.2%} of the signal yield has uT = 0 "
                   f"and {near_zero:.2%} has |uT| &lt; 5 GeV.")
    blocks = [f"<p>The 200 GeV single-muon selection is evaluated on the complete MC prediction at "
              f"{lumi/1000:.4f} fb⁻¹. Each fraction uses the nominal event weights, signed generator normalization "
              "and cross section of its sample. The 60 GeV threshold is evaluated on the reconstructed tag and probe momenta.</p>",
              "<p>The tag efficiencies use pT bins spanning [24,65) GeV and trigger and isolation use "
              "uT in [−30,100) GeV. The standalone pT enters the tracking factor. Underflow and overflow "
              "use the nearest tabulated bin. A candidate may fall outside more than one axis. "
              "The last two columns count each candidate once across the three coordinates shown. "
              "The uT input is projected onto the tag direction. "
              "For DY it uses the pre-FSR boson momentum. For Υ it uses the vector sum of prompt generator-level "
              f"leptons, neutrinos and photons selected by the native efficiency helper.{ut_note}</p>",
              table(["Reco region","Expected events","Tag pT &lt; 24","Tag pT ≥ 65","Standalone pT &lt; 24",
                     "Standalone pT ≥ 65","uT &lt; −30","uT ≥ 100","Any of three outside","Within all three"],summary),
              "<h2>Newly accepted events by process</h2><p>At least one reconstructed muon has pT ≥ 60 GeV.</p>",
              table(["Process","Expected events","Tag pT ≥ 65","Standalone pT ≥ 65","uT ≥ 100","Any of three outside"],
                    added_by_process),
              '<p><a href="muon_sf_coverage.csv">Per-process signed yields and fractions (CSV)</a> · '
              '<a href="singlemu_unfolding.html">200 GeV unfolding</a></p>',
              f"<small>Inventory SHA-256 <code>{hashlib.sha256(args.inventory.read_bytes()).hexdigest()}</code></small>"]
    write_html(out/"muon_sf_coverage.html", "Muon efficiency calibration coverage", blocks)


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    commands = p.add_subparsers(dest="command", required=True)
    c = commands.add_parser("compare")
    c.add_argument("--old", type=Path, required=True)
    c.add_argument("--new", type=Path, required=True)
    m = commands.add_parser("coverage")
    m.add_argument("--inventory", type=Path, required=True)
    for cmd in (c,m):
        cmd.add_argument("--outdir", type=Path, required=True)
    args = p.parse_args()
    (compare if args.command=="compare" else coverage)(args)
