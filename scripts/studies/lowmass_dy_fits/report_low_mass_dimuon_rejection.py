"""Tabulate the production mw low mass dimuon veto on the frozen background samples."""

import argparse
import csv
import html
import json
from pathlib import Path

import h5py
import numpy as np
from wums import ioutils

from run_companion_scan import REGIONS
from summarize_companion_scan import BOTTOM, CHARM, DY


SLICES = DY[:2]
COMBINED = "DY<10"
DATASETS = [*BOTTOM, *CHARM, *SLICES]
LABELS = dict(zip(DATASETS, ["Υ(1S)", "Υ(2S)", "Υ(3S)", "J/ψ", "ψ(2S)",
                            "DY μμ 0.2–2 GeV", "DY μμ 2–10 GeV"]))
LABELS[COMBINED] = "DY μμ 0.2–10 GeV"
REGION_ORDER = ("inclusive", *REGIONS)


def read_samples(directory, manifest, previous):
    """Accumulate raw counts, nominal yields and sumw² in separate pass/fail bins."""
    samples = {}
    luminosity = manifest["luminosity_fb"]
    with previous.open() as stream:
        reference = {(r["process"], r["region"]): r for r in csv.DictReader(stream)
                     if float(r["dz_max_cm"]) == 0.2}
    for path in sorted(directory.glob("*_rejection_*.hdf5")):
        with h5py.File(path) as source:
            for key in source:
                name = key.removesuffix("_2016PostVFP")
                if name not in DATASETS:
                    continue
                if name in samples:
                    raise ValueError(f"Duplicate dataset {key}")
                result = ioutils.pickle_load_h5py(source[key])
                info = manifest["samples"][key]
                assert sorted(result["dataset"]["filepaths"]) == sorted(info["filepaths"])
                assert result["event_count"] == info["event_count"]
                assert result["weight_sum"] == info["weight_sum"]
                assert result["dataset"]["xsec"] == info["xsec"]
                scale = luminosity * 1000 * info["xsec"] * result.get("gen_filter_eff", 1.) / result["weight_sum"]
                output = result["output"]
                outcomes = []
                for state in ("pass", "fail"):
                    label = "lowMassDimuon_" + state
                    h, raw = (output[k].get() for k in (label, label + "_raw"))
                    assert h.axes.name == ("region",) and h.axes == raw.axes
                    np.testing.assert_array_equal(h.axes[0].edges, np.arange(len(REGIONS)+1))
                    n = raw.values()
                    np.testing.assert_array_equal(n, np.round(n))
                    np.testing.assert_array_equal(n, raw.variances())
                    outcomes.append([n, h.values(), h.variances()])
                v = np.array(outcomes)  # pass/fail, statistic, region
                nominal = output["nominal"].get().project("relIso", "mt")
                np.testing.assert_array_equal(nominal.axes["mt"].edges, [0., 20., 40., np.inf])
                np.testing.assert_array_equal(nominal.axes["relIso"].edges, [0., .15, np.inf])
                np.testing.assert_allclose(v[:, 1].sum(axis=0), nominal.values().ravel(), rtol=1e-9, atol=1e-6)
                np.testing.assert_allclose(v[:, 2].sum(axis=0), nominal.variances().ravel(), rtol=1e-9, atol=1e-6)
                v *= np.array([1., scale, scale**2])[None, :, None]
                # The archived scan used the same mw denominator and froze these input files.
                for i, region in enumerate(REGIONS):
                    prior = reference[name, region]
                    n, yield_, variance = v[:, :, i].sum(axis=0)
                    assert n == int(prior["raw_selected"])
                    np.testing.assert_allclose([yield_, variance], [float(prior["selected_yield"]),
                                               float(prior["selected_sumw2"])], rtol=1e-8, atol=1e-6)
                samples[name] = v
    if set(samples) != set(DATASETS):
        raise ValueError(f"Missing background samples {set(DATASETS) - set(samples)}")
    samples[COMBINED] = samples[SLICES[0]] + samples[SLICES[1]]
    return samples


def summarize(samples):
    rows = {}
    for name, data in samples.items():
        for region in REGION_ORDER:
            estimates = data.sum(axis=2) if region == "inclusive" else data[:, :, REGIONS.index(region)]
            (n_pass, passed, v_pass), (n_fail, failed, v_fail) = estimates
            total = passed + failed
            if total <= 0:
                raise ValueError(f"Nonpositive total for {name} {region}")
            f = failed / total
            stat = np.sqrt((1. - f)**2 * v_fail + f**2 * v_pass) / total
            rows[name, region] = dict(process=name, region=region, raw_rejected=int(n_fail),
                                      raw_selected=int(n_pass + n_fail), rejected_yield=failed,
                                      selected_yield=total, rejected_sumw2=v_fail, selected_sumw2=v_pass + v_fail,
                                      rejection_pct=100 * f, stat_pct=100 * stat)
    return rows


def render_table(rows, names, raw=False):
    def cell(row):
        if raw:
            return f"{row['raw_rejected']:,} / {row['raw_selected']:,}"
        return f"{row['rejection_pct']:.2f} ± {row['stat_pct']:.2f}"
    table = ['<div class="scroll"><table><thead><tr><th rowspan="2" scope="col">MC sample</th>',
             '<th rowspan="2" scope="col">Inclusive</th><th colspan="3" scope="colgroup">Pass isolation</th>',
             '<th colspan="3" scope="colgroup">Fail isolation</th></tr><tr>']
    for region, mt in zip(REGIONS, ["0–20", "20–40", "≥40"] * 2):
        table.append(f'<th scope="col">{region} · {mt} GeV</th>')
    table.append('</tr></thead><tbody>')
    for name in names:
        table.append(f'<tr><th scope="row">{html.escape(LABELS[name])}</th>')
        table.extend(f'<td>{cell(rows[name,region])}</td>' for region in REGION_ORDER)
        table.append('</tr>')
    table.append('</tbody></table></div>')
    return ''.join(table)


def report(rows, manifest):
    samples = [manifest["samples"][s + "_2016PostVFP"] for s in DATASETS]
    count_files = sum(len(s["filepaths"]) for s in samples)
    count_events = sum(s["event_count"] for s in samples)
    process_order = [*BOTTOM, *CHARM, COMBINED, *SLICES]
    lower_mass_shares = {region: 100 * rows[SLICES[0], region]["selected_yield"]
                         / rows[COMBINED, region]["selected_yield"] for region in ("inclusive", "D")}
    return f'''<!doctype html><html lang="en"><meta charset="utf-8"><meta name="viewport" content="width=device-width,initial-scale=1">
<title>Background rejection from the low mass dimuon veto</title>
<style>body{{max-width:1350px;margin:2rem auto;padding:0 18px;font:16px/1.5 system-ui;color:#172735}}th,td{{white-space:nowrap;text-align:right;padding:6px 10px;border-bottom:1px solid #d7dee2;font-variant-numeric:tabular-nums}}thead th{{background:#edf3f5}}thead th[colspan]{{text-align:center}}th:first-child{{text-align:left}}table{{border-collapse:collapse}}.scroll{{overflow-x:auto;margin:1em 0 2em}}a{{color:#145c84}}</style>
<h1>Background rejection from the low mass dimuon veto</h1>
<p>2016 post-VFP MC · {count_files} input files · {count_events:,} input MC events processed</p>
<h2>Fraction of selected events rejected [%]</h2>
<p>The denominator is the nominal reconstructed <code>mw</code> selection before the veto, in the indicated region. The numerator is the subset with at least one qualifying pair. Each entry gives the nominal-weighted rejection ± its MC statistical uncertainty in percentage points. Region D is the W signal region. Passing isolation means vertex-agnostic relative isolation below 0.15. The transverse-mass bins begin at 0, 20 and 40 GeV.</p>
{render_table(rows,process_order)}
<p>The combined DY row covers 0.2–10 GeV dimuon Drell–Yan and includes the photon vacuum-polarization and muon mass-threshold weights. We normalize each generator-mass slice to its cross section and sum of generated event weights before adding its rejected and selected yields. The 0.2–2 GeV slice contributes {lower_mass_shares['inclusive']:.1f}% of the pre-veto DY yield inclusively and {lower_mass_shares['D']:.1f}% in region D.</p>
<p>The MC statistical uncertainty uses the sums of squared nominal weights for the disjoint veto-pass and veto-fail samples, with sample normalizations held fixed.</p>
<h2>Unweighted MC events, rejected / selected</h2>
<p>These counts give the size of the simulated samples in each region. The combined DY counts add the two filesets directly.</p>
{render_table(rows,process_order,raw=True)}
<h2>Veto definition</h2>
<p>The selected analysis muon is paired with each other loose-ID muon using the companion’s standard KF <code>Muon_pt</code>, <code>Muon_eta</code>, <code>Muon_phi</code> and <code>Muon_mass</code>. A companion must have opposite charge, p<sub>T</sub> &gt; 3 GeV and |η| &lt; 2.4. The same pair must satisfy ΔR &lt; 1.0, m<sub>μμ</sub> &lt; 12 GeV and |dz<sub>tag</sub> − dz<sub>companion</sub>| &lt; 0.2 cm using the signed <code>Muon_dz</code> values.</p>
</html>'''


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("directory", type=Path, help="Production pass/fail histograms")
    parser.add_argument("--manifest", required=True, type=Path, help="Frozen mw MC input manifest")
    parser.add_argument("--previous-scan", required=True, type=Path, help="Archived mw_dz_scan.csv for denominator closure")
    parser.add_argument("--csv", required=True, type=Path)
    parser.add_argument("--html", required=True, type=Path)
    args = parser.parse_args()
    manifest = json.loads(args.manifest.read_text())
    rows = summarize(read_samples(args.directory, manifest, args.previous_scan))
    with args.csv.open("w", newline="") as stream:
        writer = csv.DictWriter(stream, fieldnames=next(iter(rows.values())).keys())
        writer.writeheader()
        writer.writerows(rows.values())
    args.html.write_text(report(rows, manifest))


if __name__ == "__main__":
    main()
