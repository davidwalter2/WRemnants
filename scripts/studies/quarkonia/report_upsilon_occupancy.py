"""Report the observed and fitted angular occupancy of the barrel Υ detector bins."""

import argparse
import csv
import json
from pathlib import Path

import h5py
import numpy as np

from wremnants.upsilon_samples import LUMINOSITY_FB


LAYOUTS = {4: "phi_folded", 6: "phi_folded_c6", 8: "phi_folded_c8"}
STAGES = ("observed", "prefit", "postfit")
FIELDS = (
    "ncos", "pt_low_GeV", "pt_high_GeV", "mass_low_GeV", "mass_high_GeV",
    "abs_phi_over_pi_low", "abs_phi_over_pi_high", "cos_quantile", "costheta_low",
    "costheta_high", "observed", "prefit", "postfit", "observed_in_cell",
)


def read_layout(path, ncos):
    with h5py.File(path / "angular_map.hdf5") as angular, h5py.File(
        path / "barrel_observed.hdf5"
    ) as fit, h5py.File(path / "barrel_response.hdf5") as response:
        cells = angular["cells"][:]
        np.testing.assert_array_equal(cells, fit["detector_cells"])
        np.testing.assert_array_equal(fit["observed"], response["data"])
        np.testing.assert_allclose(
            fit["prefit"], response["nominal_pb"][:].sum(axis=0) * (1000 * LUMINOSITY_FB)
        )
        cdf = angular["costheta_cdf"][:]
        ncells, nphi, ngrid = cdf.shape
        if angular.attrs.get("n_costheta_bins", nphi) != ncos:
            raise ValueError(f"Unexpected number of polar bins in {path}")
        result = {stage: fit[stage][:].reshape(ncells, ncos, nphi) for stage in STAGES}
        np.testing.assert_array_equal(result["observed"].sum(axis=(1, 2)), angular["data_counts"])
        np.testing.assert_array_equal(result["observed"], result["observed"].astype(np.int64))
        result["observed"] = result["observed"].astype(np.int64)
        result.update(cells=cells, phi=angular["abs_phi_edges_over_pi"][:], mass=angular["mass_edges"][:])

    # Invert the same piecewise-linear CDF as AngularMap.coordinates. For a plateau
    # exactly on a boundary, the first point reaching it starts the higher quantile.
    grid = np.linspace(-1, 1, ngrid)
    targets = np.arange(1, ncos) / ncos
    edges = np.empty((ncells, nphi, ncos + 1))
    for cell in range(ncells):
        for band, curve in enumerate(cdf[cell]):
            high = np.searchsorted(curve, targets, side="left")
            low = high - 1
            weight = (targets - curve[low]) / (curve[high] - curve[low])
            edges[cell, band] = np.r_[-1, grid[low] + weight * (grid[high] - grid[low]), 1]
    result["cos_edges"] = edges
    return result


def bin_rows(d):
    ncells, ncos, nphi = d["observed"].shape
    totals = d["observed"].sum(axis=(1, 2))
    for cell in sorted(range(ncells), key=lambda i: (d["cells"][i, 5], d["cells"][i, 3])):
        pt_lo, pt_hi, mass_idx = d["cells"][cell, 3:]
        m = int(mass_idx)
        for band in range(nphi):
            for q in range(ncos):
                obs = d["observed"][cell, q, band]
                yield dict(zip(FIELDS, (
                    ncos, pt_lo, pt_hi, *d["mass"][m:m + 2], *d["phi"][band:band + 2],
                    q + 1, *d["cos_edges"][cell, band, q:q + 2], obs,
                    d["prefit"][cell, q, band], d["postfit"][cell, q, band], totals[cell],
                )))


def table(headings, rows):
    head = "".join(f"<th scope='col'>{x}</th>" for x in headings)
    body = "".join("<tr>" + "".join(f"<td>{x}</td>" for x in row) + "</tr>" for row in rows)
    return f"<div class='scroll'><table><thead><tr>{head}</tr></thead><tbody>{body}</tbody></table></div>"


def report(layouts, sparse):
    six = layouts[6]
    cells, mass = six["cells"], six["mass"]
    pt20 = cells[:, 3] >= 20
    total = six["observed"].sum(axis=(1, 2))
    h = ["""<!doctype html><html lang="en"><meta charset="utf-8"><meta name="viewport" content="width=device-width">
    <title>Υ detector angular-bin occupancy</title><style>
    body{font:16px/1.5 system-ui,sans-serif;color:#182c3d;max-width:70em;margin:2em auto;padding:0 1em}
    h1,h2,h3{line-height:1.2}h2{margin-top:1.8em}a{color:#155787}.scroll{overflow-x:auto}
    table{border-collapse:collapse}td,th{padding:.3em .6em;text-align:right;border-bottom:1px solid #ccd4da;
    font-variant-numeric:tabular-nums}thead{background:#f2f5f7}tr:hover td{background:#f1f6fa}</style>
    <main><h1>Υ detector angular-bin occupancy</h1>
    <p>2016 post-VFP MuOnia data, 16.8 fb⁻¹, barrel category, |Y| &lt; 1.4.
    The cut is strictly fewer than five observed events in one reconstructed mass, p<sub>T</sub>,
    |φ*| and signed cos θ* bin. Prefit gives the luminosity-scaled nominal Υ + DY yield.
    Postfit gives the yield from the simultaneous data fit, including profiled MC statistical uncertainties.</p>"""]
    h.append(table(
        ["cos θ* bins per φ band", "Angular bins", "Observed &lt; 5", "Prefit &lt; 5", "Postfit &lt; 5",
         "Min. observed", "Min. prefit", "Min. postfit"],
        ([n, f'{d["observed"].size:,}', *(np.count_nonzero(d[s] < 5) for s in STAGES), d["observed"].min(),
          f'{d["prefit"].min():.2f}', f'{d["postfit"].min():.2f}'] for n, d in layouts.items())
    ))
    h.append(f"""<p>Before angular subdivision the {len(total)} mass–p<sub>T</sub> cells contain
    {total.sum():,} observed events. The smallest cell has {total.min():,}, the median has
    {np.median(total):,.0f} and the largest has {total.max():,}.</p>
    <p><a href="#sparse-6">Six-bin sparse list</a> · <a href="#sparse-8">Eight-bin sparse list</a></p>
    <h2>Inside each mass–p<sub>T</sub> cell</h2>
    <p>Each atlas page shows one reconstructed dimuon mass slice. Read across one p<sub>T</sub> row
    for the full angular distribution of that cell. The numbers are observed counts. The colors show
    the fraction of that row’s total in each angular bin. Each group of columns covers one of the
    four fixed intervals in |φ*|/π. Within a group, Q1 starts at the most negative cos θ*.
    The polar boundaries are trained on the combined nominal Υ + DY simulation separately for
    each mass–p<sub>T</sub> cell and each φ band.</p>""")
    h.append(table(
        ["Dimuon mass (GeV)", *[f"{n} polar bins" for n in layouts]],
        [["All mass slices", *[f'<a href="occupancy_c{n}.pdf">10-page PDF</a>' for n in layouts]]]
        + [[f"{lo:.1f}–{hi:.1f}", *[f'<a href="occupancy_c{n}_mass{m:02}.pdf">PDF</a>'
            for n in layouts]] for m, (lo, hi) in enumerate(zip(mass[:-1], mass[1:]), 1)]
    ))
    h.append("""<h3>How the angular populations vary</h3>
    <p>For reconstructed p<sub>T</sub> ≥ 20 GeV, the event-weighted shares in the four φ bands
    are shown below. The two middle bands collect most events. The polar quantiles aim for equal
    predicted populations <em>within each φ band</em>.</p>""")
    bands = ["0–¼", "¼–½", "½–¾", "¾–1"]
    shares = []
    for s in ("observed", "prefit"):
        counts = six[s][pt20].sum(axis=(0, 1))
        shares.append([s.capitalize(), *(f"{x:.2%}" for x in counts / counts.sum())])
    h.append(table(["|φ*|/π", *bands], shares))
    h.append("""<p>To measure the spread within a φ band, divide each polar-bin count by the
    mean of the polar bins in that same mass–p<sub>T</sub> cell and φ band, then take the RMS
    deviation from one. The table summarizes these spreads for p<sub>T</sub> ≥ 20 GeV, giving
    every cell and φ band equal weight. The nominal MC also supplied the quantile boundaries.
    The observed spread includes counting fluctuations.</p>""")
    spread_rows = []
    for n, d in layouts.items():
        row = [n]
        for stage in ("observed", "prefit"):
            counts = d[stage][pt20]
            rms = np.sqrt(np.mean((counts / counts.mean(axis=1, keepdims=True) - 1) ** 2, axis=1))
            row.extend(f"{x:.1%}" for x in np.quantile(rms, [0.5, 0.9]))
        spread_rows.append(row)
    h.append(table(["Polar bins", "Median, data", "90th percentile, data",
                    "Median, nominal MC", "90th percentile, nominal MC"], spread_rows))
    example, = np.flatnonzero((cells[:, 3] == 20) & (cells[:, 5] == len(mass) - 2))
    pt_lo, pt_hi = cells[example, 3:5]
    h.append(f"""<h3>Example with {int(total[example])} observed events</h3>
    <p>At mass {mass[-2]:.1f}–{mass[-1]:.1f} GeV and p<sub>T</sub> {pt_lo:g}–{pt_hi:g} GeV,
    the six-quantile layout gives the following observed counts. The last three rows give event
    totals in the corresponding φ band.</p>""")
    matrix = six["observed"][example]
    rows = [[f"Q{q}", *(f"<strong>{x}</strong>" if x < 5 else x for x in row)] for q, row in enumerate(matrix, 1)]
    for s in STAGES:
        row = six[s][example].sum(axis=0)
        rows.append([f"{s.capitalize()} total", *(f"{x:.0f}" if s == "observed" else f"{x:.1f}" for x in row)])
    h.append(table(["Signed cos θ* quantile", *bands], rows))
    high = pt20 & (cells[:, 5] == len(mass) - 2)
    h.append(f"""<p>Across all p<sub>T</sub> ≥ 20 GeV cells in this upper mass sideband, the
    six-quantile fit has {six["observed"][high].sum():,} observed events,
    {six["prefit"][high].sum():,.0f} expected prefit and {six["postfit"][high].sum():,.0f} expected
    postfit. The model overpredicts the total in this sideband as well as predicting fewer events
    in the two outer φ bands than in the middle bands.</p>""")
    for n in (6, 8):
        sparse_rows = [r for r in sparse if r["ncos"] == n]
        locations = {(r["mass_low_GeV"], r["pt_low_GeV"]) for r in sparse_rows}
        h.append(f"""<h2 id="sparse-{n}">{n} polar quantiles · {len(sparse_rows)} bins below five</h2>
        <p>These bins span {len(locations)} mass–p<sub>T</sub> cells.
        Q is numbered within its own φ band. Physical cos θ* boundaries are rounded to four decimals.
        Observed, prefit and postfit entries are in events.</p>""")
        h.append(table(
            ["Mass (GeV)", "Reco p<sub>T</sub> (GeV)", "|φ*|/π", "Q", "cos θ* interval", "Observed",
             "Prefit", "Postfit"],
            ([f'{r["mass_low_GeV"]:.1f}–{r["mass_high_GeV"]:.1f}', f'{r["pt_low_GeV"]:g}–{r["pt_high_GeV"]:g}',
              f'{r["abs_phi_over_pi_low"]:g}–{r["abs_phi_over_pi_high"]:g}', r["cos_quantile"],
              f'{r["costheta_low"]:.4f} to {r["costheta_high"]:.4f}', r["observed"], f'{r["prefit"]:.2f}',
              f'{r["postfit"]:.2f}'] for r in sparse_rows)
        ))
    return "\n".join(h + ["</main></html>"])


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("barrel", type=Path)
    parser.add_argument("output", type=Path)
    args = parser.parse_args()
    layouts = {n: read_layout(args.barrel / name, n) for n, name in LAYOUTS.items()}
    previous = json.loads((args.barrel / "cos_scan" / "cos_scan.json").read_text())
    for n, layout in layouts.items():
        np.testing.assert_array_equal(layout["cells"], layouts[4]["cells"])
        np.testing.assert_array_equal(layout["mass"], layouts[4]["mass"])
        np.testing.assert_array_equal(layout["phi"], layouts[4]["phi"])
        for s in ("observed", "prefit"):
            np.testing.assert_allclose(layout[s].sum(axis=1), layouts[4][s].sum(axis=1))
        if previous[str(n)]["data_bins_lt5"] != np.count_nonzero(layout["observed"] < 5):
            raise ValueError(f"Occupancy differs from the {n}-bin scan")
    (args.output / "plots").mkdir(parents=True, exist_ok=True)
    sparse = []
    with (args.output / "angular_bin_counts.csv").open("w", newline="") as f:
        writer = csv.DictWriter(f, FIELDS)
        writer.writeheader()
        for d in layouts.values():
            for row in bin_rows(d):
                writer.writerow(row)
                if row["observed"] < 5:
                    sparse.append(row)
    with (args.output / "sparse_angular_bins.csv").open("w", newline="") as f:
        writer = csv.DictWriter(f, FIELDS)
        writer.writeheader()
        writer.writerows(sparse)
    (args.output / "plots" / "occupancy.html").write_text(report(layouts, sparse))


if __name__ == "__main__":
    main()
