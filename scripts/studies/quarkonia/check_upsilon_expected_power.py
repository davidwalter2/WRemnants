"""Check nominal total prediction statistics in the barrel Υ unfolding detector cells."""

import argparse
import csv
import json
from pathlib import Path

import h5py
import numpy as np

from wremnants.upsilon_samples import LUMINOSITY_FB


LAYOUTS = ["phi_folded", "phi_folded_c6", "phi_folded_c8",
           "phi_split_c4", "phi_split_c6", "phi_split_c8"]
CELL_FIELDS = ["nphi", "ncos", "pt_low", "pt_high", "mass_low", "mass_high", "absy_low", "absy_high"]
ANGLE_FIELDS = ["phi_band", "phi_low", "phi_high", "cos_quantile"]
METRIC_FIELDS = ["expected_yield", "mc_variance", "mc_neff", "combined"]
TEST_METRICS = ["mc_neff", "expected_yield", "combined"]
THRESHOLD = 10


def metrics(expected, variance):
    if not np.all((expected > 0) & (variance > 0)):
        raise ValueError("Finite positive total yield and MC variance are required in every detector bin")
    return dict(expected_yield=expected, mc_variance=variance,
                mc_neff=expected**2 / variance, combined=expected**2 / (expected + variance))


def read_predictions(directory):
    with h5py.File(directory / "barrel_response.hdf5") as model, h5py.File(
        directory / "angular_map.hdf5"
    ) as mapping:
        cells = model["detector_cells"][:]
        np.testing.assert_array_equal(cells, mapping["cells"][:])
        phi = mapping["abs_phi_edges_over_pi"][:]
        np.testing.assert_array_equal(phi, model["abs_phi_edges_over_pi"][:])
        nphi = len(phi) - 1
        ncos = int(model.attrs.get("n_costheta_bins", nphi))
        gen = model["gen_pt_edges"][:]
        mass = mapping["mass_edges"][:]
        lumi = 1000 * LUMINOSITY_FB
        expected = lumi * model["nominal_pb"][:].sum(axis=0)
        variance = lumi**2 * model["sumw2_pb2"][:].sum(axis=0)
        shape = (len(cells), ncos, nphi)
        return cells, phi, mass, gen, expected.reshape(shape), variance.reshape(shape)


def write_csv(dest, fields, rows):
    with dest.open("w", newline="") as f:
        writer = csv.DictWriter(f, fieldnames=fields)
        writer.writeheader()
        writer.writerows(rows)


def numbers(row):
    # A JSON null in a pT upper edge denotes an open bin.
    return {key: float(value) if np.isfinite(value) else None for key, value in row.items()}


def summarize(rows):
    high_pt = [row for row in rows if row["pt_low"] >= 20]
    summary = {}
    for key in TEST_METRICS:
        lowest = min(rows, key=lambda row: row[key])
        lowest_high_pt = min(high_pt, key=lambda row: row[key])
        summary[key] = dict(
            minimum=float(lowest[key]), minimum_bin=numbers(lowest),
            below_10=sum(int(row[key] < THRESHOLD) for row in rows),
            pt20_minimum=float(lowest_high_pt[key]), pt20_minimum_bin=numbers(lowest_high_pt),
            pt20_below_10=sum(int(row[key] < THRESHOLD) for row in high_pt),
        )
    return summary


def collect(directory):
    cells, phi, mass, gen, expected, variance = read_predictions(directory)
    ncells, ncos, nphi = expected.shape
    model = metrics(expected, variance)
    grouped = metrics(expected.sum(axis=(1, 2)), variance.sum(axis=(1, 2)))
    angles, parents = [], []
    for i, (_, y_low, y_high, pt_low, pt_high, mass_index) in enumerate(cells):
        lo, hi = mass[int(mass_index):int(mass_index) + 2]
        if y_low < 0 and y_low != -y_high:
            raise ValueError("Expected folded barrel rapidity bins or one symmetric signed interval")
        cell = dict(nphi=nphi, ncos=ncos, pt_low=pt_low, pt_high=pt_high,
                    absy_low=max(0.0, y_low), absy_high=y_high,
                    mass_low=round(float(lo), 10), mass_high=round(float(hi), 10))
        parents.append(dict(cell, **{key: float(value[i]) for key, value in grouped.items()}))
        for band in range(nphi):
            for q in range(ncos):
                angles.append(dict(
                    cell, phi_band=band + 1, phi_low=phi[band], phi_high=phi[band + 1], cos_quantile=q + 1,
                    **{key: float(value[i, q, band]) for key, value in model.items()},
                ))
    summary = dict(layout=directory.name, nphi=nphi, ncos=ncos, total_bins=len(angles),
                   pt20_bins=sum(int(r["pt_low"] >= 20) for r in angles), ncells=ncells,
                   metrics=summarize(angles), cell_metrics=summarize(parents),
                   reco_pt_edges=[float(x) if np.isfinite(x) else None for x in np.unique(cells[:, 3:5])],
                   reco_absy_edges=np.unique(np.maximum(cells[:, 1:3], 0)).tolist(),
                   gen_pt_edges=[float(x) if np.isfinite(x) else None for x in gen],
                   abs_phi_edges_over_pi=phi.tolist())
    return summary, angles, parents


def main():
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("barrel", type=Path)
    p.add_argument("outdir", type=Path)
    p.add_argument("--layouts", nargs="+", default=LAYOUTS)
    args = p.parse_args()
    args.outdir.mkdir(parents=True, exist_ok=True)
    summaries, all_angles, all_cells = [], [], []
    for layout in args.layouts:
        summary, angles, parents = collect(args.barrel / layout)
        summaries.append(summary)
        all_angles.extend(angles)
        all_cells.extend(parents)
    low = [r for r in all_angles if any(r[key] < THRESHOLD for key in TEST_METRICS)]
    fields = CELL_FIELDS + ANGLE_FIELDS + METRIC_FIELDS
    write_csv(args.outdir / "expected_angular_bins.csv", fields, all_angles)
    write_csv(args.outdir / "expected_below_10.csv", fields, low)
    write_csv(args.outdir / "expected_cells.csv", CELL_FIELDS + METRIC_FIELDS, all_cells)
    report = dict(luminosity_fb=LUMINOSITY_FB, threshold=THRESHOLD,
                  mc_neff_definition="mu**2 / mc_variance",
                  combined_definition="mu**2 / (mu + mc_variance)",
                  layouts=summaries)
    (args.outdir / "expected_power.json").write_text(json.dumps(report, indent=2, allow_nan=False) + "\n")


if __name__ == "__main__":
    main()
