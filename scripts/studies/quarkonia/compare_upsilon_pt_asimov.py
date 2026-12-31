"""Compare barrel Υ Asimov fits on different pre-FSR and detector pT grids."""

import argparse
import csv
import json
from pathlib import Path

import h5py
import numpy as np

from compare_upsilon_phi_asimov import load_fit
from export_upsilon_covariance import STATES, coefficient_covariance, ratios
from wremnants.upsilon_samples import LUMINOSITY_FB


OBS = ("UL", "A0", "A1", "A2")


def correlation(cov):
    sigma = np.sqrt(np.diag(cov))
    return cov / np.outer(sigma, sigma)


def name(idx, shape, edges, components):
    s, p, c = np.unravel_index(idx, shape)
    return dict(state=STATES[s], pt_low=float(edges[p]),
                pt_high=float(edges[p + 1]) if np.isfinite(edges[p + 1]) else None,
                component=components[c])


def worst_pair(corr, mask, shape, edges, components):
    rows, cols = np.where(np.triu(mask, k=1))
    i = np.argmax(np.abs(corr[rows, cols]))
    a, b = rows[i], cols[i]
    return dict(rho=float(corr[a, b]), first=name(a, shape, edges, components),
                second=name(b, shape, edges, components))


def pt_correlations(corr, shape, edges, components):
    s, p, c = np.indices(shape).reshape(3, -1)
    same_s = s[:, None] == s
    same_c = c[:, None] == c
    cross_pt = p[:, None] != p
    nbr = np.abs(p[:, None] - p) == 1
    summary = {}
    for min_pt in (0, 20):
        domain = (edges[p, None] >= min_pt) & (edges[p] >= min_pt)
        bounds = dict(worst_cross_pt=worst_pair(corr, cross_pt & domain, shape, edges, components),
                      worst_cross_pt_same_state_component=worst_pair(
                          corr, cross_pt & domain & same_s & same_c, shape, edges, components))
        neighbors = {}
        for i, component in enumerate(components):
            mask = np.triu(nbr & same_s & same_c & domain & (c == i), k=1)
            neighbors[component] = dict(
                median_abs=float(np.median(np.abs(corr[mask]))),
                worst=worst_pair(corr, mask, shape, edges, components))
        bounds["neighbors_same_state"] = neighbors
        summary[f"pt_ge_{min_pt}"] = bounds
    return summary


def projection(edges, low, high, nominal, cov):
    """Sum helicity cross sections and the full covariance before forming ratios."""
    if low not in edges or high not in edges:
        raise ValueError(f"Edges {low} and {high} must be shared")
    use = (edges[:-1] >= low) & (edges[1:] <= high)
    p = np.kron(np.eye(len(STATES)), np.kron(use.astype(float)[None, :], np.eye(4)))
    values = (p @ nominal.ravel()).reshape(len(STATES), 4)
    coeff_cov = coefficient_covariance(values, p @ cov @ p.T)
    return ratios(values), np.sqrt(np.diag(coeff_cov)).reshape(values.shape)


def write_csv(path, rows):
    with path.open("w", newline="") as stream:
        out = csv.DictWriter(stream, fieldnames=rows[0].keys())
        out.writeheader()
        out.writerows(rows)


def describe(directory, label, h5):
    edges, helicity, cov, edm, check = load_fit(directory, ncos=6, nphi=6)
    shape = helicity.shape
    values = ratios(helicity)
    layout = h5.create_group(label)
    layout["gen_pt_edges"] = edges
    layout["states"] = np.asarray(STATES, dtype="S")
    with h5py.File(directory / "barrel_response.hdf5") as f:
        response = f["response_per_pb"][:]
        nominal_pb = f["nominal_pb"][:].sum(axis=0)
        var = nominal_pb / (1000 * LUMINOSITY_FB) + f["sumw2_pb2"][:].sum(axis=0)
        # Rows of the design have different physical units and norms.
        # Unit-normalize each whitened row for a scale-independent rank test.
        design = response.reshape(helicity.size, -1) / np.sqrt(var)
        norms = np.linalg.norm(design, axis=1)
        if np.any(norms == 0):
            raise ValueError("A generator helicity direction has zero response")
        sv = np.linalg.svd(design / norms[:, None], compute_uv=False)
        rank = int((sv > sv[0] * np.finfo(float).eps * max(design.shape)).sum())
        accepted = np.einsum("sph,sphd->sp", helicity, response)
        np.testing.assert_allclose(accepted.sum(axis=1), f["nominal_pb"][:3].sum(axis=1))
        if np.any(accepted <= 0):
            raise ValueError("No selected signal in a generator bin")
        layout["acceptance"] = accepted / helicity[:, :, 0]
    closures = json.loads((directory / "masked_asimov.json").read_text())["tests"]
    diag = dict(rank=rank, nparams=int(helicity.size), ndetector=int(design.shape[1]),
                condition_normalized_design=float(sv[0] / sv[-1]), edm=edm,
                max_covariance_difference_in_correlation_units=float(check),
                acceptance_min=float(np.min(accepted / helicity[:, :, 0])),
                closure={k: {key: t[key] for key in ("ndof", "deviance", "edm", "max_abs_injection_pull")}
                         for k, t in closures.items()})
    for basis, reference, comps in (("helicity", helicity, ("UL", "H0", "H1", "H2")),
                                    ("coefficients", values, OBS)):
        group = layout.create_group(basis)
        group["values"] = reference
        group["components"] = np.asarray(comps, dtype="S")
        group["covariance"] = cov[basis]
        corr = correlation(cov[basis])
        group["correlation"] = corr
        diag[basis] = pt_correlations(corr, shape, edges, comps)

    err = np.sqrt(np.diag(cov["coefficients"])).reshape(shape)
    corr = layout["coefficients/correlation"][:]
    ids = np.arange(values.size).reshape(shape)
    rows = []
    for s, p, c in np.ndindex(shape):
        i = ids[s, p, c]
        peers = ids[s, :, c]
        others = peers[peers != i]
        rows.append(dict(layout=label, state=STATES[s], pt_low=edges[p], pt_high=edges[p + 1],
                         component=OBS[c], value=values[s, p, c], error=err[s, p, c],
                         relative_to_UL=err[s, p, 0] / values[s, p, 0] if c == 0 else "",
                         rho_UL=corr[i, ids[s, p, 0]], rho_previous=corr[i, peers[p - 1]] if p > 0 else "",
                         rho_next=corr[i, peers[p + 1]] if p + 1 < len(peers) else "",
                         max_abs_cross_pt_same_component=np.max(np.abs(corr[i, others]))))
    return rows, diag, (edges, helicity, cov["helicity"])


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("old", type=Path)
    parser.add_argument("new", type=Path)
    parser.add_argument("out", type=Path)
    args = parser.parse_args()
    args.out.mkdir(exist_ok=True, parents=True)
    diagnostics, predictions, bins = {}, {}, []
    with h5py.File(args.out / "expected_covariances.hdf5", "w") as f:
        f.attrs["order"] = "State, generator pT, component (fastest). Cross sections in pb per bin."
        for label, directory in (("old", args.old), ("new", args.new)):
            rows, diagnostics[label], predictions[label] = describe(directory, label, f)
            bins.extend(rows)
    common = []
    for low, high in ((20, 26), (26, np.inf), (20, np.inf)):
        aggregate = {label: projection(edges, low, high, h, cov)
                     for label, (edges, h, cov) in predictions.items()}
        (a, da), (b, db) = aggregate["old"], aggregate["new"]
        for s, c in np.ndindex(a.shape):
            common.append(dict(state=STATES[s], pt_low=low, pt_high=high, component=OBS[c],
                               old_value=a[s, c], new_value=b[s, c], old_error=da[s, c],
                               new_error=db[s, c], error_ratio=db[s, c] / da[s, c]))
    write_csv(args.out / "expected_bins.csv", bins)
    write_csv(args.out / "expected_common.csv", common)
    (args.out / "expected_fit_checks.json").write_text(json.dumps(diagnostics, indent=2, allow_nan=False) + "\n")


if __name__ == "__main__":
    main()
