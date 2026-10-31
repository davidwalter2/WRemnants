#!/usr/bin/env python3
"""Closure of an exported correction against its grouped angular reference.

This tests the angular distribution represented by nominal_gen's nine moments.
It cannot test the statistical higher angular modes of the original event set.
"""

import argparse
import json
import pickle

import lz4.frame
import numpy as np

from wremnants.production.theory_corrections import get_corr_name, load_corr_helpers


def closure(path, label, generator):
    with lz4.frame.open(path, "rb") as stream:
        file = pickle.load(stream)
    payload = file[label]
    h = payload[get_corr_name(generator)]
    audit = payload["grouped_cross_sections"]
    labels = audit["labels"]
    nvar = h.axes["vars"].size
    # Gauss-Legendre x periodic trapezoid integrates products of the angular
    # basis and dual moments exactly; no fit or Monte Carlo is involved.
    c, cw = np.polynomial.legendre.leggauss(8)
    phi = np.arange(16) * (2 * np.pi / 16)
    c, p = np.meshgrid(c, phi, indexing="ij")
    s = np.sqrt(1 - c * c)
    f = np.stack(
        [
            1 + c * c,
            0.5 * (1 - 3 * c * c),
            2 * s * c * np.cos(p),
            0.5 * s * s * np.cos(2 * p),
            s * np.cos(p),
            c,
            s * s * np.sin(2 * p),
            2 * s * c * np.sin(p),
            s * np.sin(p),
        ],
        -1,
    ).reshape(-1, 9)
    moments = f * [0, 20 / 3, 5, 20, 4, 4, 5, 5, 4] + [1, 2 / 3, 0, 0, 0, 0, 0, 0, 0]
    weights = (
        np.broadcast_to(cw[:, None], c.shape).ravel()
        * 2
        * np.pi
        / 16
        * 3
        / (16 * np.pi)
    )
    flat = h.values().reshape(-1, 9, 2, nvar)
    order = np.argsort(labels.ravel(), kind="stable")
    ids, starts = np.unique(labels.ravel()[order], return_index=True)
    ends = np.r_[starts[1:], labels.size]
    np.testing.assert_array_equal(ids, audit["group_ids"])
    max_abs = max_scaled = 0.0
    passed = 0
    identity = np.zeros((9, 2, nvar))
    identity[0] = 1.0
    for begin in range(0, len(ids), 128):
        end = min(begin + 128, len(ids))
        select = np.arange(begin, end)
        select = select[audit["reason"][select] == "pass"]
        if not len(select):
            continue
        coeff = flat[order[starts[select]]]
        d = audit["reference"][select]
        target = audit["target"][select]
        denominator = np.einsum("ah,ghv->gav", f, coeff[:, :, 0, :])
        if np.any(denominator <= 0):
            raise AssertionError("Nonpositive reference angular denominator")
        ratio = np.einsum("ah,ghv->gav", f, coeff[:, :, 1, :]) / denominator
        density = np.einsum("ah,gh->ga", f, d)
        closed = np.einsum("ga,gav,ah,a->ghv", density, ratio, moments, weights)
        delta = np.abs(closed - target)
        max_abs = max(max_abs, float(delta.max()))
        max_scaled = max(max_scaled, float((delta / target[:, :1, :]).max()))
        np.testing.assert_allclose(closed, target, atol=1e-10, rtol=2e-11)
        passed += len(select)
    fine_reference = payload["minnlo_ref_hist"].values().reshape(-1, 9)
    fine_target = payload["fine_target_cross_sections"].reshape(-1, 9, nvar)
    for i, reason in enumerate(audit["reason"]):
        cells = order[starts[i] : ends[i]]
        np.testing.assert_allclose(
            fine_reference[cells].sum(axis=0), audit["reference"][i], atol=0, rtol=0
        )
        np.testing.assert_allclose(
            fine_target[cells].sum(axis=0), audit["target"][i], atol=0, rtol=0
        )
        entries = flat[cells]
        expected = entries[0] if reason == "pass" else identity
        np.testing.assert_allclose(
            entries, np.broadcast_to(expected, entries.shape), atol=0, rtol=0
        )
    from pathlib import Path

    proc = "Ztautau_13TeVGen" if label == "Ztautau" else "Zmumu_13TeVGen"
    helper = load_corr_helpers([proc], [generator], base_dir=str(Path(path).parent))[
        proc
    ][generator]
    assert helper.correction_metadata["denominator_weight"] == "generator_nominal"
    return {
        "file": str(path),
        "label": label,
        "generator": generator,
        "variations": nvar,
        "passed_groups": passed,
        "max_absolute_error_pb": max_abs,
        "max_error_over_target_UL": max_scaled,
        "reason_counts": dict(
            zip(*[a.tolist() for a in np.unique(audit["reason"], return_counts=True)])
        ),
        "closure_scope": "grouped angular model; not raw-event closure",
    }


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("file")
    parser.add_argument("--label", choices=["Z", "Ztautau"], default="Z")
    parser.add_argument("--generator", required=True)
    parser.add_argument("--output-json")
    args = parser.parse_args()
    result = closure(args.file, args.label, args.generator)
    text = json.dumps(result, indent=2)
    print(text)
    if args.output_json:
        with open(args.output_json, "w") as stream:
            stream.write(text + "\n")
