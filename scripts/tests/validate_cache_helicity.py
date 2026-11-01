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


def check_native_numerator(payload, histogram, bundles, threads):
    """Independently replay the public, already-folded hcp1 output.

    This does not reuse the converter adapter, its raw-Y factor, or its grid
    mapper. It checks every exported fine-grid helicity and variation.
    """
    from pathlib import Path

    import helicity_cache

    if not 1 <= threads <= 64:
        raise ValueError("native threads must be 1..64")
    fine = payload["fine_target_cross_sections"]
    seen = np.zeros(fine.shape[:4], dtype=bool)
    matched = np.zeros(fine.shape[:4] + (fine.shape[-1],))
    ratios = np.full(fine.shape, np.nan)
    lp_values = np.full(fine.shape, np.nan)
    lp_mode = None
    for bundle in bundles:
        manifest = json.loads((Path(bundle) / "manifest.json").read_text())
        endpoint = manifest["format"] == "scetlib-helicity-matched-only-v1"
        lp = manifest["format"] == "scetlib-helicity-bundle-v2"
        if lp_mode is not None and lp_mode != lp:
            raise ValueError("Cannot mix v1 and v2 native validation")
        lp_mode = lp
        loader = (
            helicity_cache.MatchedEndpointCache
            if endpoint
            else helicity_cache.HelicityCache
        )
        cache = loader(bundle, threads=threads)
        cells = []
        for row in cache.bins:
            cell = tuple(
                histogram.axes[i].index((row[2 * i] + row[2 * i + 1]) / 2)
                for i in range(3)
            ) + (0,)
            if seen[cell]:
                raise AssertionError("Duplicate native cache bin")
            seen[cell] = True
            cells.append(cell)
        for variation in payload["variation_points"]:
            with np.errstate(divide="ignore", invalid="ignore"):
                result = cache.evaluate(
                    np.array(variation["matched_point"]), folded=True
                )
                if not endpoint and not lp:
                    fo = cache.evaluate(np.array(variation["fo_point"]), folded=True)[
                        "value"
                    ][:, 1:]
                    ai = fo / fo[:, :1]
            for i, cell in enumerate(cells):
                matched[cell + (variation["index"],)] = (
                    result["value"][i] if endpoint else result["value"][i, 0]
                )
                if lp:
                    lp_values[cell + (slice(None), variation["index"])] = result[
                        "value"
                    ][i]
                elif not endpoint:
                    ratios[cell + (slice(None), variation["index"])] = ai[i]
        del cache
    use = payload["target_evaluated"]
    if not lp_mode and np.array_equal(histogram.axes[2].edges[:3], [0, 0.5, 1]):
        for row in np.argwhere(use):
            if row[2] == 0:
                donor = row.copy()
                donor[2] = 1
                if not seen[tuple(donor)]:
                    raise AssertionError("Missing independent FO donor")
                ratios[tuple(row)] = ratios[tuple(donor)]
    expected = lp_values[use] if lp_mode else matched[use][:, None, :] * ratios[use]
    actual = fine[use]
    np.testing.assert_allclose(actual, expected, rtol=5e-12, atol=1e-12)
    maximum = (
        float(
            np.max(
                np.abs(actual - expected)
                / np.maximum(np.abs(expected[:, :1, :]), np.finfo(float).tiny)
            )
        )
        if len(expected)
        else 0.0
    )
    np.testing.assert_array_equal(seen, payload["grouped_cross_sections"]["covered"])
    return {"bins": int(seen.sum()), "max_error_over_target_UL": maximum}


def cpp_closure(path, label, generator):
    """Reweight the grouped angular reference with the actual C++ helper.

    Both angular factors and dual moments come from WRemnants C++, independently
    of the numpy angular-basis calculation in closure().
    """
    from pathlib import Path

    import ROOT

    with lz4.frame.open(path, "rb") as stream:
        payload = pickle.load(stream)[label]
    histogram = payload[get_corr_name(generator)]
    audit = payload["grouped_cross_sections"]
    selected = np.flatnonzero(audit["reason"] == "pass")
    if not len(selected):
        raise AssertionError("No supported groups for C++ closure")
    ids, first = np.unique(audit["labels"], return_index=True)
    np.testing.assert_array_equal(ids, audit["group_ids"])
    empty = audit.get("kinematically_empty", np.zeros_like(audit["labels"], dtype=bool))
    first = np.array(
        [
            (
                np.flatnonzero((audit["labels"] == group) & ~empty)[0]
                if audit["reason"][i] == "pass"
                else first[i]
            )
            for i, group in enumerate(ids)
        ]
    )
    cells = np.unravel_index(first[selected], audit["labels"].shape)
    c, cw = np.polynomial.legendre.leggauss(8)
    c, p = np.meshgrid(c, np.arange(16) * (2 * np.pi / 16), indexing="ij")
    quadrature = (
        np.broadcast_to(cw[:, None], c.shape).ravel()
        * (2 * np.pi / 16)
        * (3 / (16 * np.pi))
    )
    count = len(selected)
    columns = {
        name: np.repeat(histogram.axes[i].centers[cells[i]], c.size).astype(float)
        for i, name in enumerate(["ctc_mass", "ctc_y", "ctc_pt"])
    }
    columns["ctc_charge"] = np.zeros(count * c.size, dtype=np.int32)
    for name, values in [
        ("ctc_s", np.sqrt(1 - c * c)),
        ("ctc_c", c),
        ("ctc_sp", np.sin(p)),
        ("ctc_cp", np.cos(p)),
    ]:
        columns[name] = np.tile(values.ravel(), count)
    columns["ctc_quadrature"] = np.tile(quadrature, count)
    for h in range(9):
        columns[f"ctc_d{h}"] = np.repeat(audit["reference"][selected, h], c.size)
    proc = "Ztautau_13TeVGen" if label == "Ztautau" else "Zmumu_13TeVGen"
    helper = load_corr_helpers([proc], [generator], base_dir=str(Path(path).parent))[
        proc
    ][generator]
    ROOT.DisableImplicitMT()  # preserve the explicit group/angle row order
    df = ROOT.RDF.FromNumpy(columns)
    df = df.Define("ctc_cs", "wrem::CSVars{ctc_s, ctc_c, ctc_sp, ctc_cp}")
    density = " + ".join(f"ctc_d{i}*a({i})" for i in range(9))
    df = df.Define(
        "ctc_reference_weight",
        "auto a=wrem::csAngularFactors(ctc_cs); return ("
        + density
        + ")*ctc_quadrature;",
    )
    df = df.Define(
        "ctc_tensor",
        helper,
        ["ctc_mass", "ctc_y", "ctc_pt", "ctc_charge", "ctc_cs", "ctc_reference_weight"],
    )
    nvar = histogram.axes["vars"].size
    df = df.Define(
        "ctc_moments",
        f"auto m=wrem::csAngularMoments(ctc_cs); ROOT::VecOps::RVec<double> out(9*{nvar}); "
        f"for (int h=0; h<9; ++h) for (int v=0; v<{nvar}; ++v) out[h*{nvar}+v]=ctc_tensor(v)*m(h); return out;",
    )
    values = np.stack(df.AsNumpy(["ctc_moments"])["ctc_moments"])
    closed = values.reshape(count, c.size, 9, nvar).sum(axis=1)
    expected = audit["target"][selected]
    np.testing.assert_allclose(closed, expected, atol=1e-10, rtol=2e-11)
    delta = np.abs(closed - expected)
    return {
        "file": str(path),
        "groups": count,
        "variations": nvar,
        "max_absolute_error_pb": float(delta.max()),
        "max_error_over_abs_target_UL": float(
            (delta / np.maximum(np.abs(expected[:, :1, :]), np.finfo(float).tiny)).max()
        ),
    }


def closure(path, label, generator, native_bundles=None, native_threads=2):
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
        empty = audit.get(
            "kinematically_empty", np.zeros_like(labels, dtype=bool)
        ).ravel()
        selected_cells = [
            next(i for i in order[starts[g] : ends[g]] if not empty[i]) for g in select
        ]
        coeff = flat[selected_cells]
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
        max_scaled = max(
            max_scaled,
            float(
                (
                    delta / np.maximum(np.abs(target[:, :1, :]), np.finfo(float).tiny)
                ).max()
            ),
        )
        np.testing.assert_allclose(closed, target, atol=1e-10, rtol=2e-11)
        passed += len(select)
    fine_reference = payload["minnlo_ref_hist"].values().reshape(-1, 9)
    fine_target = payload["fine_target_cross_sections"].reshape(-1, 9, nvar)
    for i, reason in enumerate(audit["reason"]):
        cells = order[starts[i] : ends[i]]
        empty = audit.get(
            "kinematically_empty", np.zeros_like(labels, dtype=bool)
        ).ravel()
        masked = cells[empty[cells]]
        np.testing.assert_array_equal(
            flat[masked], np.broadcast_to(identity, flat[masked].shape)
        )
        cells = cells[~empty[cells]]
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
    native = (
        check_native_numerator(payload, h, native_bundles, native_threads)
        if native_bundles
        else None
    )
    return {
        "native_numerator_check": native,
        "nonpositive_target_ul_groups": {
            str(label): int(count)
            for label, count in zip(
                h.axes["vars"], audit["nonpositive_target_ul"].sum(axis=0)
            )
            if count
        },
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
    parser.add_argument(
        "--native-bundles",
        nargs="+",
        help="Independently verify all fine numerators against these hcp1 shards.",
    )
    parser.add_argument("--native-threads", type=int, default=2)
    parser.add_argument(
        "--cpp-closure",
        action="store_true",
        help="Also integrate weights from the actual C++ helper and moments.",
    )
    args = parser.parse_args()
    result = closure(
        args.file, args.label, args.generator, args.native_bundles, args.native_threads
    )
    if args.cpp_closure:
        result["cpp_closure"] = cpp_closure(args.file, args.label, args.generator)
    text = json.dumps(result, indent=2)
    print(text)
    if args.output_json:
        with open(args.output_json, "w") as stream:
            stream.write(text + "\n")
