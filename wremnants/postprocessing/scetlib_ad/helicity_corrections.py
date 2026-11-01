"""Integrated helicity cross sections -> grouped WRemnants lookup tensors.

The backend supplies bin integrals in pb in the WRemnants negative-lepton,
absY-folded Collins--Soper convention. No coefficient sign conversion is made.
"""

import hashlib
import json

import hist
import numpy as np

AXES = ("massVgen", "absYVgen", "ptVgen", "chargeVgen")
STATUS = {"pass": 0, "empty": 1, "outside": 2, "fail": 3}
WEIGHT_METADATA = {"schema_version": 1, "denominator_weight": "generator_nominal"}


def kinematic_empty_mask(reference, ecm=13000.0):
    """No recoil phase space anywhere in the cell, using its lower edges."""
    q = np.asarray(reference.axes["massVgen"].edges[:-1])[:, None, None, None]
    y = np.asarray(reference.axes["absYVgen"].edges[:-1])[None, :, None, None]
    pt = np.asarray(reference.axes["ptVgen"].edges[:-1])[None, None, :, None]
    return np.broadcast_to(
        (q >= 10) & (ecm**2 + q**2 - 2 * ecm * np.hypot(q, pt) * np.cosh(y) < 0),
        reference.values().shape[:-1],
    ).copy()


def first_bin_proxy_metadata(reference, covered, active):
    """Explicit fine-cell donor map; the matched UL always stays in its own bin."""
    edges = np.asarray(reference.axes["ptVgen"].edges)
    pairs = []
    if len(edges) >= 3 and np.array_equal(edges[:3], [0, 0.5, 1]):
        for cell in np.argwhere(covered & active):
            if cell[2] == 0:
                donor = cell.copy()
                donor[2] = 1
                pairs.append(dict(target=cell.tolist(), donor=donor.tolist()))
    return dict(
        prescription="Ai_FO[0,0.5]=Ai_FO[0.5,1] at the same mass and absY",
        all_variations=True,
        matched_UL="own first-bin integral",
        cells=pairs,
    )


def sha256(path):
    with open(path, "rb") as stream:
        return hashlib.file_digest(stream, "sha256").hexdigest()


def canonical_reference(reference):
    names = reference.axes.name
    if set(names) != set(AXES + ("helicity",)) or len(names) != 5:
        raise ValueError(f"Unexpected reference axes: {names}")
    if list(reference.axes["helicity"]) != list(range(-1, 8)):
        raise ValueError("Reference helicity must be -1,0,...,7")
    if reference.axes["chargeVgen"].size != 1:
        raise ValueError("Only neutral DY with one charge bin is supported")
    axes = [reference.axes[n] for n in AXES + ("helicity",)]
    out = hist.Hist(*axes, storage=hist.storage.Double())
    out.values()[...] = np.transpose(
        reference.values(), [names.index(n) for n in AXES + ("helicity",)]
    )
    if not np.isfinite(out.values()).all():
        raise ValueError("Nonfinite reference")
    return out


def read_groups(path, reference, *, reference_path, process):
    """Validate the v2 map against this exact reference, including provenance."""
    with np.load(path, allow_pickle=False) as data:
        meta = json.loads(str(data["meta"]))
        if meta.get("schema_version") != 2 or meta.get("status_codes") != STATUS:
            raise ValueError("Expected group-map schema v2 and known status codes")
        expected = {
            "minnlo_hist": "nominal_gen",
            "minnlo_procs": [process],
            "eras": ["13TeVGen"],
            "combine_with_tau": False,
            "minnlo_file_sha256": sha256(reference_path),
        }
        for key, value in expected.items():
            if meta.get(key) != value:
                raise ValueError(f"Group-map provenance mismatch: {key}")
        names = tuple(str(n) for n in data["axes"])
        if set(names) != set(AXES) or len(names) != 4:
            raise ValueError(f"Unexpected group-map axes: {names}")
        for name in AXES:
            if not np.array_equal(data[f"edges_{name}"], reference.axes[name].edges):
                raise ValueError(f"Group-map edges differ for {name}")
        perm = [names.index(n) for n in AXES]
        labels = data["labels"].transpose(perm)
        status = data["status"].transpose(perm)
        if int(data["nfail"]) or meta.get("nfail"):
            raise ValueError("Group map reports failing groups")
    validate_groups(labels, status, reference.values().shape[:-1])
    return labels, status, meta


def validate_groups(labels, status, shape):
    if labels.shape != shape or status.shape != shape:
        raise ValueError("Group-map shape differs from reference")
    if labels.dtype.kind not in "iu" or np.any(labels < 0):
        raise ValueError("Group labels must be nonnegative integers")
    if (
        status.dtype.kind not in "iu"
        or not np.isin(status, list(STATUS.values())).all()
    ):
        raise ValueError("Unknown group status")
    if np.any(status == STATUS["fail"]):
        raise ValueError("Refusing status fail")
    order = np.argsort(labels.ravel(), kind="stable")
    lab, stat = labels.ravel()[order], status.ravel()[order]
    if np.any((lab[1:] == lab[:-1]) & (stat[1:] != stat[:-1])):
        raise ValueError("Mixed status in group")


def matched_helicities(matched_ul, fo):
    """Construct sigma_i = matched_UL * (FO_i / FO_UL), per bin/variation."""
    matched_ul, fo = np.asarray(matched_ul), np.asarray(fo)
    if fo.shape != matched_ul.shape + (9,):
        raise ValueError("Expected FO shape matched_UL.shape + (9,)")
    if not np.isfinite(fo).all() or not np.isfinite(matched_ul).all():
        raise ValueError("Nonfinite cache evaluation")
    if np.any(fo[..., 0] == 0):
        raise ValueError("Zero FO cache sigma_UL")
    return matched_ul[..., None] * fo / fo[..., :1]


def grid_indices(bins, reference):
    """Match exact integrated cells by edges, never by order or reshape.

    Shards may arrive in any order. Each row must be one reference cell;
    overlapping/duplicate cells and partial cells are rejected.
    """
    bins = np.asarray(bins, dtype=float)
    if bins.ndim != 2 or bins.shape[1] != 6 or not np.isfinite(bins).all():
        raise ValueError("Expected finite (n,6) Qlo,Qhi,absYlo,absYhi,qTlo,qThi bins")
    indices = []
    for row in bins:
        dest = []
        for pos, name in enumerate(AXES[:3]):
            edges = np.asarray(reference.axes[name].edges)
            lo, hi = row[2 * pos : 2 * pos + 2]
            hits = np.flatnonzero((edges[:-1] == lo) & (edges[1:] == hi))
            if len(hits) != 1:
                raise ValueError(
                    f"Cache cell [{lo}, {hi}] is not one reference {name} bin"
                )
            dest.append(int(hits[0]))
        indices.append(tuple(dest) + (0,))
    if len(set(indices)) != len(indices):
        raise ValueError("Duplicate cache cells across shards")
    return indices


def grouped_tensor(
    reference,
    target,
    labels,
    status,
    variations,
    *,
    min_mass=10.0,
    covered=None,
    allow_partial=False,
):
    """Sum cross sections, scatter common-UL-scaled tensors, retain group sums.

    allow_partial is for tiny-cache validation only: a partly covered group is
    always refused; wholly absent groups get explicit identity and are recorded.
    """
    reference = canonical_reference(reference)
    den = reference.values()
    shape = den.shape[:-1]
    validate_groups(labels, status, shape)
    target = np.asarray(target, dtype=float)
    if target.shape != den.shape + (len(variations),) or not np.isfinite(target).all():
        raise ValueError("Target shape/nonfinite values")
    if len(set(variations)) != len(variations) or not variations:
        raise ValueError("Variation labels must be nonempty and unique")
    if covered is None:
        covered = np.ones(shape, dtype=bool)
    if covered.shape != shape:
        raise ValueError("Coverage shape differs")
    edges = np.asarray(reference.axes["massVgen"].edges)
    if np.any((edges[:-1] < min_mass) & (edges[1:] > min_mass)):
        raise ValueError("Support boundary straddles a mass bin")
    supported = np.broadcast_to((edges[:-1] >= min_mass)[:, None, None, None], shape)
    empty = kinematic_empty_mask(reference)
    result = hist.Hist(
        *reference.axes,
        hist.axis.Boolean(name="corr"),
        hist.axis.StrCategory(variations, name="vars", overflow=False),
    )
    result.values(flow=True)[...] = 0.0
    result.values(flow=True)[..., 0, :, :] = 1.0
    rows, ds, ns, reasons, nonpositive = [], [], [], [], []
    ids, inverse, counts = np.unique(labels, return_inverse=True, return_counts=True)
    order = np.argsort(inverse.ravel(), kind="stable")
    members = np.split(order, np.cumsum(counts)[:-1])
    flat_den = den.reshape(-1, 9)
    flat_target = target.reshape(-1, 9, len(variations))
    # values() is a strided physical-bin view when axes have flow. Work on a
    # contiguous buffer, then assign it back once, so reshape cannot lose writes.
    physical = result.values().copy().reshape(-1, 9, 2, len(variations))
    for group, mask in zip(ids, members):
        coordinates = np.unravel_index(mask, shape)
        if np.unique(coordinates[1]).size != 1 or np.unique(coordinates[3]).size != 1:
            raise ValueError(f"Group {group} mixes rapidity or charge bins")
        code = int(status.ravel()[mask][0])
        reason = "pass"
        # Mask before sums and coverage: empty cells remain identity even when
        # their statistical group also contains supported nonempty cells.
        mask = mask[~empty.ravel()[mask]]
        if not len(mask):
            reason = "kinematically_empty"
        elif code != STATUS["pass"]:
            reason = next(k for k, v in STATUS.items() if v == code)
        elif not supported.ravel()[mask].any():
            reason = "below_support"
        elif not supported.ravel()[mask].all():
            raise ValueError(f"Group {group} crosses mass support")
        elif not covered.ravel()[mask].all():
            if covered.ravel()[mask].any() or not allow_partial:
                raise ValueError(f"Incomplete cache coverage for group {group}")
            reason = "missing_cache_validation_only"
        d = flat_den[mask].sum(axis=0)
        n = flat_target[mask].sum(axis=0)
        if reason == "pass":
            if not np.isfinite(d).all() or d[0] <= 0:
                raise ValueError(f"Nonpositive/nonfinite reference UL in group {group}")
            if n[0, 0] <= 0:
                raise ValueError(f"Nonpositive central target UL in group {group}")
            physical[mask, :, 0, :] = (d / d[0])[:, None]
            physical[mask, :, 1, :] = n / d[0]
        rows.append(group)
        ds.append(d)
        ns.append(n)
        reasons.append(reason)
        nonpositive.append(
            (n[0] <= 0) if reason == "pass" else np.zeros(len(variations), dtype=bool)
        )
    result.values()[...] = physical.reshape(result.values().shape)
    audit = {
        "group_ids": np.array(rows),
        "reference": np.array(ds),
        "target": np.array(ns),
        "reason": np.array(reasons),
        "labels": labels,
        "status": status,
        "covered": covered,
        "nonpositive_target_ul": np.array(nonpositive),
        "kinematically_empty": empty,
    }
    return result, audit


def evaluate_variations(backend, reference, base, points, active=None):
    """Stream native shards, then form ratios with explicit first-bin donors.

    Retain only small evaluated arrays across shards. Native rule objects are
    released before loading the next shard. Donors may arrive in either order.
    No first-bin matched UL is borrowed or inferred from its neighbor.
    """
    shape = reference.values().shape[:-1]
    matched = np.zeros(shape + (len(points),))
    fo = np.zeros(shape + (9, len(points)))
    lp = bool(getattr(backend, "lp_matched", False))
    covered = np.zeros(shape, dtype=bool)
    active = (
        np.ones(shape, dtype=bool) if active is None else np.array(active, copy=True)
    )
    active &= ~kinematic_empty_mask(reference)
    mapping = None
    shards = (
        backend.iter_shards() if hasattr(backend, "iter_shards") else iter([backend])
    )
    for shard in shards:
        indices = grid_indices(shard.bins, reference)
        if any(covered[cell] for cell in indices):
            raise ValueError("Duplicate cache cells across shards")
        shard_mapping = []
        fo_cache = {}
        for var, (label, changes) in enumerate(points.items()):
            point = np.array(base, copy=True)
            fo_point = np.array(shard.anchor, copy=True)
            for name, value in changes.items():
                if name not in shard.param_names:
                    raise ValueError(f"Cache lacks required parameter {name}")
                point[shard.param_names.index(name)] = value
            for pos, name in enumerate(shard.param_names):
                if name in (
                    "alphas",
                    "scale_kappa_R",
                    "scale_kappa_F",
                ) or name.startswith("pdf_eig"):
                    fo_point[pos] = point[pos]
            if lp:
                # v2 supplies the physical numerator at the complete point.
                # sigma4 follows NP/TNP/profile changes together with UL.
                f = np.asarray(shard.helicities(point))
                m = f[:, 0]
            else:
                key = fo_point.tobytes()
                if key not in fo_cache:
                    fo_cache[key] = np.asarray(shard.fixed_order(fo_point))
                m = np.asarray(shard.matched(point))
                f = fo_cache[key]
            if m.shape != (len(indices),) or f.shape != (len(indices), 9):
                raise ValueError("Backend result does not match its bin list")
            for i, cell in enumerate(indices):
                matched[cell + (var,)] = m[i] * shard.rapidity_factor
                fo[cell + (slice(None), var)] = f[i] * (
                    shard.rapidity_factor if lp else 1.0
                )
            shard_mapping.append(
                dict(
                    index=var,
                    label=label,
                    parameters=changes,
                    matched_point=point.tolist(),
                    fo_point=fo_point.tolist(),
                )
            )
        if mapping is not None and mapping != shard_mapping:
            raise ValueError("Shard parameter points disagree")
        mapping = shard_mapping
        for cell in indices:
            covered[cell] = True
        del shard
    if mapping is None:
        raise ValueError("No cache shards")
    proxy = (
        first_bin_proxy_metadata(reference, covered, active)
        if not lp
        else {"cells": []}
    )
    for pair in proxy["cells"]:
        cell, donor = tuple(pair["target"]), tuple(pair["donor"])
        if not covered[donor]:
            raise ValueError(f"First-bin FO proxy requires covered donor {donor}")
        fo[cell] = fo[donor]
    use = active & covered
    target = np.zeros(reference.values().shape + (len(points),))
    # matched_helicities expects helicity last, while output keeps vars last.
    if lp:
        if not np.isfinite(fo[use]).all():
            raise ValueError("Non-finite v2 numerator")
        target[use] = fo[use]
    else:
        values = matched_helicities(matched[use], np.moveaxis(fo[use], -1, -2))
        target[use] = np.moveaxis(values, -1, -2)
    return target, covered, mapping
