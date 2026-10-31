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
        if code != STATUS["pass"]:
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
    }
    return result, audit


def evaluate_variations(backend, reference, base, points, active=None):
    """Replay full matched vectors, but vary FO only for scales/PDF/alphaS.

    Only active cells need a defined FO ratio. Empty/outside/below-support
    cells can have zero FO UL and are not divided. Signed fine-bin matched UL
    is allowed; positivity is checked after group aggregation.

    Backend protocol: bins (n,6), param_names, anchor, rapidity_factor,
    matched(point)->(n,), fixed_order(point)->(n,9). Shard assembly belongs
    to the backend; numerical construction is independently mock-testable.
    """
    if hasattr(backend, "iter_shards"):
        # Load one shard at a time and evaluate all variations while it is hot.
        # Keeping every compressed rule in memory is prohibitive on full grids.
        target = np.zeros(reference.values().shape + (len(points),))
        covered = np.zeros(reference.values().shape[:-1], dtype=bool)
        mapping = None
        for shard in backend.iter_shards():
            values, present, shard_mapping = evaluate_variations(
                shard, reference, base, points, active=active
            )
            if np.any(covered & present):
                raise ValueError("Duplicate cache cells across shards")
            if mapping is not None and mapping != shard_mapping:
                raise ValueError("Shard parameter points disagree")
            target[present] = values[present]
            covered |= present
            mapping = shard_mapping
            del shard
        if mapping is None:
            raise ValueError("No cache shards")
        return target, covered, mapping
    indices = grid_indices(backend.bins, reference)
    use = np.array(
        [True if active is None else bool(active[cell]) for cell in indices], dtype=bool
    )
    selected_indices = [cell for cell, keep in zip(indices, use) if keep]
    target = np.zeros(reference.values().shape + (len(points),))
    covered = np.zeros(reference.values().shape[:-1], dtype=bool)
    for index in indices:
        covered[index] = True
    mapping = []
    fo_central = np.array(backend.anchor, copy=True)
    fo_cache = {}
    for var, (label, changes) in enumerate(points.items()):
        point = np.array(base, copy=True)
        fo_point = fo_central.copy()
        for name, value in changes.items():
            if name not in backend.param_names:
                raise ValueError(f"Cache lacks required parameter {name}")
            pos = backend.param_names.index(name)
            point[pos] = value
        for pos, name in enumerate(backend.param_names):
            if name in ("alphas", "scale_kappa_R", "scale_kappa_F") or name.startswith(
                "pdf_eig"
            ):
                fo_point[pos] = point[pos]
        key = fo_point.tobytes()
        if key not in fo_cache:
            fo_cache[key] = backend.fixed_order(fo_point)
        values = matched_helicities(
            np.asarray(backend.matched(point))[use], np.asarray(fo_cache[key])[use]
        )
        values *= backend.rapidity_factor
        if values.shape != (len(selected_indices), 9):
            raise ValueError("Backend result does not match its bin list")
        for cell, value in zip(selected_indices, values):
            target[cell + (slice(None), var)] = value
        mapping.append(
            {
                "index": var,
                "label": label,
                "parameters": changes,
                "matched_point": point.tolist(),
                "fo_point": fo_point.tolist(),
            }
        )
    return target, covered, mapping
