"""Shared checks for the measured response inputs of the two masked fits."""

import warnings
from contextlib import contextmanager
from pathlib import Path
from tempfile import TemporaryDirectory

import numpy as np

# Certified 2016 post-VFP MuOnia luminosity, for legacy barrel responses only.
UPSILON_LUMINOSITY_FB = 16.806804487
RAW_DY_SCALES = {
    "DYscaleMuR0p5MuF0p5",
    "DYscaleMuR0p5MuF1",
    "DYscaleMuR1MuF0p5",
    "DYscaleMuR1MuF2",
    "DYscaleMuR2MuF1",
    "DYscaleMuR2MuF2",
}


def checked_array(label, values, shape):
    if values.shape != shape or not np.isfinite(values).all():
        raise ValueError(
            f"{label} must be finite with shape {shape}, got {values.shape}"
        )
    return values


def check_templates(data, processes, nominal, sumw2, ul, response, nstates):
    n = len(data)
    checked_array("data", data, (n,))
    if not n or np.any(data < 0):
        raise ValueError("Expected non-negative measured counts")
    for key, array in (("nominal_pb", nominal), ("sumw2_pb2", sumw2)):
        checked_array(key, array, (len(processes), n))
    if np.any(sumw2 < 0):
        raise ValueError("Negative MC variance")
    if not np.all(np.isfinite(ul) & (ul > 0)):
        raise ValueError("The reference UL cross sections must be positive and finite")
    if nstates > 1 and ul.shape[0] != nstates:
        raise ValueError("Reference state count does not match unfolded states")
    checked_array("response_per_pb", response, (*ul.shape, 4, n))


def detector_variations(src, processes, renames, *, omitted_scales=None):
    """Yield absolute response shifts in pb, retaining the supplied nuisance order."""
    for proc, variations in src.get("detector_systematics_pb", {}).items():
        if proc not in processes:
            raise ValueError(f"Variation for unknown process {proc}")
        raw = set(variations)
        if omitted_scales is not None and proc == "DY2to10" and RAW_DY_SCALES <= raw:
            # The December J/psi model has no prescription for the raw scale grid.
            # Record this assumption, and never silently drop an incomplete set.
            warnings.warn(
                "Six raw DY scale shifts are excluded from the J/psi nuisance model",
                stacklevel=2,
            )
            omitted_scales.extend(sorted(RAW_DY_SCALES))
            raw -= RAW_DY_SCALES
        used = set()
        for up in sorted(n for n in raw if n.endswith("Up")):
            name = up[:-2]
            key = renames.get(name, name)
            if not name or key in used or key == "lumi":
                raise ValueError(f"Ambiguous detector systematic {proc}/{name}")
            used.add(key)
            plus = checked_array(f"{proc}/{up}", variations[up][:], src["data"].shape)
            down = name + "Down"
            if down in raw:
                raw.remove(down)
                minus = checked_array(
                    f"{proc}/{down}", variations[down][:], src["data"].shape
                )
            elif name.startswith("DYpdfNNPDF31_"):
                minus = -plus
            else:
                raise ValueError(f"{proc}/{name} needs both endpoints")
            raw.remove(up)
            yield proc, name, key, plus, minus
        if raw:
            raise ValueError(f"Unused {proc} variations: {sorted(raw)}")


@contextmanager
def staged_output(path):
    """Keep existing outputs intact if construction or validation fails."""
    with TemporaryDirectory(dir=path.parent) as directory:
        temporary = Path(directory) / path.name
        yield temporary
        temporary.replace(path)


def validate_edges(label, edges, *, open_pt=False):
    if (
        edges.ndim != 1
        or len(edges) < 2
        or not np.all(np.diff(edges) > 0)
        or not np.isfinite(edges[:-1]).all()
        or not (np.isfinite(edges[-1]) or (open_pt and np.isposinf(edges[-1])))
    ):
        raise ValueError(f"Invalid {label} edges {edges}")


def spin_diagnostics(values):
    """Count nonphysical central values without clipping fitted parameters."""
    minima = []
    for hul, h0, h1, h2 in values.reshape(-1, 4):
        if hul <= 0:
            continue
        a0, a1, a2 = h0 / hul, h1 / hul, h2 / hul
        diag = 0.5 * (1 - 0.5 * a0)
        off = a1 / (2 * np.sqrt(2))
        rho = [[diag, off, a2 / 4], [off, a0 / 2, -off], [a2 / 4, -off, diag]]
        minima.append(np.linalg.eigvalsh(rho)[0])
    return dict(
        nonpositive_ul=values[..., 0].size - len(minima),
        negative_eigenvalues=sum(int(x < 0) for x in minima),
        minimum_eigenvalue=float(min(minima)) if minima else None,
    )
