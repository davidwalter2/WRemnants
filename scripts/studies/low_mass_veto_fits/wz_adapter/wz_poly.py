"""JAX plugin for the three shared SS/OS AxisExpPolyModel terms of the 261214 W+Z fit.

These local background terms have no Verus verification. The fitter, its
derivatives, and all other model terms come from the unmodified JAX checkout.
The allowed forms are intentionally limited to the benchmark.
"""
from itertools import product

import jax.numpy as jnp
import numpy as np
from rabbit_jax.param_models import JaxParamModel


GROUP = "eta:abs:0:1.2:2.4"
SPECS = (
    ("ss_failIso,ch1", "Fake@failIso", "pt,recoUT_quantile", "eta", "1,2:2", "none"),
    ("ss_failHLT,ch2", "Fake@failHLT", "pt,recoUT_quantile", "eta", "3,4", *([GROUP] * 5), "none"),
    ("ss_failID,ch3", "Fake@failID", "pt", "eta", "1", "none"),
)


def _scaled(axis, ref):
    lo, hi = ref.edges[[0, -1]]
    t = 2.0 * (np.asarray(axis.centers, dtype=np.float64) - lo) / (hi - lo) - 1.0
    if np.max(np.abs(t)) > 1.000002:
        raise ValueError(f"{axis.name} is outside the SS range")
    return t


def _basis(axis, ref, degree):
    """Gram-Schmidt over SS bin centres, evaluated on either SS or OS centres."""
    x = _scaled(ref, ref)
    basis = []
    coeffs = []
    for k in range(1, degree + 1):
        v = x**k
        c = np.zeros(degree + 1)
        c[k] = 1.0
        c[0] = -v.mean()
        v = v + c[0]
        for u, cu in zip(basis, coeffs):
            proj = float(v @ u) / float(u @ u)
            v = v - proj * u
            c = c - proj * cu
        norm = np.sqrt(np.mean(v * v))
        if norm < 1e-12:
            raise ValueError(f"Degenerate order {k} for {axis.name}")
        basis.append(v / norm)
        coeffs.append(c / norm)
    if axis.size != ref.size or not np.allclose(axis.edges, ref.edges, rtol=1e-6, atol=1e-9):
        t = _scaled(axis, ref)
        basis = [np.polyval(c[::-1], t) for c in coeffs]
    return [np.ones(axis.size), *basis]


def _bin(centers, edges):
    if np.min(centers) < edges[0] - 1e-6 or np.max(centers) > edges[-1] + 1e-6:
        raise ValueError("eta outside reference range")
    idx = np.searchsorted(edges, centers, side="right") - 1
    return np.clip(idx, 0, len(edges) - 2).astype(np.int32)


class WZPoly(JaxParamModel):
    def __init__(self, indata, *spec, allowNegativeParam=False):
        super().__init__(indata)
        if spec not in SPECS:
            raise ValueError(f"Unsupported W/Z model arguments {spec!r}")
        pair, process, shape, _, order, *grouping = spec
        ss, os = pair.split(",")
        proc, tag = process.split("@")
        self.proc_idx, = np.flatnonzero(indata.procs == proc.encode())
        ref = indata.channel_info[ss]["axes"]
        degrees, _, cap = order.partition(":")
        orders = list(map(int, degrees.split(",")))
        terms = [
            ks for ks in product(*(range(k + 1) for k in orders))
            if any(ks) and (not cap or sum(ks) <= int(cap))
        ]
        terms.sort(key=lambda ks: (sum(ks), ks))
        # The first coefficient is the log-amplitude in each SS eta bin.
        names = [f"lnAmpl_{proc}_{tag}_eta{i}" for i in range(ref[0].size)]
        for m, ks in enumerate(terms):
            prefix = "poly" + "x".join(map(str, ks)) + f"_{proc}_{tag}_"
            if m < len(grouping) - 1:
                names.extend([prefix + "abseta0", prefix + "abseta1"])
            else:
                names.append(prefix + "global")
        self.params = np.asarray(names, dtype="S")
        self.npou = len(names)
        self.is_linear = False
        self.allowNegativeParam = True
        self.xparamdefault = jnp.zeros(self.npou, dtype=indata.dtype)
        self.plans = {}
        for channel in (ss, os):
            info = indata.channel_info[channel]
            axes = info["axes"]
            labels = [a.name for a in axes]
            expected = ["eta", *shape.split(",")]
            if labels not in (expected, expected + ["charge"]) or info.get("flow", False):
                raise ValueError(f"Unsupported axes in {channel} {labels}")
            eta = np.asarray(axes[0].centers, dtype=np.float64)
            gather = [_bin(eta, ref[0].edges)]
            pos = ref[0].size
            for m in range(len(terms)):
                if m < len(grouping) - 1:
                    gather.append(pos + _bin(np.abs(eta), [0.0, 1.2, 2.4]))
                    pos += 2
                else:
                    gather.append(np.full(eta.size, pos, dtype=np.int32))
                    pos += 1
            basis = [_basis(axes[i], ref[i], d) for i, d in enumerate(orders, start=1)]
            # Rows are the intercept and the polynomial terms. Columns index
            # shape bins in storage order, excluding the optional charge axis.
            rows = []
            for ks in [(0,) * len(orders), *terms]:
                row = basis[0][ks[0]]
                if len(ks) == 2:
                    row = np.outer(row, basis[1][ks[1]]).ravel()
                rows.append(row)
            self.plans[channel] = (
                jnp.asarray(np.stack(gather, axis=1)),
                jnp.asarray(np.stack(rows), dtype=indata.dtype),
                axes[-1].size if labels[-1] == "charge" else 1,
            )

    def compute(self, param, full=False):
        param = jnp.asarray(param, dtype=self.indata.dtype)
        blocks = []
        for channel, info in self.indata.channel_info.items():
            if info["masked"] and not full:
                continue
            if channel in self.plans:
                gather, basis, charges = self.plans[channel]
                value = jnp.exp(param[gather] @ basis).reshape(-1)
                if charges > 1:
                    value = jnp.repeat(value, charges)
            else:
                size = int(np.prod([a.size for a in info["axes"]]))
                value = jnp.ones(size, dtype=param.dtype)
            blocks.append(value)
        scale = jnp.concatenate(blocks)
        return jnp.where(jnp.arange(self.indata.nproc) == self.proc_idx, scale[:, None], 1.0)
