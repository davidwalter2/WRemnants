"""Finite resolution weights from an unsmeared conditional muon-response density.

Write x for the signed raw curvature ratio (q/p)_reco/(q/p)_gen and y for the
ratio after smearing. At fixed generator and angular coordinates, WRemnants
draws y = x (1 + sqrt(V(x)) eps), eps ~ N(0, 1). Its conditional density is

    p_V(y) = f(y) 1[V(y) <= 0]
             + integral_{V(x)>0} f(x) Normal(y; x, x² V(x)) dx .

The first term is the contribution from tracks left unchanged. Both terms
are needed when the MC is already broader than data in part of the phase
space. Changing the variance changes the numerator of p_var(y)/p_nom(y).
This construction accepts narrower as well as broader varied resolutions.

This is a batched NumPy reference for validating event weights. Use a raw
response density trained before momentum smearing. Angular residuals, if
included in its joint density, stay fixed throughout the integral. A density
conditioned on cuts in the *smeared* momentum would not implement this model.
"""

from functools import lru_cache

import numpy as np


@lru_cache(maxsize=8)
def _legendre(order):
    if not isinstance(order, (int, np.integer)) or order < 2:
        raise ValueError("order must be an integer >= 2 per integration interval")
    return np.polynomial.legendre.leggauss(order)


@lru_cache(maxsize=16384)
def _zero_curvatures(data, mc, varied, scale):
    """Positive 1/pT values where the varied extra variance changes sign."""
    # In u=1/pT², u V = A*u + C + sum_d B_d*u/(1+d*u).
    # The zero crossings depend only on the eta bin and calibration tables.
    # Split the integral at them because the identity kernel has a sharp edge.
    a = c = 0.0
    grouped = {}
    for pars, coefficient in ((data, 1.0 - scale), (varied, scale), (mc, -1.0)):
        a += coefficient * pars[0]
        c += coefficient * pars[1]
        grouped[pars[3]] = grouped.get(pars[3], 0.0) + coefficient * pars[2]
    numerator = np.array([c, a])
    denominator = np.array([1.0])
    for d, b in grouped.items():
        if b == 0.0:
            continue
        factor = np.array([1.0, d])
        numerator = np.polynomial.polynomial.polyadd(
            np.polynomial.polynomial.polymul(numerator, factor),
            np.r_[0.0, b * denominator],
        )
        denominator = np.polynomial.polynomial.polymul(denominator, factor)
    roots = np.polynomial.polynomial.polyroots(numerator)
    return tuple(np.sqrt(root.real) for root in roots if root.real > 0 and
                 abs(root.imag) < 1e-10 * root.real)


def _quadrature(observed, widths, crossings, order, full_boundaries, raw_bounds=None):
    # Resolve the range of positive kernel widths at the observed coordinate.
    # The tangent map also integrates over raw points outside this local range,
    # including migrations from neighbouring smear-active regions.
    finite_width = widths > 0.0
    largest = widths.max(axis=1)
    scale = np.where(largest > 0.0, largest, 0.01 * np.maximum(abs(observed), 1.0))
    smallest = np.where(finite_width, widths, np.inf).min(axis=1)
    smallest = np.where(np.isfinite(smallest), smallest, 0.001 * scale)
    min_ratio = smallest / scale
    radial = np.stack([min_ratio * factor for factor in (0.5, 2.0, 6.0)], axis=1)
    # The small-width intervals are redundant for comparable kernels.
    if not full_boundaries:
        radial[min_ratio > 0.5] = [0.5, 2.0, 6.0]
    fixed = np.broadcast_to([0.5, 2.0, 6.0, 16.0], (len(observed), 4))
    angles = np.arctan(np.sort(np.concatenate([radial, fixed], axis=1), axis=1))
    half_pi = np.full((len(observed), 1), np.pi / 2)
    boundaries = np.concatenate(
        [-half_pi, -angles[:, ::-1], np.zeros_like(half_pi), angles, half_pi], axis=1
    )
    if crossings.shape[1]:
        # The calibration eigenmodes each perturb the same handful of roots,
        # usually far outside the local response. The tails are still integrated
        # to infinity. Resolve individual boundaries inside 24 local widths,
        # and use the regular full-line quadrature outside this range.
        distances = (crossings - observed[:, None]) / scale[:, None]
        if not full_boundaries:
            close = np.abs(distances) < 24.0
            count = np.max(close.sum(axis=1))
            distances = np.sort(np.where(close, distances, np.inf), axis=1)[:, :count]
        crossing_angles = np.arctan(distances)
        boundaries = np.sort(np.concatenate([boundaries, crossing_angles], axis=1), axis=1)
    if raw_bounds is not None:
        # Integrate only over unsmeared tracks belonging to this response
        # class. The observation itself may migrate across either boundary.
        limits = np.arctan((np.asarray(raw_bounds)[None, :] - observed[:, None]) / scale[:, None])
        boundaries = np.clip(boundaries, limits[:, :1], limits[:, 1:])
    # Intervals of zero width can occur when all variations have the same
    # local width. Drop those shared by all rows and give other duplicates zero mass.
    lo, hi = boundaries[:, :-1], boundaries[:, 1:]
    used = np.any(hi > lo, axis=0)
    lo, hi = lo[:, used], hi[:, used]
    nodes, weights = _legendre(order)
    half = (hi - lo)[:, :, None] / 2
    # A cosine map also resolves the integrable inverse-square-root behaviour
    # when a variance vanishes right at the observation.
    theta = (lo + hi)[:, :, None] / 2 + half * np.sin(np.pi / 2 * nodes)
    raw = observed[:, None, None] + scale[:, None, None] * np.tan(theta)
    dx = weights * half * (np.pi / 2 * np.cos(np.pi / 2 * nodes)) * scale[:, None, None] / np.cos(theta)**2
    return raw.reshape(len(observed), -1), dx.reshape(len(observed), -1)


def _torch_kernel_ratios(
    raw, p2, data, varied, raw_data, raw_nominal, centre_variances, log_measure,
    dist2, centre_logpdf, scale, freeze_nominal_zero, device,
):
    """Evaluate the same quadrature in float64, vectorized across mode blocks."""
    import torch

    def tensor(array):
        return torch.as_tensor(array, device=device, dtype=torch.float64)

    raw2 = tensor(raw).square()[:, None, :]
    p2 = tensor(p2)[:, None, :]
    raw_data, nominal = (tensor(v)[:, None, :] for v in (raw_data, raw_nominal))
    distance, measure = (tensor(v)[:, None, :] for v in (dist2, log_measure))
    at_y = tensor(centre_variances)
    identity = tensor(centre_logpdf)[:, None]

    def integrate(variance, at_centre):
        positive = variance > 0
        safe = torch.where(positive, variance, 1.0)
        integrand = measure - 0.5 * (distance / safe + safe.log())
        continuous = torch.logsumexp(integrand.masked_fill(~positive, -torch.inf), dim=2)
        return torch.logaddexp(continuous, torch.where(at_centre <= 0, identity, -torch.inf))

    log_nominal = integrate(nominal, at_y[:, :1])
    if not torch.isfinite(log_nominal).all().item():
        raise ValueError("nominal convolved density has no support at an observed point")
    # Bound temporary tensors for both the full-boundary reference and the
    # smaller optimized grid; each main temporary is at most ~16 MiB per block
    # unless the grid for a single mode is already larger.
    step = max(1, 2_000_000 // raw.size)
    weights = np.ones((len(raw), varied.shape[-1]))
    pars = tensor(varied)
    for start in range(0, varied.shape[-1], step):
        stop = min(start + step, varied.shape[-1])
        a, c, b, d = (p[:, :, None] for p in pars[:, :, start:stop].unbind(dim=1))
        varied_data = raw2 * (a + b / (1.0 + d * raw2 / p2)) + c * p2
        variance = nominal + scale * (varied_data - raw_data)
        if freeze_nominal_zero:
            variance = torch.where(nominal > 0, variance, 0.0)
        log_varied = integrate(variance, at_y[:, start + 1 : stop + 1])
        weights[:, start:stop] = (log_varied - log_nominal).exp().cpu().numpy()
    weights[np.all(varied == data[:, :, None], axis=1)] = 1.0
    return weights


def flow_resolution_weights(
    qopr, momentum_factor, eta, eta_edges, data_params, mc_params, varied_data_params,
    raw_logpdf, *, order=24, variation_scale=1.0, freeze_nominal_zero=True, full_boundaries=False,
    kernel_device=None, raw_bounds=None,
):
    """Return [muon, variation] ratios for the WRemnants resolution eigenmodes.

    qopr is the observed signed curvature ratio, with core near +1. For each
    muon momentum_factor = gen_pt*cosh(gen_eta)/cosh(reco_eta) in GeV, so the
    raw transverse momentum at integration point x equals momentum_factor/|x|.
    eta is the reco eta used by the central smearing helper. The (eta,4) and
    (eta,4,nvar) tables use the parameter order (a,c,b,d) of
    resolution_bruteforce_templates.py. varied_data_params contains the full
    varied data coefficients, not increments. variation_scale multiplies the
    resulting variance difference (1 or 10 for the existing paired Z checks).

    raw_logpdf(x) takes an array [muon,node] in signed physical qopr, including
    the observed point, and returns log f at those points. The callback can
    close over each muon's fixed conditions. A constant Jacobian from any
    standardization of the flow target cancels in the ratios. The callback is
    called once for all variations. Feed muons in chunks to limit memory.

    freeze_nominal_zero reproduces the paired Z reference, which cannot recover
    a random draw where the nominal smear was disabled and keeps those raw
    tracks unchanged in every variation. Set False to use an independent
    object-level resmearing with the full positive part of the varied variance.
    Compare increasing quadrature orders for the actual model, especially for
    sharp transitions or poorly sampled tails. Set full_boundaries=True to
    split at every sign boundary, including those more than 24 local kernel
    widths away, and retain all local-width subdivisions. This reproduces the
    slower quadrature partition used to generate the original pilot cache.
    kernel_device=None selects the NumPy reference. A torch device (e.g.
    "cuda:0") vectorizes the same quadrature over blocks of modes in float64;
    the order, partition, density callback and variance convention are shared.
    raw_bounds=(lo, hi) restricts the density in BOTH convolutions to raw
    curvature ratios in [lo, hi], including for the unsmeared identity term.
    Its common normalization cancels. A selected track can smear outside the
    interval. This option supports a hybrid with explicit object variations
    for raw tracks outside the interval. Weights are not clipped.
    """
    observed, momentum, eta = (np.asarray(v, dtype=np.float64) for v in (qopr, momentum_factor, eta))
    if observed.ndim != 1 or observed.shape != momentum.shape or observed.shape != eta.shape:
        raise ValueError("qopr, momentum_factor and eta must be equal-length 1D arrays")
    if not np.all(np.isfinite([observed, momentum, eta])) or np.any(momentum <= 0.0):
        raise ValueError("invalid observed kinematics or nonpositive momentum_factor")
    if raw_bounds is not None:
        if np.shape(raw_bounds) != (2,) or not np.all(np.isfinite(raw_bounds)) or raw_bounds[0] >= raw_bounds[1]:
            raise ValueError("expected two ordered finite raw curvature bounds")
    edges, data, mc, varied = (np.asarray(v, dtype=np.float64)
                               for v in (eta_edges, data_params, mc_params, varied_data_params))
    if (edges.ndim != 1 or len(edges) < 2 or np.any(np.diff(edges) <= 0)
            or data.shape != (len(edges) - 1, 4) or mc.shape != data.shape
            or varied.ndim != 3 or varied.shape[:2] != data.shape):
        raise ValueError("incompatible eta edges or resolution table dimensions")
    if not all(np.all(np.isfinite(v)) for v in (edges, data, mc, varied, variation_scale)):
        raise ValueError("non-finite resolution table or variation scale")
    if np.any(data[:,3] < 0) or np.any(mc[:,3] < 0) or np.any(varied[:,3] < 0):
        raise ValueError("negative d creates poles in the resolution parameterization")
    nvar = varied.shape[-1]
    if observed.size == 0 or nvar == 0:
        return np.empty((observed.size, nvar))
    if variation_scale == 0:
        return np.ones((observed.size, nvar))
    bins = np.clip(np.searchsorted(edges, eta, side="right") - 1, 0, len(edges) - 2)
    roots_by_bin = {}
    for i in np.unique(bins):
        di, mi = tuple(data[i]), tuple(mc[i])
        roots = set(_zero_curvatures(di, mi, di, 1.0))
        for vi in varied[i].T:
            roots.update(_zero_curvatures(di, mi, tuple(vi), variation_scale))
        roots_by_bin[i] = np.array(sorted(roots | {-r for r in roots}))
    crossings = np.full((len(observed), max(map(len, roots_by_bin.values()))), np.inf)
    for i, roots in roots_by_bin.items():
        crossings[bins == i, :len(roots)] = momentum[bins == i, None] * roots
    data, mc, varied = data[bins], mc[bins], varied[bins]
    p2 = np.square(momentum[:, None])

    def absolute_variance(raw, pars):
        # x² [a + c pT² + b/(1+d/pT²)]. Avoid division by x at x=0.
        a, c, b, d = (p[:, None] for p in pars.T)
        raw2 = np.square(raw)
        return raw2 * (a + b / (1.0 + d * raw2 / p2)) + c * p2

    def varied_kernel(raw, mode, baseline, data_variance):
        delta = absolute_variance(raw, varied[:, :, mode]) - data_variance
        width2 = baseline + variation_scale * delta
        if freeze_nominal_zero:
            width2 = np.where(baseline > 0, width2, 0.0)
        return width2

    centre = observed[:, None]
    centre_data = absolute_variance(centre, data)
    centre_nominal = centre_data - absolute_variance(centre, mc)
    centre_variances = np.column_stack([
        centre_nominal, *(varied_kernel(centre, i, centre_nominal, centre_data) for i in range(nvar))
    ])
    raw, dx = _quadrature(
        observed, np.sqrt(np.maximum(centre_variances, 0)), crossings, order, full_boundaries, raw_bounds
    )
    eval_points = np.concatenate([centre, raw], axis=1)
    log_f = np.asarray(raw_logpdf(eval_points), dtype=np.float64)
    if log_f.shape != eval_points.shape or np.any(np.isnan(log_f) | np.isposinf(log_f)):
        raise ValueError("raw_logpdf must return a finite or -inf log-density at each point")
    if raw_bounds is not None:
        log_f = log_f.copy()
        log_f[(observed < raw_bounds[0]) | (observed > raw_bounds[1]), 0] = -np.inf
    with np.errstate(divide="ignore"):
        log_measure = log_f[:, 1:] + np.log(dx) - 0.5 * np.log(2 * np.pi)
    dist2 = np.square(raw - centre)

    def smeared_logpdf(variance, at_centre):
        positive = variance > 0
        safe = np.where(positive, variance, 1.0)
        with np.errstate(over="ignore"):
            log_kernel = -0.5 * (dist2 / safe + np.log(safe))
        integral = np.logaddexp.reduce(np.where(positive, log_measure + log_kernel, -np.inf), axis=1)
        identity = np.where(at_centre <= 0, log_f[:, 0], -np.inf)
        return np.logaddexp(identity, integral)

    raw_data = absolute_variance(raw, data)
    raw_nominal = raw_data - absolute_variance(raw, mc)
    if kernel_device is not None:
        return _torch_kernel_ratios(
            raw, p2, data, varied, raw_data, raw_nominal, centre_variances, log_measure,
            dist2, log_f[:, 0], variation_scale, freeze_nominal_zero, kernel_device,
        )
    log_nominal = smeared_logpdf(raw_nominal, centre_variances[:, 0])
    if not np.all(np.isfinite(log_nominal)):
        raise ValueError("nominal convolved density has no support at an observed point")
    weights = np.ones((len(observed), nvar))
    for i in range(nvar):
        if np.array_equal(data, varied[:, :, i]):
            continue
        log_varied = smeared_logpdf(varied_kernel(raw, i, raw_nominal, raw_data), centre_variances[:, i + 1])
        weights[:, i] = np.exp(log_varied - log_nominal)
    return weights
