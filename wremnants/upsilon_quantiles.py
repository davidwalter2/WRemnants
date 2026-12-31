"""Frozen detector cells and conditional Collins–Soper quantile maps."""

import h5py
import numpy as np

from wremnants.utilities.quantiles import marginal_cdf, conditional_weights

MASS_EDGES = np.linspace(8.8, 10.8, 11)


class DetectorCells:
    """Rows of (category, Y low/high, pT low/high, mass-bin index).

    An absolute-rapidity map applies the Y boundaries to |Y| for both signs.
    """

    def __init__(self, cells, mass_edges=MASS_EDGES, *, absolute_rapidity=False):
        self.cells = np.asarray(cells, dtype=float)
        self.mass_edges = np.asarray(mass_edges, dtype=float)
        self.absolute_rapidity = absolute_rapidity
        # Each distinct geometric region has an ordered pT grid and all mass bins.
        self.regions = []
        for cat, ylo, yhi in np.unique(self.cells[:, :3], axis=0):
            rows = np.flatnonzero((self.cells[:, :3] == [cat, ylo, yhi]).all(axis=1))
            nm = len(self.mass_edges) - 1
            grid = self.cells[rows].reshape(-1, nm, 6)
            if not np.all(grid[:, :, 5] == np.arange(nm)) or not np.all(
                grid[:, 1:, 3:5] == grid[:, :1, 3:5]
            ):
                raise ValueError("Incomplete or unordered pT and mass bins")
            lo, hi = grid[:, 0, 3], grid[:, 0, 4]
            if np.any(lo[1:] < hi[:-1]):
                raise ValueError("Overlapping pT bins")
            self.regions.append((cat, ylo, yhi, lo, hi, rows.reshape(-1, nm)))

    def cell_index(self, cat, pt, y, mass):
        cat, pt, y, mass = np.broadcast_arrays(cat, pt, y, mass)
        if self.absolute_rapidity:
            y = np.abs(y)
        cell = np.full(cat.shape, -1, dtype=np.int32)
        mass_bin = np.searchsorted(self.mass_edges, mass, side="right") - 1
        mass_ok = (mass_bin >= 0) & (mass_bin < len(self.mass_edges) - 1)
        for c, ylo, yhi, lo, hi, rows in self.regions:
            ok = (
                (cat == c)
                & (y >= ylo)
                & (y < yhi)
                & (pt >= lo[0])
                & (pt < hi[-1])
                & mass_ok
            )
            ip = np.searchsorted(lo, pt[ok], side="right") - 1
            result = np.where(pt[ok] < hi[ip], rows[ip, mass_bin[ok]], -1)
            if np.any((result >= 0) & (cell[ok] >= 0)):
                raise ValueError("Overlapping detector regions")
            cell[ok] = np.maximum(cell[ok], result)
        return cell


def fine_coordinates(x, lo, hi, bins):
    v = np.clip((x - lo) * (bins / (hi - lo)), 0.0, np.nextafter(float(bins), 0.0))
    i = v.astype(np.int32)
    return i, v - i


def fixed_phi_edges(n, edges):
    edges = np.linspace(0, 1, n + 1) if edges is None else np.asarray(edges, dtype=float)
    if (
        n < 1 or edges.shape != (n + 1,) or edges[0] != 0 or edges[-1] != 1
        or not np.all(np.diff(edges) > 0)
    ):
        raise ValueError("Fixed |φ|/π edges must increase strictly from zero to one")
    return edges


def costheta_in_phi_bins(counts, phi_cdf, n, abs_phi_edges_over_pi=None):
    """Project a fine (signed cosθ, signed φ) histogram into the fitted φ bands."""
    if phi_cdf is None:
        edges = fixed_phi_edges(n, abs_phi_edges_over_pi)
        positions = edges * (counts.shape[1] / 2)
        cuts = np.rint(positions).astype(int)
        if counts.shape[1] % 2 or not np.allclose(positions, cuts, rtol=0, atol=1e-12):
            raise ValueError("Fixed |φ| boundaries must coincide with fine φ bin edges")
        negative, positive = np.split(counts, 2, axis=1)
        folded = negative[:, ::-1] + positive
        for band in np.split(folded, cuts[1:-1], axis=1):
            yield band.sum(axis=1)
    else:
        for _, projection in conditional_weights(counts, phi_cdf[1:], n, interpolate=True):
            yield projection


class AngularMap(DetectorCells):
    """Piecewise-linear conditional CDFs with the WRemnants phi-first ordering."""

    def __init__(self, cells, mass_edges, phi_cdf, costheta_cdf, phi_origin=0.0, *,
                 n_costheta_bins=None, abs_phi_edges_over_pi=None, absolute_rapidity=False):
        super().__init__(cells, mass_edges, absolute_rapidity=absolute_rapidity)
        self.phi_cdf = None if phi_cdf is None else np.asarray(phi_cdf)
        self.costheta_cdf = np.asarray(costheta_cdf)
        self.n_phi_bins = self.costheta_cdf.shape[1]
        self.abs_phi_edges_over_pi = (
            fixed_phi_edges(self.n_phi_bins, abs_phi_edges_over_pi) if self.phi_cdf is None else None
        )
        self.n_costheta_bins = self.n_phi_bins if n_costheta_bins is None else int(n_costheta_bins)
        if self.n_costheta_bins < 1:
            raise ValueError("The polar angle requires at least one bin")
        self.phi_origin = float(phi_origin)
        if self.phi_cdf is None and self.phi_origin != 0:
            raise ValueError("Fixed |φ| bins use the physical zero of azimuth")

    @classmethod
    def load(cls, path):
        with h5py.File(path) as src:
            folded = src.attrs.get("phi_binning") == "fixed_abs_phi_over_pi"
            return cls(
                src["cells"][:], src["mass_edges"][:], None if folded else src["phi_cdf"][:],
                src["costheta_cdf"][:],
                phi_origin=src.attrs.get("phi_origin_rad", 0.0),
                n_costheta_bins=src.attrs.get("n_costheta_bins"),
                abs_phi_edges_over_pi=src["abs_phi_edges_over_pi"][:] if folded else None,
                absolute_rapidity=bool(src.attrs.get("absolute_rapidity", False)),
            )

    @property
    def nquantiles(self):
        """Single angular dimension for legacy square-map consumers."""
        if self.n_costheta_bins != self.n_phi_bins:
            raise ValueError("Use n_costheta_bins and n_phi_bins for a rectangular angular grid")
        return self.n_phi_bins

    def coordinates(self, cat, pt, y, mass, costheta, phi):
        cat, pt, y, mass, costheta, phi = np.broadcast_arrays(
            cat, pt, y, mass, costheta, phi
        )
        cells = self.cell_index(cat, pt, y, mass)
        good = (cells >= 0) & np.isfinite(costheta) & np.isfinite(phi)
        cells = np.where(good, cells, -1)
        uc = np.full(cells.shape, np.nan)
        up = np.full(cells.shape, np.nan)
        valid = cells[good]
        angle = phi[good] - self.phi_origin
        wrapped = (angle + np.pi) % (2 * np.pi) - np.pi
        if self.phi_cdf is None:
            # Preserve values on either side of a physical edge inside [-π,π].
            up[good] = np.abs(np.where(np.abs(angle) <= np.pi, angle, wrapped)) / np.pi
        else:
            ip, frac = fine_coordinates(wrapped, -np.pi, np.pi, self.phi_cdf.shape[1] - 1)
            up[good] = self.phi_cdf[valid, ip] * (1 - frac) + self.phi_cdf[valid, ip + 1] * frac
        q = self.phi_index(up[good])
        ic, frac = fine_coordinates(
            costheta[good], -1.0, 1.0, self.costheta_cdf.shape[2] - 1
        )
        uc[good] = (
            self.costheta_cdf[valid, q, ic] * (1 - frac)
            + self.costheta_cdf[valid, q, ic + 1] * frac
        )
        return (
            cells,
            np.minimum(uc, np.nextafter(1.0, 0.0)),
            np.minimum(up, np.nextafter(1.0, 0.0)),
        )

    def phi_index(self, u):
        if self.abs_phi_edges_over_pi is not None:
            return np.searchsorted(self.abs_phi_edges_over_pi[1:-1], u, side="right")
        return np.minimum((u * self.n_phi_bins).astype(int), self.n_phi_bins - 1)

    def indices(self, cat, pt, y, mass, costheta, phi):
        cells, uc, up = self.coordinates(cat, pt, y, mass, costheta, phi)
        valid = cells >= 0
        polar = np.full(cells.shape, -1, dtype=int)
        azimuth = np.full(cells.shape, -1, dtype=int)
        polar[valid] = np.minimum((uc[valid] * self.n_costheta_bins).astype(int), self.n_costheta_bins - 1)
        azimuth[valid] = self.phi_index(up[valid])
        return cells, polar, azimuth

    @classmethod
    def train(cls, cells, mass_edges, sumw, nquantiles, *, fold_abs_phi=False,
              n_costheta_bins=None, abs_phi_edges_over_pi=None, absolute_rapidity=False):
        # sumw axes are cell, cos(theta), phi. Only the 1D marginal and
        # conditional projections have to be nonnegative probability measures.
        n, nc, nf = sumw.shape
        p = None if fold_abs_phi else np.zeros((n, nf + 1))
        c = np.zeros((n, nquantiles, nc + 1))
        for k, counts in enumerate(sumw):
            try:
                if p is not None:
                    p[k, 1:] = marginal_cdf(counts.sum(axis=0), monotone=True)
                phi_cdf = None if fold_abs_phi else p[k]
                projections = costheta_in_phi_bins(counts, phi_cdf, nquantiles, abs_phi_edges_over_pi)
                for j, projection in enumerate(projections):
                    c[k, j, 1:] = marginal_cdf(projection, monotone=True)
            except ValueError as e:
                raise ValueError(
                    f"Cell {k} with coordinates {cells[k]} has insufficient signed MC support"
                ) from e
        return cls(
            cells, mass_edges, p, c,
            n_costheta_bins=n_costheta_bins, abs_phi_edges_over_pi=abs_phi_edges_over_pi,
            absolute_rapidity=absolute_rapidity,
        )
