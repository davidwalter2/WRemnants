"""Train and apply a single-muon Υ detector grid using the complete expected MC mixture."""

import argparse
import csv
import json
from pathlib import Path

import h5py
import numpy as np

from wremnants.upsilon_quantiles import MASS_EDGES
from wremnants.utilities.quantiles import marginal_cdf


ABS_Y_EDGES = [0, 0.55, 1.25, 2.4]
PHI_EDGES = [0, 0.25, 0.375, 0.5, 0.625, 0.75, 1]
RECO_PT_EDGES = [0, 32, 35, 37.5, 40, 42.5, 45, 47.5, 50, 52.5, 55, 60, 65, 72.5, 80, np.inf]
GEN_PT_EDGES = [0, 35, 40, 45, 50, 55, 65, np.inf]
RECO_COLUMNS = ["ptll", "absYll", "mll", "cosThetaStarll", "phiStarll"]


def _edges(values):
    edges = np.asarray(values, dtype=float)
    if len(edges) < 2 or not np.all(np.diff(edges) > 0):
        raise ValueError(f"Invalid bin edges {edges}")
    return edges


def _axis_index(values, edges):
    return np.searchsorted(edges, values, side="right") - 1


def power(mu, variance):
    """Expected Poisson plus finite-MC statistical power, expressed in events."""
    mu, variance = np.broadcast_arrays(mu, variance)
    return np.divide(mu**2, mu + variance, out=np.zeros_like(mu, dtype=float),
                     where=(mu > 0) & (variance >= 0))


class DetectorGrid:
    """Rows are ordered by absolute rapidity, then pT, then mass, then folded phi and cosθ."""

    def __init__(self, reco_pt_edges, gen_pt_edges, abs_y_edges=ABS_Y_EDGES,
                 mass_edges=MASS_EDGES, phi_edges=PHI_EDGES):
        self.reco_pt_edges = _edges(reco_pt_edges)
        self.gen_pt_edges = _edges(gen_pt_edges)
        self.abs_y_edges = _edges(abs_y_edges)
        self.mass_edges = _edges(mass_edges)
        self.phi_edges = _edges(phi_edges)
        if self.phi_edges[0] != 0 or self.phi_edges[-1] != 1:
            raise ValueError("Folded phi must cover [0,1]")
        self.cells = np.asarray([
            [1, ylo, yhi, ptlo, pthi, im]
            for ylo, yhi in zip(self.abs_y_edges[:-1], self.abs_y_edges[1:])
            for ptlo, pthi in zip(self.reco_pt_edges[:-1], self.reco_pt_edges[1:])
            for im in range(len(self.mass_edges) - 1)
        ])
        self.nphi = len(self.phi_edges) - 1

    @property
    def nreco(self):
        return int(self.cell_offsets[-1])

    def coordinates(self, pt, absy, mass, costheta, phi):
        pt, absy, mass, costheta, phi = np.broadcast_arrays(pt, absy, mass, costheta, phi)
        iy = _axis_index(absy, self.abs_y_edges)
        ipt = _axis_index(pt, self.reco_pt_edges)
        im = _axis_index(mass, self.mass_edges)
        ny, npt, nm = (len(e) - 1 for e in (self.abs_y_edges, self.reco_pt_edges, self.mass_edges))
        valid = ((iy >= 0) & (iy < ny) & (ipt >= 0) & (ipt < npt) & (im >= 0) & (im < nm)
                 & np.isfinite(phi) & np.isfinite(costheta) & np.isfinite(pt))
        # Preserve the side of a boundary for angles that already lie in [-π,π].
        angle = np.where(np.abs(phi) <= np.pi, phi, (phi + np.pi) % (2 * np.pi) - np.pi)
        band = np.searchsorted(self.phi_edges[1:-1], np.abs(angle) / np.pi, side="right")
        return np.where(valid, (iy * npt + ipt) * nm + im, -1), band, np.clip(costheta, -1, 1)

    def indices(self, ptll, absYll, mll, cosThetaStarll, phiStarll):
        cell, phi, cos = self.coordinates(ptll, absYll, mll, cosThetaStarll, phiStarll)
        local = (cos[..., None] >= self.cos_cuts[cell, phi]).sum(axis=-1)
        index = self.cell_offsets[cell] + self.band_offsets[cell, phi] + local
        return np.where(cell >= 0, index, -1)

    @classmethod
    def read(cls, path):
        with h5py.File(path, "r") as f:
            result = cls(*(f[k][:] for k in ("reco_pt_edges", "gen_pt_edges", "abs_y_edges", "mass_edges", "phi_edges")))
            for k in ("cell_offsets", "band_offsets", "cos_cuts"):
                setattr(result, k, f[k][:])
            return result

    def train(self, sumw, sumw2, fine_cos, min_power=10, max_cos=6):
        ncell, nphi, ncos = sumw.shape
        if (sumw2.shape != sumw.shape or (ncell, nphi, ncos) !=
                (len(self.cells), self.nphi, len(fine_cos) - 1) or max_cos < 1 or min_power <= 0):
            raise ValueError("Inconsistent training histogram or angular configuration")
        self.cell_offsets = np.zeros(ncell + 1, dtype=np.int32)
        self.band_offsets = np.zeros((ncell, nphi), dtype=np.int32)
        self.cos_cuts = np.full((ncell, nphi, max_cos - 1), np.inf)
        layout = []
        for i in range(ncell):
            bands = best_bands(sumw[i], sumw2[i], min_power, max_cos)
            for lo, hi, cuts in bands:
                self.band_offsets[i, lo:hi] = len(layout) - self.cell_offsets[i]
                self.cos_cuts[i, lo:hi, :len(cuts)] = fine_cos[cuts]
                for cl, ch in zip([0, *cuts], [*cuts, ncos]):
                    mu = sumw[i, lo:hi, cl:ch].sum()
                    variance = sumw2[i, lo:hi, cl:ch].sum()
                    layout.append((i, self.phi_edges[lo], self.phi_edges[hi], fine_cos[cl], fine_cos[ch], mu, variance))
            self.cell_offsets[i + 1] = len(layout)
        self.leaves = np.asarray(layout)
        self.min_power = min_power
        self.max_cos = max_cos

    def write(self, path):
        with h5py.File(path, "w") as f:
            f.attrs.update(criterion="mu^2/(mu+sumw2)", min_power=self.min_power, max_cos=self.max_cos,
                           leaf_columns="cell,phi_over_pi_low,phi_over_pi_high,cos_low,cos_high,expected_yield,mc_variance")
            for key in ("reco_pt_edges", "gen_pt_edges", "abs_y_edges", "mass_edges", "phi_edges",
                        "cells", "cell_offsets", "band_offsets", "cos_cuts", "leaves"):
                f.create_dataset(key, data=getattr(self, key), compression="gzip")

    def write_diagnostics(self, directory):
        """Publish angular-bin yields and pT profiles using the model alone."""
        directory.mkdir(parents=True, exist_ok=True)
        columns = ["absY_low", "absY_high", "pt_low_GeV", "pt_high_GeV"]
        csv_yields = directory / "expected_reco_bins.csv"
        csv_profiles = directory / "expected_pt_rapidity.csv"
        mu, var = self.leaves[:, -2:].T
        neff = np.divide(mu**2, var, out=np.zeros_like(mu), where=(mu > 0) & (var > 0))
        combined = power(mu, var)
        with csv_yields.open("w") as f:
            out = csv.writer(f)
            out.writerow(["reco_index", *columns, "mass_low_GeV", "mass_high_GeV",
                          "absPhi_over_pi_low", "absPhi_over_pi_high", "cos_low", "cos_high",
                          "expected", "mc_variance", "mc_effective_events", "combined_power"])
            for i, (cell, phi_lo, phi_hi, c_lo, c_hi, e, v) in enumerate(self.leaves):
                _, yl, yh, pl, ph, mass = self.cells[int(cell)]
                ml, mh = self.mass_edges[int(mass):int(mass) + 2]
                out.writerow((i, yl, yh, pl, ph, ml, mh, phi_lo, phi_hi, c_lo, c_hi,
                              e, v, neff[i], combined[i]))
        with csv_profiles.open("w") as f:
            out = csv.writer(f)
            out.writerow([*columns, "expected", "mc_stat", "n_angular_mass_bins",
                          "n_below_10_mc_effective", "n_below_target_combined_power",
                          "min_mc_effective", "min_combined_power"])
            nm = len(self.mass_edges) - 1
            for start in range(0, len(self.cells), nm):
                sl = slice(self.cell_offsets[start], self.cell_offsets[start+nm])
                out.writerow((*self.cells[start, 1:5], mu[sl].sum(), np.sqrt(var[sl].sum()),
                              len(mu[sl]), (neff[sl] < 10).sum(), (combined[sl] < self.min_power).sum(),
                              neff[sl].min(), combined[sl].min()))


def subdivision(weight, variance, min_power, max_cos):
    """Find the finest viable split on signed-MC CDF quantiles of the polar angle."""
    mu, v = weight.sum(), variance.sum()
    if power(mu, v) < min_power:
        return None
    cdf = np.r_[0., marginal_cdf(weight, monotone=True)]
    cumul = np.r_[0., np.cumsum(weight)]
    cumul2 = np.r_[0., np.cumsum(variance)]
    max_bins = min(max_cos, int(power(mu, v) / min_power))
    for n in range(max_bins, 1, -1):
        q = np.arange(1, n) / n
        right = np.searchsorted(cdf, q)
        left = right - 1
        cuts = np.where(q - cdf[left] < cdf[right] - q, left, right)
        boundaries = np.r_[0, cuts, len(weight)]
        if np.all(power(np.diff(cumul[boundaries]), np.diff(cumul2[boundaries])) >= min_power):
            return cuts.tolist()
    return []


def best_bands(sumw, sumw2, min_power, max_cos):
    """Partition adjacent folded-phi bands, maximizing viable angular bins then phi resolution."""
    nphi = len(sumw)
    if power(sumw.sum(), sumw2.sum()) < min_power:
        return [(0, nphi, [])]
    # Each score stores total angle bins and number of distinct azimuthal bands.
    best = {0: ((0, 0), [])}
    for hi in range(1, nphi + 1):
        for lo in range(hi):
            if lo not in best:
                continue
            cuts = subdivision(sumw[lo:hi].sum(axis=0), sumw2[lo:hi].sum(axis=0), min_power, max_cos)
            if cuts is None:
                continue
            (nleaf, nbands), prefix = best[lo]
            score = nleaf + len(cuts) + 1, nbands + 1
            if hi not in best or score > best[hi][0]:
                best[hi] = score, [*prefix, (lo, hi, cuts)]
    return best[nphi][1]


def train_inventory(args):
    import uproot

    inventory = json.loads(args.inventory.read_text())
    grid = DetectorGrid(args.reco_pt, args.gen_pt)
    fine_cos = np.linspace(-1, 1, args.fine_cos + 1)
    shape = (len(grid.cells), grid.nphi, args.fine_cos)
    sumw = np.zeros(shape)
    sumw2 = np.zeros(shape)
    lumi = inventory["lumi_fb"] * 1000
    source_yields = {}
    mc_shards = [s for s in inventory["shards"] if not s["is_data"]]
    if not mc_shards:
        raise ValueError("No MC shards in inventory")
    for s in mc_shards:
        with uproot.open(s["path"], handler=uproot.source.file.MemmapSource) as src:
            for a in src["Events"].iterate([*RECO_COLUMNS, "nominal_weight"], step_size="32 MB", library="np"):
                cell, band, cos = grid.coordinates(*(a[k] for k in RECO_COLUMNS))
                good = cell >= 0
                weight = np.asarray(a["nominal_weight"][good], dtype=float) * (s["pb_per_weight"] * lumi)
                if not np.isfinite(weight).all():
                    raise ValueError(f"Nonfinite nominal weight in {s['path']}")
                ic = np.searchsorted(fine_cos[1:-1], cos[good], side="right")
                idx = (cell[good] * grid.nphi + band[good]) * args.fine_cos + ic
                for array, weights in ((sumw, weight), (sumw2, weight**2)):
                    flat = array.reshape(-1)
                    np.add.at(flat, idx, weights)
                proc = s["process"]
                source_yields[proc] = source_yields.get(proc, 0.) + weight.sum()
    grid.train(sumw, sumw2, fine_cos, args.min_power, args.max_cos)
    args.output.parent.mkdir(parents=True, exist_ok=True)
    target = args.output.with_suffix(".part.hdf5")
    grid.write(target)
    with h5py.File(target, "r+") as out:
        out.attrs.update(inventory=str(args.inventory.resolve()), lumi_fb=inventory["lumi_fb"],
                         yields_by_process=json.dumps(source_yields), nshards=len(mc_shards))
    np.testing.assert_allclose(grid.leaves[:,-2].sum(), sum(source_yields.values()), rtol=1e-9)
    target.replace(args.output)
    if args.diagnostics is not None:
        grid.write_diagnostics(args.diagnostics)
    mu, v = grid.leaves[:, -2:].T
    neff = np.divide(mu**2, v, out=np.zeros_like(mu), where=(mu > 0) & (v > 0))
    print(f"{grid.nreco} reco bins in {len(grid.cells)} cells; {sum(mu):.2f} expected; "
          f"{np.count_nonzero(power(mu,v) < args.min_power)} below power {args.min_power:g}; "
          f"{np.count_nonzero(neff < 10)} below 10 MC effective events")
    print("MC event yields", json.dumps(source_yields, sort_keys=True))


def main():
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("inventory", type=Path)
    p.add_argument("output", type=Path)
    p.add_argument("--reco-pt", type=float, nargs="+")
    p.add_argument("--gen-pt", type=float, nargs="+")
    p.add_argument("--pt-grid", type=Path, help="JSON with reco_pt and gen_pt edge arrays; null is the open upper edge")
    p.add_argument("--min-power", type=float, default=10)
    p.add_argument("--fine-cos", type=int, default=240)
    p.add_argument("--max-cos", type=int, default=6)
    p.add_argument("--diagnostics", type=Path, help="Directory for expected per-leaf and rapidity–pT CSVs")
    args = p.parse_args()
    if args.pt_grid:
        if args.gen_pt or args.reco_pt:
            p.error("Specify either --pt-grid or individual pT edges")
        grid = json.loads(args.pt_grid.read_text())
        for key in ("reco_pt", "gen_pt"):
            edges = grid[key]
            if len(edges) < 2 or edges[-1] is not None or None in edges[:-1]:
                p.error(f"Expected finite edges and an open upper bin for {key}")
            setattr(args, key, [*edges[:-1], np.inf])
    args.reco_pt = args.reco_pt or RECO_PT_EDGES
    args.gen_pt = args.gen_pt or GEN_PT_EDGES
    train_inventory(args)


if __name__ == "__main__":
    main()
