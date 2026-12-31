"""Occupancy and migration scans on the retained Upsilon NanoAOD skim."""

import numpy as np

# Leave threshold edges explicit. Events outside the trial truth range enter
# purity denominators and can be modelled as a separate signal contribution.
PT = (
    [8, 13, 20, 30, 100],
    [8, 10, 13, 16, 20, 25, 30, 40, 100],
    [8, 9, 10, 11, 12, 13, 15, 16, 18, 20, 22, 25, 30, 35, 40, 60, 100],
    [8, 13, 20, 100],
)
ABS_Y = (
    [0, 0.8, 1.25, 1.8, 2.4],
    [0, 0.4, 0.8, 1.05, 1.25, 1.5, 1.8, 2.1, 2.4],
    [0, 0.2, 0.4, 0.6, 0.8, 1.05, 1.25, 1.4, 1.5, 1.65, 1.8, 2.0, 2.1, 2.25, 2.4],
    [0, 1.25, 2.4],
)
TRUTH_TRIALS = ((3, 3), (0, 0), (1, 0), (1, 1), (2, 1), (2, 2))
# Reco grid indices, followed by mass, cos(theta) and phi bin counts.
RECO_TRIALS = ((3, 3, 100, 4, 6), (3, 3, 160, 4, 6),
               (0, 0, 50, 4, 6), (0, 0, 100, 4, 6), (0, 0, 160, 4, 6),
               (1, 0, 80, 4, 8), (1, 0, 100, 4, 8), (1, 1, 100, 6, 8), (2, 1, 100, 8, 12))


def bin_number(values, edges):
    i = np.searchsorted(edges, values, side="right") - 1
    return np.where((i >= 0) & (i < len(edges) - 1), i, -1)


def signed_y(abs_edges):
    return np.r_[-np.asarray(abs_edges[:0:-1]), abs_edges]


def safe_ratio(num, den):
    return np.divide(num, den, out=np.zeros_like(num, dtype=float), where=den > 0)


class TruthGrid:
    """Matched candidates from all categories, with identifiable parent states."""

    def __init__(self, ip, iy):
        self.pt, self.y = PT[ip], ABS_Y[iy]
        shape = (3, len(self.pt) - 1, len(self.y) - 1)
        self.gen = np.zeros(shape)
        self.gen2 = np.zeros(shape)
        self.reco = np.zeros(shape)
        self.same = np.zeros(shape)
        self.retained = np.zeros(shape)
        self.matched_total = np.zeros(3)

    def fill(self, a, weight):
        state = a['state'] - 1
        gp, gy = bin_number(a['genpt'], self.pt), bin_number(np.abs(a['geny']), self.y)
        rp, ry = bin_number(a['pt'], self.pt), bin_number(np.abs(a['y']), self.y)
        state_ok = (state >= 0) & (state < 3)
        g = state_ok & (gp >= 0) & (gy >= 0)
        match = state_ok & (a['cat'] > 0) & a['matched'].astype(bool)
        r = match & (rp >= 0) & (ry >= 0)
        both = match & g
        same = both & (gp == rp) & (gy == ry)
        for hist, p, y, mask, w in (
            (self.retained, gp, gy, g, weight),
            (self.gen, gp, gy, both, weight),
            (self.gen2, gp, gy, both, weight**2),
            (self.reco, rp, ry, r, weight),
            (self.same, gp, gy, same, weight),
        ):
            key = (state[mask]*hist.shape[1] + p[mask])*hist.shape[2] + y[mask]
            hist.flat[:] += np.bincount(key, weights=w[mask], minlength=hist.size)
        self.matched_total += np.bincount(state[match], weights=weight[match], minlength=3)

    def metrics(self, min_neff, min_diagonal):
        neff = safe_ratio(self.gen**2, self.gen2)
        purity = safe_ratio(self.same, self.reco)
        stability = safe_ratio(self.same, self.gen)
        passing = ((neff >= min_neff) & (purity >= min_diagonal) & (stability >= min_diagonal)).all(axis=0)
        return dict(
            pt_edges=self.pt, abs_y_edges=self.y, common_usable_cells=int(passing.sum()),
            total_cells=int(passing.size), common_mask=passing.tolist(),
            retained_sumw=self.retained.tolist(), matched_truth_sumw=self.gen.tolist(),
            matched_reco_sumw=self.reco.tolist(), diagonal_sumw=self.same.tolist(),
            effective_matched=self._round(neff), purity=self._round(purity), stability=self._round(stability),
            skim_selection_fraction=self._round(safe_ratio(self.gen, self.retained)),
            fraction_of_all_matched_in_common_cells=self._round(
                safe_ratio(self.gen[:, passing].sum(axis=1), self.matched_total)),
            fraction_of_all_matched_in_grid=self._round(
                safe_ratio(self.gen.sum(axis=(1, 2)), self.matched_total)),
        )

    @staticmethod
    def _round(a):
        return np.round(a, 6).tolist()


class DetectorGrid:
    """Data occupancy in the full cat × pT × signed Y × mass × angles space."""

    def __init__(self, ip, iy, nm, nc, nf):
        self.edges = dict(pt=PT[ip], y=signed_y(ABS_Y[iy]), mass=np.linspace(8.8, 10.8, nm+1),
                          costheta=np.linspace(-1, 1, nc+1), phi=np.linspace(-np.pi, np.pi, nf+1))
        self.counts = np.zeros((2, *(len(e)-1 for e in self.edges.values())), dtype=np.int64)
        self.total = np.zeros(2, dtype=np.int64)

    def fill(self, a):
        cat = a['cat'] - 1
        bins = [cat]
        keep = (cat >= 0) & (cat < 2)
        self.total += np.bincount(cat[keep], minlength=2)
        for name, edges in self.edges.items():
            x = a[name]
            # Include both physically equivalent angular endpoints.
            if name == 'phi':
                x = (x.astype('d') + np.pi) % (2*np.pi) - np.pi
            if name == 'costheta':
                x = np.where(x == 1, np.nextafter(1., 0.), x.astype('d'))
            i = bin_number(x, edges)
            keep &= i >= 0
            bins.append(i)
        np.add.at(self.counts, tuple(i[keep] for i in bins), 1)

    def metrics(self, min_count):
        summary = {}
        for cat, counts, total in zip(('barrel', 'high'), self.counts, self.total):
            occupied = counts[counts > 0]
            summary[cat] = dict(
                candidates=int(total), in_grid=int(occupied.sum()), cells=int(counts.size),
                occupied=int(occupied.size),
                occupied_median=int(np.median(occupied)) if len(occupied) else None,
                fraction_in_populated_cells=float(occupied[occupied >= min_count].sum()/total) if total else 0,
            )
        return dict(edges={k: np.round(e, 8).tolist() for k, e in self.edges.items()}, counts=summary)
