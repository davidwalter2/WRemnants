"""Check the simultaneous rate and spin response against independent MC shards.

Whiten detector rows with the nominal MC Poisson variance and scale columns to
unit norm. The largest generalized eigenvalue of the split difference Gram
matrix relative to the full Gram matrix is the squared ratio of MC disagreement
to signal response in the worst linear parameter combination.
"""

import argparse
from pathlib import Path
import json

import h5py
import numpy as np
from scipy import linalg, sparse


def response(path):
    with h5py.File(path) as src:
        groups = src["shards"]
        if "truth/cells" in src:
            grid = src["truth/cells"][:]
            all_cells = np.arange(len(grid))
        else:
            active = src["truth/common_mask"][:].astype(bool)
            pt = src["truth/pt_edges"][:]
            y = src["truth/abs_y_edges"][:]
            grid = np.array([[y[j], y[j+1], pt[i], pt[i+1]]
                             for i,j in np.argwhere(active)])
            all_cells = np.full(active.size, -1, dtype=int)
            all_cells[active.ravel()] = np.arange(len(grid))
        lookup = np.stack([np.where(all_cells >= 0, all_cells+s*len(grid), -1)
                           for s in range(3)]).ravel()
        npars = 12 * len(grid)
        # Restrict the sparse matrix to detector cells that MC actually fills.
        mc = [k for k in groups if not k.startswith("data_")]
        cells = np.unique(np.concatenate([groups[k]["reco_index"][:] for k in mc]))
        totals = np.zeros((2, len(cells)))
        design = [sparse.csr_matrix((len(cells), npars)) for _ in range(2)]
        for key in mc:
            g = groups[key]
            fold = int(key.split("_")[1].split("of")[0]) % 2
            r = np.searchsorted(cells, g["reco_index"][:])
            t = g["truth_index"][:]
            w = g["sumw"][:]
            totals[fold] += np.bincount(r, weights=w[:, 0], minlength=len(cells))
            good = t >= 4
            par = lookup.flat[t[good] - 4]
            if (par < 0).any():
                raise ValueError("Invalid inactive truth index")
            a = sparse.coo_matrix(
                (
                    w[good].ravel(),
                    (r[good].repeat(4), (par[:, None] * 4 + np.arange(4)).ravel()),
                ),
                shape=design[fold].shape,
            )
            design[fold] += a.tocsr()
    mu = totals.sum(axis=0)
    valid = mu > 0
    a, b = [d[valid].multiply(1 / np.sqrt(mu[valid, None])).tocsr() for d in design]
    d = a + b
    lengths = np.sqrt(np.asarray(d.power(2).sum(axis=0)).ravel())
    if np.any(lengths == 0):
        return dict(parameters=npars, zero_columns=int((lengths == 0).sum()))
    d = d.multiply(1 / lengths).tocsr()
    # Balance total exposure for the small file-count imbalance between folds.
    delta = (a / totals[0].sum() - b / totals[1].sum()) * (mu.sum() / 2)
    delta = delta.multiply(1 / lengths).tocsr()
    gram = (d.T @ d).toarray()
    eigen = linalg.eigvalsh(gram)
    errgram = (delta.T @ delta).toarray()
    rank = int(np.sum(eigen > eigen[-1] * 1e-12))
    split = None
    dominant = []
    if rank == npars:
        values, vectors = linalg.eigh(errgram, gram, subset_by_index=[npars-1, npars-1])
        split = float(np.sqrt(max(0., values[0])))
        vector = vectors[:,0]
        for idx in np.argsort(np.abs(vector))[-3:][::-1]:
            state, cell = divmod(idx//4, len(grid))
            yl, yh, pl, ph = grid[cell]
            dominant.append(dict(state=int(state+1), pt=[float(pl),float(ph) if np.isfinite(ph) else None],
                                 abs_y=[float(yl),float(yh)],
                                 component=("rate","lambda_theta","lambda_phi","lambda_theta_phi")[idx%4],
                                 relative_amplitude=float(vector[idx]/np.max(np.abs(vector)))))
    return dict(
        parameters=npars,
        rank=rank,
        bins_with_positive_expectation=int(valid.sum()),
        bins_with_nonpositive_expectation=int((~valid).sum()),
        normalized_design_condition=(
            float(np.sqrt(eigen[-1] / eigen[0])) if rank == npars else None
        ),
        largest_split_response_fraction=split,
        worst_split_mode_largest_normalized_components=dominant,
        fold_pb=totals.sum(axis=1).tolist(),
    )


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("templates", type=Path)
    p.add_argument("output", type=Path)
    args = p.parse_args()
    result = response(args.templates)
    print(result, flush=True)
    args.output.write_text(json.dumps(result, indent=2) + "\n")
