"""Matched K/pi response overlays and observed failure rates after quality cuts."""

import numpy as np
from fit import extra, extension as d, quality

groups = [(1, 5), (5, 20), (20, 60), (60, 100), (100, 150)]
bins = np.linspace(0.5, 1.9, 701)
out = dict(groups=groups, bins=bins)
allx = {k: np.concatenate([x for i, x in extra(k) if i % 5 == 0]) for k in ["K", "Pi"]}
for j, (lo, hi) in enumerate(groups):
    chunks = {}
    for k, x in allx.items():
        x = x[(x[:, 0] >= lo) & (x[:, 0] < hi)]
        g = (
            (x[:, 0].astype(int) - lo) * 24 + np.clip(((x[:, 1] + 2.4) * 5).astype(int), 0, 23)
        ) * 2 + (x[:, 2] > 0)
        n = np.bincount(g, minlength=(hi - lo) * 48)
        chunks[k] = x, g, n
    target = np.minimum(chunks["K"][2], chunks["Pi"][2])
    for k, (x, g, n) in chunks.items():
        w = (target / np.maximum(n, 1))[g]
        q = x[:, 4]
        keep = quality(x)
        threshold = abs(q - 1) > 0.1
        print(
            k,
            lo,
            hi,
            "N",
            len(q),
            "retained",
            keep.mean(),
            "tails",
            threshold.mean(),
            threshold[keep].mean(),
            "layers",
            np.median(x[~threshold, 12]),
            np.median(x[threshold, 12]),
            "err",
            np.median(x[~threshold, 10]),
            np.median(x[threshold, 10]),
            flush=True,
        )
        out[f"{k}{j}"] = np.stack(
            [
                np.histogram(q[sel], bins, weights=w[sel])[0] / w[sel].sum() / np.diff(bins)
                for sel in [q > 0, keep]
            ]
        )
        out[f"summary{k}{j}"] = [
            len(q),
            keep.mean(),
            threshold.mean(),
            threshold[keep].mean(),
            (q < 0.9).mean(),
            (q > 1.1).mean(),
            (q > 1.5).mean(),
            np.mean(x[threshold, 12] < 9),
            np.mean(x[~threshold, 12] < 9),
        ]
np.savez(d / "guns.npz", **out)
