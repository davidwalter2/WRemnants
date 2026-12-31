"""Rabbit input of the sideband regions B, C, D of one category, with MC-stat folds. make_tensor.py <cat> <outdir>"""

import os
import pickle
import sys

import hist
import numpy as np

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from study import BASE, FULL, NOMINAL, NORMS, ONE, PROMPT, SEL, SHAPE_1NP, SIGMA_1NP, edges_of, fit_data, load

from rabbit.tensorwriter import TensorWriter
from wremnants.postprocessing.insitu_abcd import coarse_index


def main(cat, outdir):
    os.makedirs(outdir, exist_ok=True)
    z, raw = load(cat), np.load(f"{BASE}/{cat}.npz")
    cfg, edges = NOMINAL[cat], edges_of(z)
    f = fit_data(z, cfg)
    folds = {t: raw["fold_" + t] for t in ONE + PROMPT}
    nf = folds["Z0"].shape[-1]
    w = TensorWriter(sparse=False, systematic_type="log_normal")
    fold_ax = hist.axis.Integer(0, nf, name="fold", underflow=False, overflow=False)
    groups = {"OneNonprompt": ONE, "Zprompt": ("Z0",), "OtherPrompt": ("W0", "Top0", "EW0")}
    for r in FULL:
        ch = f"{cat}_{r}"
        idx, n = coarse_index(f.d["shape"], cfg.bins[r])
        ax = hist.axis.Integer(0, n, name="bin", underflow=False, overflow=False)
        agg = lambda x: np.bincount(idx, np.asarray(x, float).ravel(), n)
        s, tag, m = SEL[r]
        w.add_channel([ax], ch)
        h = hist.Hist(ax, storage=hist.storage.Weight())
        h.values()[...] = h.variances()[...] = f.y[r]
        w.add_data(h, ch)
        one = np.zeros(n)
        for g, members in groups.items():
            h = hist.Hist(ax, fold_ax, storage=hist.storage.Weight())
            for t in members:
                x = folds[t][:, :, :, :, tag][..., m, s, :].sum((4, 5))
                v = agg(z["var_" + t][:, :, :, :, tag][..., m, s].sum((4, 5)))
                x = np.array([agg(x[..., k]) for k in range(nf)]).T
                h.values()[...] += x
                # the variance per fold is not stored, split it by the absolute yields
                a = np.abs(x) + 1e-12
                h.variances()[...] += v[:, None] * a / a.sum(1, keepdims=True)
            w.add_process(h, g, ch, signal=False, fold_axis="fold")
            if g == "OneNonprompt":
                one = h.values().sum(1)
        h = hist.Hist(ax, storage=hist.storage.Weight())
        h.values()[...] = 1.0
        w.add_process(h, "TwoNonprompt", ch, signal=False)
        w.add_norm_systematic("norm_1NP", "OneNonprompt", ch, np.exp(SIGMA_1NP))
        if r[0] == "B":
            w.add_norm_systematic("norm_Z_B", "Zprompt", ch, 1.1, constrained=False, noi=False)
        for k, name in enumerate(f.lin_names):
            up = hist.Hist(ax, storage=hist.storage.Weight())
            up.values()[...] = one * np.exp(SHAPE_1NP * f.T[r][2][:, k])
            w.add_systematic(up, f"shape_1NP_{name[2:]}", "OneNonprompt", ch, mirror=True)
    w.write(outfolder=outdir, outfilename=f"{cat}.hdf5")
    with open(f"{outdir}/{cat}.pkl", "wb") as o:
        pickle.dump(dict(cfg=cfg, edges=edges, tag=cat, channels={f"{cat}_{r}": r for r in FULL}, start=float(np.log(200.0 if cat != "failIso" else 20.0) + 2)), o)
    np.savez(f"{outdir}/{cat}_numpy.npz", names=np.array(f.names), th=f.th, err=np.sqrt(np.diag(f.cov)), nll=f.f)


if __name__ == "__main__":
    main(*sys.argv[1:])
