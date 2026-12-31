"""Stabilize rare pixel-less fits using direct width and median regression."""

from fit import data, extension, np, audit, lr, edges
from scipy.interpolate import BSpline
from scipy.optimize import nnls
from scipy.special import ndtr

z = dict(np.load(extension / "combined200.npz"))
k = "nopix_indep_r1_"
pk = np.r_[[1.0] * 4, 3.0, 6.0, 15.0, 35.0, 65.0, 105.0, [210.0] * 4]
tk = lr.t_knots(2.5, 2.5, 0.5)
z["nopix_pknots"] = pk
z["nopix_junction_margin"] = 0.5
z[k + "T"][:] = 2.5
z[k + "Tcoef"] = np.full((12, 2, 2, len(pk) - 4), 2.5)
z[k + "nt"][:] = len(tk)
z[k + "nA"][:] = len(tk) - 6
z[k + "tknots"] = np.tile(tk, (12, 2, 1))
z[k + "V"] = np.zeros((12, 2, len(tk), 1))
z[k + "U"] = np.zeros((12, 2, len(pk) - 4, 1))
z[k + "M"] = np.zeros((12, 2, len(pk) - 4))
parts = [[], []]
for i, x in data("combined200"):
    parts[int(i % 5 == 0)].append(x[(x[:, 3] == 0) & (x[:, 0] < 210)])
train, test = map(np.concatenate, parts)
lev = np.arange(-2.5, 2.51, 0.125)
B = BSpline(tk, np.eye(len(tk) - 6), 5)
inc = np.tri(len(tk) - 6, len(tk) - 7, -1)
A = (B(lev) - B(0)) @ inc
for band in range(3):
    sel = (np.abs(train[:, 1]) // 0.8) == band
    p, _, _, _, q = train[sel].T
    ps, med, wid, n = [], [], [], []
    for a, b in zip(
        [1, 2, 3, 4, 5, 6, 8, 10, 15, 20, 30, 40, 50, 65, 85, 110, 150],
        [2, 3, 4, 5, 6, 8, 10, 15, 20, 30, 40, 50, 65, 85, 110, 150, 210],
    ):
        mask = (p >= a) & (p < b)
        if mask.sum() < 15:
            continue
        l, m, h = np.quantile(q[mask], ndtr([-1.0, 0.0, 1.0]))
        ps.append(p[mask].mean())
        med.append(m)
        wid.append((h - l) / 2)
        n.append(mask.sum())
    D = BSpline.design_matrix(ps, pk, 3).toarray()
    weights = np.sqrt(n) / np.array(wid)
    # Mild second-difference regularization anchors the sparse high-pT controls.
    H = np.vstack((D * weights[:, None], np.diff(np.eye(D.shape[1]), n=2, axis=0) * 120))
    rhs = lambda y: np.r_[y * weights, np.zeros(D.shape[1] - 2)]
    U = nnls(H, rhs(np.array(wid) - 0.001))[0] + 0.001
    M = np.linalg.lstsq(H, rhs(np.array(med) - 1), rcond=None)[0] + 1
    X = BSpline.design_matrix(np.clip(p, min(ps), max(ps)), pk, 3).toarray()
    target = np.quantile((q - X @ M) / (X @ U), ndtr(lev))
    V = inc @ (nnls(A, target - 0.001 * A.sum(axis=1))[0] + 0.001)
    V -= B(0) @ V
    print(band, len(p), min(ps), max(ps), U, M, flush=True)
    for i in [4 - 2 * band, 5 - 2 * band, 6 + 2 * band, 7 + 2 * band]:
        z[k + "V"][i, :, : len(V), 0] = V
        z[k + "U"][i, :, :, 0] = U
        z[k + "M"][i] = M
        z[k + "prange"][i] = [min(ps), max(ps)]
        z[k + "ndata"][i] = len(p)
        z[k + "chi2"][i] = np.nan
f = extension / "muon200.npz"
np.savez_compressed(f, **z)
audit(f)
model = lr.ResponseModel(f)
t = np.load(extension / "combined200.test.npy")
t[:, 0] = 0
p, e, c, b, q = test.T
for i, j in np.ndindex(12, 2):
    m = model.cell("nopix", i, j)
    sel = (model.eta_bin(e) == i) & ((c > 0) == j)
    pf = m.pt_functions(p[sel])
    idx = sum(q[sel] > m.Q(np.full(sel.sum(), float(v)), pf, 0)[0] for v in [-2, -1, 0, 1, 2])
    t[:, 0] += np.histogram2d(p[sel], idx, bins=(edges, np.arange(7) - 0.5))[0]
np.save(extension / "muon200.test.npy", t)
print(t[:, 0].sum(axis=0))
