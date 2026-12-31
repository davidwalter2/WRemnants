"""Log-linear model of pairs with two nonprompt muons in (charge sign) x (tag isolation), and a fast Poisson fitter.

density(region, eta, pt, uT, q) = exp( a + smooth(eta) + d_eta + shape(pt, uT) + charge terms
                                       + [OS] r(pt, uT, |eta|) + [isolated tag] f(pt, uT, |eta|) )
r and f are shared: that is the ABCD relation A = B C / D. In the non-isolated tag regions the density is split
into the mll sidebands and the Z peak by a fraction common to OS and SS. d_eta are independent
per 0.1 eta bin with a Gaussian prior of width sigma_eta. The density is evaluated on the fine grid of the signal
region and summed into the bins of each region, so sidebands can have any coarser binning.
"""

import pickle
from dataclasses import dataclass, field

import numpy as np

REGIONS = ("A", "Aside", "Apeak", "Bside", "Bpeak", "C", "Cside", "Cpeak", "Dside", "Dpeak")  # A, C: isolated tag, all mll. A, B: OS


def basis(edges, order):
    """Orthonormal polynomials on the bin centres, orders 1..order, mapped to [-1, 1] by the edges."""
    c = (edges[1:] + edges[:-1]) / 2
    t = 2 * (c - edges[0]) / (edges[-1] - edges[0]) - 1
    out = [np.ones_like(t)]
    for k in range(1, order + 1):
        v = t**k
        for u in out:
            v = v - (v @ u) / (u @ u) * u
        out.append(v / np.sqrt(np.mean(v**2)))
    return out[1:]


@dataclass
class Config:
    shape: tuple = (2, 2)  # polynomial orders in pt and uT
    shape_total: int = 2  # cap on the total degree
    shape_eta: int = 0  # number of shape terms (lowest degrees first) with an additional |eta| dependence
    eta_smooth: int = 2
    sigma_eta: float = 0.3
    charge: tuple = ()  # of "q", "q*eta", "q*pt"
    r: tuple = ()  # dependence of OS/SS beyond a constant: "pt", "ut", "abseta", "q"
    f: tuple = ()  # dependence of the tag isolation ratio beyond a constant
    mass: tuple = (1, 0, 1)  # orders in pt and uT and total degree of the logit of the sideband fraction
    sigma_f: float = np.inf  # Gaussian prior width of the f dependences beyond a constant (rms of the log over the bins)
    sigma_f0: float = np.inf  # Gaussian prior width of ln f, only for a category without the statistics to measure it
    sigma_shape: float = 1.0  # weak prior on each shape and mass-fraction coefficient (rms of the log over the bins)
    closure: bool = False  # free factor exp(k) on region A, to measure the non-closure when A is fitted
    bins: dict = field(default_factory=dict)  # region -> (eta, pt, uT, charge) bin edges as indices of the fine axes


def design(cfg, edges):
    """Fine-grid design matrices. Returns names, X per region [cells, params], log volume, prior sigmas, mass columns."""
    e, p = edges["eta"], edges["pt"]
    u = edges.get("recoUT_quantile", np.array([0.0, 1.0]))
    nq = 2 if "charge" in edges else 1
    shp = (len(e) - 1, len(p) - 1, len(u) - 1, nq)
    on = lambda v, ax: np.broadcast_to(np.reshape(v, [-1 if i == ax else 1 for i in range(4)]), shp).ravel()
    ec = (e[1:] + e[:-1]) / 2
    q = on(np.array([-1.0, 1.0]) if nq == 2 else np.zeros(1), 3)
    ab = np.abs(ec)
    ab = (ab - ab.mean()) / ab.std()
    pb, eb = basis(p, 5), basis(e, max(cfg.eta_smooth, 1))
    ub = basis(u, min(5, shp[2] - 1)) if shp[2] > 1 else []
    lin = {"pt": on(pb[0], 1), "abseta": on(ab, 0), "q": q, "pt2": on(pb[1], 1), "eta": on(eb[0], 0)}
    if ub:
        lin["ut"], lin["ut2"] = on(ub[0], 2), on(ub[1], 2)
    cols, names, sig = [np.ones(int(np.prod(shp)))], ["const"], [np.inf]
    add = lambda n, v, s=np.inf: (names.append(n), cols.append(v), sig.append(s))
    for k in range(cfg.eta_smooth):
        add(f"eta{k+1}", on(eb[k], 0), cfg.sigma_shape)
    if cfg.sigma_eta > 0:
        for i in range(shp[0]):
            add(f"d_eta{i}", on(np.eye(shp[0])[i], 0), cfg.sigma_eta)
    terms = sorted(((i, j) for i in range(cfg.shape[0] + 1) for j in range((cfg.shape[1] if ub else 0) + 1) if 0 < i + j <= cfg.shape_total), key=lambda x: (sum(x), x))
    for n, (i, j) in enumerate(terms):
        v = (on(pb[i - 1], 1) if i else 1.0) * (on(ub[j - 1], 2) if j else 1.0)
        add(f"pt{i}ut{j}", v, cfg.sigma_shape)
        if n < cfg.shape_eta:
            add(f"pt{i}ut{j}*abseta", v * lin["abseta"], cfg.sigma_shape)
    if nq == 2:
        for t in cfg.charge:
            add(t, q * (1.0 if t == "q" else lin[t.split("*")[1]]))
    nshared = len(names)
    r = [("r", 1.0)] + [(f"r_{t}", lin[t]) for t in cfg.r if t in lin and (t != "q" or nq == 2)]
    f = [("f", 1.0)] + [(f"f_{t}", lin[t]) for t in cfg.f if t in lin and (t != "q" or nq == 2)]
    ones = np.ones_like(cols[0])
    for n, v in r + f:
        names.append(n)
        sig.append(cfg.sigma_f if n.startswith("f_") else cfg.sigma_f0 if n == "f" else np.inf)
    base = np.array(cols).T
    R = np.array([v * ones for _, v in r]).T
    F = np.array([v * ones for _, v in f]).T
    X = {}
    if cfg.closure:
        names.append("k")
        sig.append(np.inf)
    for reg in REGIONS:
        X[reg] = np.hstack([base, R * (reg[0] in "AB"), F * (reg[0] in "AC")] + [ones[:, None] * (reg[0] == "A")] * cfg.closure)
    vol = on(np.diff(p) / np.diff(p).sum(), 1) / (shp[0] * shp[2] * nq)
    n_pt, n_ut, tot = cfg.mass
    mterms = [(i, j) for i in range(n_pt + 1) for j in range((n_ut if ub else 0) + 1) if i + j <= tot]
    mass = np.array([ones * (on(pb[i - 1], 1) if i else 1.0) * (on(ub[j - 1], 2) if j else 1.0) for i, j in mterms]).T
    names += [f"mass_pt{i}ut{j}" for i, j in mterms]
    sig += [np.inf] + [cfg.sigma_shape] * (len(mterms) - 1)
    return dict(names=names, X=X, logvol=np.log(vol), sigma=np.array(sig), mass=mass, shape=shp, nshared=nshared)


def shape_basis(edges, shape, eta_bins=True):
    """Shapes (unit rms) for uncertainties of a template on the fine grid: name -> array of the fine cells."""
    on = lambda v, ax: np.broadcast_to(np.reshape(v, [-1 if i == ax else 1 for i in range(4)]), shape)
    out = {}
    for ax, n in ((0, "eta"), (1, "pt"), (2, "recoUT_quantile")):
        if shape[ax] > 1:
            for k, b in enumerate(basis(edges[n], 2)):
                out[f"{n[:3]}{k+1}"] = on(b, ax)
    if shape[3] == 2:
        out["q"] = on(np.array([-1.0, 1.0]), 3)
    if eta_bins:
        out |= {f"d_eta{i}": on(np.eye(shape[0])[i], 0) for i in range(shape[0])}
    return out


def coarse_index(shape, bins):
    """Bin number of each fine cell, for edges given as indices of the fine axes."""
    idx, n = np.zeros(shape, int), 1
    for ax, ed in enumerate(bins):
        k = np.searchsorted(ed, np.arange(shape[ax]), side="right") - 1
        idx = idx * (len(ed) - 1) + k.reshape([-1 if i == ax else 1 for i in range(4)])
        n *= len(ed) - 1
    return idx.ravel(), n


class Fit:
    """Poisson fit with bin-by-bin MC statistical parameters (Barlow-Beeston lite, profiled analytically).

    data, mc: region -> fine arrays; mc additionally with the template name. norms: name -> (sigma or inf) of the
    log-normal scale of the templates; shapes: (templates, sigma) of a group with common log-normal shape uncertainties; a template belongs to the scale named in `scale_of`(region, template).
    """

    def __init__(self, cfg, edges, data, mc, norms, scale_of, regions, shapes=()):
        self.cfg, self.d, self.regions = cfg, design(cfg, edges), regions
        self.norm_names = list(norms)
        lin = {}
        if shapes:
            # remove the mean over the expected yield in region C: the shape terms carry no normalisation there
            ref = sum(mc["C" if "C" in regions else regions[0]][t][0] for t in shapes[0])
            lin = {n: b - (b * ref).sum() / ref.sum() for n, b in shape_basis(edges, self.d["shape"]).items()}
        self.lin = lin
        self.lin_names = [f"s_{n}" for n in lin]
        self.names = self.d["names"] + self.norm_names + self.lin_names
        self.sigma = np.concatenate([self.d["sigma"], [norms[n] for n in norms], [shapes[1]] * len(lin) if lin else []])
        self.nn = len(self.norm_names)
        self.nm, self.nmass = len(self.d["names"]), self.d["mass"].shape[1]
        self.idx, self.n, self.T, self.V, self.y = {}, {}, {}, {}, {}
        for r in regions:
            self.idx[r], self.n[r] = coarse_index(self.d["shape"], cfg.bins[r])
            agg = lambda x: np.bincount(self.idx[r], x.ravel(), self.n[r])
            self.y[r] = agg(data[r])
            T = np.zeros((self.n[r], len(self.norm_names)))
            fixed, var = np.zeros(self.n[r]), np.zeros(self.n[r])
            for t, (v, w) in mc[r].items():
                s = scale_of(r, t)
                if s is None:
                    fixed += agg(v)
                else:
                    T[:, self.norm_names.index(s)] += agg(v)
                var += agg(w)
            L = np.zeros((self.n[r], len(lin)))
            if lin:
                tot = sum(mc[r][t][0] for t in shapes[0] if t in mc[r])
                one = agg(tot)
                L = np.array([np.divide(agg(tot * b), one, out=np.zeros(self.n[r]), where=one > 0) for b in lin.values()]).T
                self.iscale = self.norm_names.index(scale_of(r, next(t for t in shapes[0] if t in mc[r])))
            self.T[r], self.V[r] = (T, fixed, L), var
        self.Y = np.concatenate([self.y[r] for r in regions])
        self.var = np.concatenate([self.V[r] for r in regions])

    def signal(self, th, r, fine=False):
        """2-nonprompt yields in the bins of region r (or on the fine grid) and their derivatives."""
        d = self.d
        k = self.nm - self.nmass
        s = np.exp(np.clip(d["X"][r] @ th[:k] + d["logvol"], -60, 40))
        J = d["X"][r]
        M = np.zeros((len(s), self.nmass))
        if r[1:]:
            z = 1 / (1 + np.exp(-d["mass"] @ th[k : self.nm]))
            s, M = (s * z, d["mass"] * (1 - z)[:, None]) if r[1:] == "side" else (s * (1 - z), -d["mass"] * z[:, None])
        if fine:
            return s, np.hstack([J, M])
        full = np.hstack([J, M]) * s[:, None]
        order = self._order(r)
        return np.bincount(self.idx[r], s, self.n[r]), np.add.reduceat(full[order[0]], order[1], axis=0)

    def _order(self, r):
        if not hasattr(self, "_o"):
            self._o = {}
        if r not in self._o:
            o = np.argsort(self.idx[r], kind="stable")
            self._o[r] = (o, np.searchsorted(self.idx[r][o], np.arange(self.n[r])))
        return self._o[r]

    def expect(self, th):
        mu, J, mc = [], [], []
        sc, c = np.exp(th[self.nm : self.nm + self.nn]), th[self.nm + self.nn :]
        for r in self.regions:
            s, js = self.signal(th, r)
            T, fixed, L = self.T[r]
            mu.append(s)
            # shapes: log-normal in each bin, as in rabbit
            y = T * sc
            if self.lin_names:
                y[:, self.iscale] *= np.exp(L @ c)
                L = L * y[:, [self.iscale]]
            mc.append(y.sum(1) + fixed)
            J.append(np.hstack([js, y, L]))
        return np.concatenate(mu), np.concatenate(mc), np.vstack(J)

    def nll(self, th, parts=False):
        s, m, J = self.expect(th)
        # profile the MC statistical parameter of each bin: m -> m + x, x ~ N(0, var)
        v, Y = self.var, self.Y
        tot = s + m
        b = tot - v
        mu = np.where(v > 0, (b + np.sqrt(b * b + 4 * v * Y)) / 2, tot)
        mu = np.maximum(mu, 1e-9)
        x = mu - tot
        dev = 2 * (mu - Y + np.where(Y > 0, Y * np.log(np.maximum(Y, 1e-300) / mu), 0)) + np.where(v > 0, x * x / np.where(v > 0, v, 1), 0)
        pen = np.sum((th / self.sigma) ** 2)
        if parts:
            return dev, tot, mu
        g = J.T @ (1 - Y / mu) + th / self.sigma**2
        W = 1 / (np.maximum(tot, 1e-9) + v)
        H = (J * W[:, None]).T @ J + np.diag(1 / self.sigma**2)
        return dev.sum() + pen, g, H

    def start(self):
        th = np.zeros(len(self.names))
        ex = max(sum((self.y[r] - self.T[r][0].sum(1) - self.T[r][1]).sum() for r in self.regions if r[0] in "CD"), 20)
        th[0] = np.log(ex / 2)
        return th

    def run(self, th=None, maxit=200, tol=1e-7):
        th = self.start() if th is None else th.copy()
        f, g, H = self.nll(th)
        lam = 1e-3
        for it in range(maxit):
            D = np.diag(H) + 1e-9
            step = -np.linalg.solve(H + lam * np.diag(D), g)
            step *= min(1, 2 / max(np.abs(step).max(), 1e-12))
            f2, g2, H2 = self.nll(th + step)
            if np.isfinite(f2) and f2 <= f + 1e-9:
                done = f - f2 < tol and np.abs(step).max() < 1e-3
                th, f, g, H, lam = th + step, f2, g2, H2, lam / 5
                if done:
                    break
            else:
                lam = max(lam * 5, 1e-6)
                if lam > 1e10:
                    break
        self.th, self.f = th, f
        self.edm = float(g @ np.linalg.solve(H + 1e-9 * np.eye(len(g)), g)) / 2
        self.cov = np.linalg.pinv(H, hermitian=True)
        return self

    def predict(self, region="A", weights=None):
        """Sum over groups of fine cells, weights [cells, groups]: values and covariance."""
        s, J = self.signal(self.th, region, fine=True)
        w = np.ones((len(s), 1)) if weights is None else weights
        G = w.T @ (J * s[:, None])
        return w.T @ s, G @ self.cov[: self.nm, : self.nm] @ G.T

    def err(self, name):
        i = self.names.index(name)
        return self.th[i], np.sqrt(self.cov[i, i])


def rabbit_model():
    """The rabbit ParamModel, built on request so that the numpy fitter does not import tensorflow."""
    import tensorflow as tf

    from rabbit.param_models.param_model import ParamModel

    class InsituABCD(ParamModel):
        """Yields of the pairs with two nonprompt muons in the ABCD channels of one fail category.

        --paramModel wremnants.postprocessing.insitu_abcd.InsituABCD <process> <config.pkl>

        The pickle holds cfg (Config), edges (fine axes), tag (prefix of the parameter names) and channels
        (channel name -> region). The template of the process is 1 in each bin of these channels without MC
        variance, the model returns the yield: the density on the fine grid summed into the bins of the channel.
        """

        def __init__(self, indata, process, config, **kwargs):
            super().__init__(indata)
            with open(config, "rb") as f:
                c = pickle.load(f)
            d = design(c["cfg"], c["edges"])
            self.process = list(np.asarray(indata.procs).astype(str)).index(process)
            self.nmass = d["mass"].shape[1]
            self.nX = len(d["names"]) - self.nmass
            t = lambda x: tf.constant(x, dtype=indata.dtype)
            self.logvol, self.mass, self.plans = t(d["logvol"]), t(d["mass"]), {}
            for ch, r in c["channels"].items():
                idx, n = coarse_index(d["shape"], c["cfg"].bins[r])
                size = int(np.prod([a.size for a in indata.channel_info[ch]["axes"]]))
                if size != n:
                    raise ValueError(f"Channel {ch} has {size} bins, region {r} of the configuration {n}")
                self.plans[ch] = (t(d["X"][r]), tf.constant(idx, tf.int32), n, r[1:])
            self.npoi, self.npou = 0, len(d["names"])
            self.params = np.array([f"{c['tag']}_{n}" for n in d["names"]], dtype="S")
            self.is_linear, self.allowNegativeParam = False, True
            self.prior_sigmas = np.where(np.isfinite(d["sigma"]), d["sigma"], np.nan)
            self.prior_means = np.zeros(self.npou)
            start = np.zeros(self.npou)
            start[0] = c.get("start", 0.0)
            self.xparamdefault = t(start)

        def yields(self, param, ch):
            X, idx, n, part = self.plans[ch]
            s = tf.linalg.matvec(X, param[: self.nX]) + self.logvol
            if part:
                z = tf.linalg.matvec(self.mass, param[self.nX :])
                s += tf.math.log_sigmoid(z if part == "side" else -z)
            return tf.math.unsorted_segment_sum(tf.exp(s), idx, n)

        def compute(self, param, full=False):
            out = []
            hot = tf.one_hot(self.process, self.indata.nproc, dtype=self.indata.dtype)
            for ch, info in self.indata.channel_info.items():
                if info["masked"] and not full:
                    continue
                n = int(np.prod([a.size for a in info["axes"]]))
                y = self.yields(param, ch) if ch in self.plans else tf.ones(n, self.indata.dtype)
                out.append(1.0 + (y - 1.0)[:, None] * hot[None, :])
            return tf.concat(out, axis=0)

    return InsituABCD


def __getattr__(name):
    if name == "InsituABCD":
        return globals().setdefault(name, rabbit_model())
    raise AttributeError(name)
