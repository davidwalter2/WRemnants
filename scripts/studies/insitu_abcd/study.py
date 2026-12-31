"""Model selection on the data sidebands, prediction of region A, and closure on QCD MC.

study.py select <cat>   likelihood-ratio tests of model extensions, only data regions B, C, D (never region A or QCD MC)
study.py predict <cat>  nominal configuration on data: yields, uncertainties, smallest predicted bins
study.py closure <cat>  the same configuration on QCD MC (nominal selection, and relaxed selection unweighted)
"""

import os
import pickle
import sys
from copy import deepcopy
from dataclasses import replace

import numpy as np

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from inputs import BASE

from wremnants.postprocessing.insitu_abcd import Config, Fit, coarse_index

SIDE, PEAK, ALL = [0, 1, 2, 4, 5, 6], [3], list(range(7))
SEL = {"A": (0, slice(0, 1), ALL), "Bside": (0, slice(1, 5), SIDE), "Bpeak": (0, slice(1, 5), PEAK),
       "C": (1, slice(0, 1), ALL), "Dside": (1, slice(1, 5), SIDE), "Dpeak": (1, slice(1, 5), PEAK)}
SEL |= {r + m: (SEL[r][0], SEL[r][1], x) for r in "AC" for m, x in (("side", SIDE), ("peak", PEAK))}
FULL = ("Bside", "Bpeak", "C", "Dside", "Dpeak")
SHAPE_1NP = 0.10  # each shape term of the 1-nonprompt MC (rms), and each 0.1 eta bin
SIGMA_1NP = 0.10  # normalisation of the 1-nonprompt MC per category, common to all regions

R = lambda n, s: list(range(0, n, s)) + [n]
PT2, PT3, PT4, PT6 = [0, 5, 17], [0, 3, 7, 17], [0, 3, 6, 10, 17], [0, 3, 6, 9, 12, 15, 17]
Q1 = [0, 2]  # charges merged: no charge dependence of the 2-nonprompt part is seen in the data sidebands
# C only in pt: it fixes the tag isolation ratio. Finer bins let the flexible 2-nonprompt shape absorb fluctuations
# and bias the split into 2- and 1-nonprompt pairs (pull of +0.7 in toys with 48 eta bins, +0.2 with this binning).
BINS = {
    "failHLT": {"Bside": (R(48, 2), PT3, [0, 6, 10], Q1), "Bpeak": (R(48, 1), PT6, [0, 3, 6, 10], Q1), "C": ([0, 48], PT4, [0, 10], Q1),
                "Dside": (R(48, 8), PT3, [0, 6, 10], Q1), "Dpeak": (R(48, 4), PT3, [0, 6, 10], Q1)},
    "failID": {"Bside": (R(48, 6), PT3, [0, 1], Q1), "Bpeak": (R(48, 2), PT4, [0, 1], Q1), "C": ([0, 48], PT4, [0, 1], Q1),
               "Dside": (R(48, 12), PT3, [0, 1], Q1), "Dpeak": (R(48, 8), PT3, [0, 1], Q1)},
    "failIso": {"Bside": (R(48, 12), PT2, [0, 4, 7], [0, 1]), "Bpeak": (R(48, 2), PT4, [0, 3, 5, 7], [0, 1]), "C": ([0, 48], [0, 8, 17], [0, 7], [0, 1]),
                "Dside": (R(48, 24), [0, 17], [0, 7], [0, 1]), "Dpeak": (R(48, 24), [0, 5, 17], [0, 7], [0, 1])},
}
F_TERMS = dict(f=("pt", "ut", "abseta"), sigma_f=0.2)  # the slopes seen inside the non-isolated tag region are up to 0.18
NOMINAL = {
    # result of select() (terms with p < 0.01 in the data sidebands), sigma_eta near the best evidence
    "failHLT": Config(shape=(3, 2), shape_total=3, shape_eta=4, eta_smooth=2, sigma_eta=0.1, r=("abseta",), mass=(1, 2, 3), **F_TERMS),
    "failID": Config(shape=(1, 0), shape_total=1, eta_smooth=2, sigma_eta=0.2, mass=(0, 0, 0), **F_TERMS),
    # 28 + 54 same-sign events with a non-isolated tag: the tag isolation ratio needs a prior, a factor e around 1
    "failIso": Config(shape=(1, 1), shape_total=1, eta_smooth=1, sigma_eta=0.2, mass=(0, 0, 0), sigma_f0=1.0, **F_TERMS),
}
for _c in NOMINAL:
    NOMINAL[_c].bins = BINS[_c]
    A = {"failHLT": (48, 17, 10, 2), "failID": (48, 17, 1, 2), "failIso": (48, 17, 7, 1)}[_c]
    BINS[_c]["A"] = tuple(R(n, 1) for n in A)


def cut(x, r, tag=None):
    s, t, m = SEL[r]
    return x[:, :, :, :, tag or t][..., m, s].sum((4, 5)).astype(float)


def load(cat, calibrate=False):
    z = np.load(f"{BASE}/{cat}.npz")
    z = {k: z[k] for k in z.files if not k.startswith("fold")}
    if calibrate:
        calibrate_z(z, cat)
    return z


def by_region(f):
    dev, tot, mu = f.nll(f.th, parts=True)
    i, out = 0, []
    rng = np.random.default_rng(1)
    y = rng.poisson(mu, (400, len(mu)))
    t = 2 * (mu - y + np.where(y > 0, y * np.log(np.maximum(y, 1) / mu), 0))
    for r in f.regions:
        sl = slice(i, i + f.n[r])
        out.append(f"{r} {dev[sl].sum():.0f}/{t[:, sl].sum(1).mean():.0f}")
        i += f.n[r]
    return "  deviance/expected (before subtracting parameters): " + ", ".join(out)


def edges_of(z):
    return {k[6:]: z[k] for k in z if k.startswith("edges_")}


ONE = ("W1", "Top1", "EW1", "Z1")
PROMPT = ("Z0", "W0", "Top0", "EW0")


def calibrate_z(z, cat):
    """Scale the Z MC per coarse probe cell to data in the isolated-tag OS Z peak.

    Stands in for the probe efficiency scale factors that the full in-situ fit shares between the isolated and
    non-isolated tag regions. The peak has 0.1-2% nonprompt pairs, the expected 1-nonprompt part is subtracted.
    """
    pk = lambda k: z[k][:, :, :, :, 0, 3, 0]
    bins = (R(48, 1), PT6, R(10, 2) if cat == "failHLT" else R(7, 1) if cat == "failIso" else [0, 1], BINS[cat]["A"][3])
    idx, n = coarse_index(z["data"].shape[:4], bins)
    agg = lambda x: np.bincount(idx, x.ravel(), n)
    rest = sum(agg(pk("val_" + t)) for t in ONE + PROMPT if t != "Z0")
    ratio = (agg(pk("data")) - rest) / agg(pk("val_Z0"))
    c = ratio[idx].reshape(z["data"].shape[:4] + (1, 1, 1))
    print(f"  Z calibration in {n} cells: mean {ratio.mean():.3f}, rms {ratio.std():.3f}")
    z["val_Z0"], z["var_Z0"] = z["val_Z0"] * c, z["var_Z0"] * c**2


def samples(z, regions, tag=None):
    data = {r: cut(z["data"], r, tag) for r in regions}
    mc = {r: {t: (cut(z["val_" + t], r, tag), cut(z["var_" + t], r, tag)) for t in ONE + PROMPT if "val_" + t in z} for r in regions}
    return data, mc


def scale_of(r, t):
    if t in ONE:
        return "np1"
    if t == "Z0" and r[0] == "B":
        return "Z_B"
    if t == "Z0" and r in ("Aside", "Apeak"):
        return "Z_A"
    return None


NORMS = {"np1": SIGMA_1NP, "Z_B": np.inf}


def fit_data(z, cfg, regions=FULL, tag=None, norms=NORMS):
    data, mc = samples(z, regions, tag)
    return Fit(cfg, edges_of(z), data, mc, norms, scale_of, regions, (ONE, SHAPE_1NP)).run()


def gof(f):
    """Deviance and its expectation from Poisson toys around the fitted expectation (few entries per bin)."""
    dev, tot, mu = f.nll(f.th, parts=True)
    rng = np.random.default_rng(1)
    y = rng.poisson(mu, (400, len(mu)))
    t = 2 * (mu - y + np.where(y > 0, y * np.log(np.maximum(y, 1) / mu), 0)).sum(1)
    k = np.isfinite(f.sigma).sum()
    npar = len(f.th) - k
    return dev.sum(), t.mean() - npar, t.std()


def extensions(cat, c):
    """Single steps up from configuration c."""
    ut, q = cat != "failID", cat != "failIso"
    s, t, m = c.shape, c.shape_total, c.mass
    out = {"shape pt": replace(c, shape=(s[0] + 1, s[1]), shape_total=max(t, s[0] + 1)), "eta smooth": replace(c, eta_smooth=c.eta_smooth + 1),
           "shape x |eta|": replace(c, shape_eta=c.shape_eta + (2 if ut else 1)), "mass pt": replace(c, mass=(m[0] + 1, m[1], max(m[2], m[0] + 1)))}
    if ut:
        out["shape uT"] = replace(c, shape=(s[0], s[1] + 1), shape_total=max(t, s[1] + 1))
        out["mass uT"] = replace(c, mass=(m[0], m[1] + 1, max(m[2], m[1] + 1)))
        if t < sum(s):
            out["shape degree"] = replace(c, shape_total=t + 1)
        if m[2] < m[0] + m[1]:
            out["mass degree"] = replace(c, mass=(m[0], m[1], m[2] + 1))
    if q and len(c.bins["C"][3]) == 3:
        new = [x for x in ("q", "q*eta", "q*pt") if x not in c.charge]
        if new:
            out[f"charge {new[0]}"] = replace(c, charge=(*c.charge, new[0]))
    for v in ("pt", "ut", "abseta", "q"):
        if (v == "ut" and not ut) or (v == "q" and (not q or len(c.bins["C"][3]) == 2)):
            continue
        if v not in c.r:
            out[f"OS/SS {v}"] = replace(c, r=(*c.r, v))
        if v == "q":
            out[f"tag iso {v}"] = replace(c, f=(*c.f, v))
    return out


def select(cat, pmin=0.01):
    """Forward selection: add the most significant extension until none has p < pmin."""
    from scipy.stats import chi2

    z = load(cat)
    c = replace(NOMINAL[cat], shape=(1, 1 if cat != "failID" else 0), shape_total=1, eta_smooth=1, mass=(0, 0, 0), charge=(), r=(), shape_eta=0, **F_TERMS)
    f0 = fit_data(z, c)
    while True:
        p, cv = f0.predict()
        g = gof(f0)
        print(f"{cat}: 2NLL {f0.f:.1f}, EDM {f0.edm:.0e}, deviance {g[0]:.0f} expected {g[1]:.0f} +- {g[2]:.0f}, A {p[0]:.0f} +- {cv[0,0]**.5:.0f}, np1 {f0.err('np1')[0]:+.2f} | {c.shape} {c.shape_total} xeta {c.shape_eta} eta {c.eta_smooth} q {c.charge} r {c.r} f {c.f} mass {c.mass}")
        res = []
        for n, e in extensions(cat, c).items():
            f = fit_data(z, e)
            d, k = f0.f - f.f, len(f.th) - len(f0.th)
            res.append((chi2.sf(max(d, 0), k), n, d, k, e, f))
        res.sort(key=lambda x: x[0])
        if res[0][0] > pmin:
            break
        print(f"   + {res[0][1]}: d2NLL {res[0][2]:.1f} for {res[0][3]}, p {res[0][0]:.1e}")
        c, f0 = res[0][4], res[0][5]
    print("  not selected:")
    for pv, n, d, k, e, f in res:
        p, cv = f.predict()
        print(f"    {n:16s} d2NLL {d:5.1f} for {k}, p {pv:.3f}, A {p[0]:.0f} +- {cv[0,0]**.5:.0f}")
    print(by_region(f0))
    for sg in (0.05, 0.1, 0.2, 0.3, 0.5):
        f = fit_data(z, replace(c, sigma_eta=sg))
        i = [f.names.index(f"d_eta{j}") for j in range(48)]
        _, _, H = f.nll(f.th)
        ev = f.f + np.linalg.slogdet(H + 1e-9 * np.eye(len(H)))[1] + 48 * 2 * np.log(sg)
        print(f"  sigma_eta {sg}: -2 ln evidence {ev:.1f}, rms(d_eta) {f.th[i].std():.2f}, A {f.predict()[0][0]:.0f}")


def charge(cat):
    """Charge dependence of the 2-nonprompt part, with the sideband bins split by charge."""
    if cat == "failIso":
        return
    from scipy.stats import chi2

    z = load(cat)
    c = deepcopy(NOMINAL[cat])
    c.bins = {r: (*b[:3], [0, 1, 2]) for r, b in c.bins.items()}
    f0 = fit_data(z, c)
    a0 = f0.predict()[0][0]
    for n, e in (("shape q", replace(c, charge=("q",))), ("shape q, q*eta", replace(c, charge=("q", "q*eta"))), ("shape q, q*pt", replace(c, charge=("q", "q*pt"))),
                 ("OS/SS q", replace(c, r=(*c.r, "q"))), ("tag iso ratio q", replace(c, f=(*c.f, "q"), sigma_f=0.2))):
        f = fit_data(z, e)
        k = len(f.th) - len(f0.th)
        last = [x for x in f.names if x in ("q", "q*eta", "q*pt", "r_q", "f_q")]
        print(f"{cat} {n:16s} d2NLL {f0.f-f.f:5.1f} for {k}, p {chi2.sf(max(f0.f-f.f,0),k):.3f}; " + ", ".join(f"{x} {f.err(x)[0]:+.3f} +- {f.err(x)[1]:.3f}" for x in last) + f"; A {a0:.0f} -> {f.predict()[0][0]:.0f}")
    pos, neg = [cut(z["data"], r).sum((0, 1, 2)) for r in ("Dside", "Dpeak")]
    print(f"{cat} SS non-isolated data, q-/q+: {pos + neg}")


def total(f, z):
    """2-nonprompt, 1-nonprompt and total nonprompt yield in A with uncertainties, including the correlations."""
    s, J = f.signal(f.th, "A", fine=True)
    g2, g1 = np.zeros(len(f.th)), np.zeros(len(f.th))
    g2[: f.nm] = (J * s[:, None]).sum(0)
    mc = sum(cut(z["val_" + t], "A") for t in ONE)
    i = f.names.index("np1")
    if f.lin_names:
        mc = mc * np.exp(sum(c * b for c, b in zip(f.th[f.nm + f.nn :], f.lin.values())))
        g1[f.nm + f.nn :] = [(mc * b).sum() * np.exp(f.th[i]) for b in f.lin.values()]
    n1 = g1[i] = mc.sum() * np.exp(f.th[i])
    er = lambda g: np.sqrt(g @ f.cov @ g)
    return s.sum(), er(g2), n1, er(g1), s.sum() + n1, er(g1 + g2)


def predict(cat):
    z = load(cat)
    f = fit_data(z, NOMINAL[cat])
    dev, ex, sd = gof(f)
    print(f"{cat}: deviance {dev:.0f}, expected {ex:.0f} +- {sd:.0f}, EDM {f.edm:.1e}, npar {len(f.th)}")
    s, m, _ = f.expect(f.th)
    i = 0
    for r in f.regions:
        a, b = s[i : i + f.n[r]], m[i : i + f.n[r]]
        print(f"  {r:6s} bins {f.n[r]:4d} data {f.y[r].sum():7.0f} fit {(a+b).sum():8.0f} 2NP {a.sum():7.0f} MC {b.sum():8.0f} | min expected {(a+b).min():5.1f}, 1% quantile {np.quantile(a+b, .01):5.1f}, data<5: {100*(f.y[r]<5).mean():.0f}%")
        i += f.n[r]
    for n in f.names:
        if "d_eta" not in n:
            v, e = f.err(n)
            print(f"  {n:12s} {v:+.3f} +- {e:.3f}")
    _, mc = samples(z, ("A",))
    n2, e2, n1, e1, nt, et = total(f, z)
    nz = mc["A"]["Z0"][0].sum()
    qcd = {k[4:]: cut(z[k], "A").sum() for k in z if k.startswith("val_") and k[4:] in ("QCD2", "Top2", "W2", "EW2", "Z2", "QCD1", "QCD0")}
    print(f"  A: 2NP {n2:.0f} +- {e2:.0f}, 1NP {n1:.0f} +- {e1:.0f}, total nonprompt {nt:.0f} +- {et:.0f} ({100*et/nz:.3f}% of Z={nz:.0f}); MC 2NP", {k: round(v) for k, v in qcd.items()})


def validation(cat):
    """The ABCD inside the non-isolated tag region of the data: 0.15-0.30 plays the isolated tag, > 0.30 the sideband."""
    z = load(cat)
    c = deepcopy(NOMINAL[cat])
    c.bins = c.bins | {"Aside": c.bins["Bside"], "Apeak": c.bins["Bpeak"], "Cside": c.bins["Dside"], "Cpeak": c.bins["Dpeak"]}
    regs = ("Aside", "Apeak", "Cside", "Cpeak", "Bside", "Bpeak", "Dside", "Dpeak")
    # tag isolation classes per region: 1-2 are 0.15-0.30, 3-4 are > 0.30
    data, mc = {}, {}
    for r in regs:
        d, m = samples(z, (r,), slice(1, 3) if r[0] in "AC" else slice(3, 5))
        data |= d
        mc |= m
    norms = NORMS | {"Z_A": np.inf}
    go = lambda cfg: Fit(cfg, edges_of(z), data, mc, norms, scale_of, regs, (ONE, SHAPE_1NP)).run()
    c.f = ()
    f0 = go(c)
    print(f"{cat} validation in data: 2NLL {f0.f:.1f}, ABCD relation imposed")
    for r in ("Aside", "Apeak", "Cside", "Bside", "Dside"):
        print(f"   {r}: 2NP fitted {f0.signal(f0.th, r)[0].sum():.0f}, data {f0.y[r].sum():.0f}")
    f = go(replace(c, closure=True))
    v, e = f.err("k")
    print(f"   free factor on OS: ln k = {v:+.3f} +- {e:.3f}, d2NLL {f0.f-f.f:.1f}")
    for t in ("pt", "ut", "abseta", "q"):
        if (t == "ut" and cat == "failID") or (t == "q" and cat == "failIso"):
            continue
        g = go(replace(c, f=(t,), sigma_f=np.inf))
        v, e = g.err(f"f_{t}")
        print(f"   tag iso ratio {t:7s} slope {v:+.3f} +- {e:.3f}, d2NLL {f0.f-g.f:.1f}")


def compare(name, cat, cfg, edges, data):
    """Fit B, C, D of a pure 2-nonprompt sample, predict A, compare with its A."""
    zero = {r: {} for r in FULL}
    f = Fit(cfg, edges, {r: data[r] for r in FULL}, zero, {}, lambda r, t: None, FULL).run()
    p, cv = f.predict()
    obs = data["A"].sum()
    e = np.sqrt(obs + cv[0, 0])
    print(f"{cat} {name}: events A {obs:.0f} B {data['Bside'].sum()+data['Bpeak'].sum():.0f} C {data['C'].sum():.0f} D {data['Dside'].sum()+data['Dpeak'].sum():.0f} | A predicted {p[0]:.0f} +- {cv[0,0]**.5:.0f}, observed/predicted {obs/p[0]:.2f} +- {e/p[0]:.2f} ({(obs-p[0])/e:+.1f} sigma)")
    shp = f.d["shape"]
    from scipy.stats import chi2

    for ax, nm, ed in ((0, "eta", R(48, 8)), (1, "pt", PT4), (2, "uT", [0, 3, 5, 7, shp[2]] if shp[2] > 1 else None), (3, "charge", [0, 1, 2] if shp[3] > 1 else None)):
        if ed is None:
            continue
        idx, n = coarse_index(shp, [ed if i == ax else [0, shp[i]] for i in range(4)])
        W = np.eye(n)[idx]
        q, cq = f.predict(weights=W)
        o = W.T @ data["A"].ravel()
        # shape only: normalise the prediction to the observed total
        sc = o.sum() / q.sum()
        u = np.eye(n) - np.outer(q / q.sum(), np.ones(n))
        C = u @ (np.diag(q * sc) + sc**2 * cq) @ u.T
        d = o - sc * q
        x2 = d @ np.linalg.pinv(C, rcond=1e-6, hermitian=True) @ d
        print(f"    shape in {nm:6s}: chi2 {x2:.1f}/{n-1}, p {chi2.sf(x2, n-1):.2f}; observed/predicted (normalised) " + " ".join(f"{a:.2f}" for a in o / (sc * q)))
    return f


def closure(cat):
    z = load(cat)
    val = {r: cut(z["val_QCD2"], r) for r in SEL}
    var = {r: cut(z["var_QCD2"], r) for r in SEL}
    k = sum(v.sum() for v in val.values()) / sum(v.sum() for v in var.values())
    data = {r: np.maximum(val[r], 0) * k for r in SEL}
    compare("QCD MC, analysis selection (scaled to effective events)", cat, NOMINAL[cat], edges_of(z), data)
    h = pickle.load(open(f"{BASE}/relaxed/relaxed.pkl", "rb"))
    # eta pt ut charge ss tagIso peak probeIso tagTrig probeTrig probeID
    v = h.values().sum((8, 9))
    v = {"failHLT": lambda: v[..., 1].sum(-1), "failID": lambda: v[..., 0].sum(-1), "failIso": lambda: v[..., 1:, 1].sum(-1)}[cat]()
    e = edges_of(z)
    c = deepcopy(NOMINAL[cat])
    if cat == "failID":
        v = v.sum(2, keepdims=True)
    if cat == "failIso":
        v = v.sum(3, keepdims=True)
        e["recoUT_quantile"] = h.axes["ut"].edges  # 10 quantiles of the failHLT definition
        c.bins = {r: (b[0], b[1], [0, 10] if len(b[2]) == 2 else [0, 5, 10] if len(b[2]) == 3 else R(10, 2), b[3]) for r, b in c.bins.items()}
    pick = {"A": (0, slice(0, 1), slice(0, 2)), "C": (1, slice(0, 1), slice(0, 2))}
    for r, s in (("B", 0), ("D", 1)):
        pick |= {r + "side": (s, slice(1, 3), slice(0, 1)), r + "peak": (s, slice(1, 3), slice(1, 2))}
    compare("QCD MC, no trigger requirement, unweighted", cat, c, e, {r: v[:, :, :, :, s, t, m].sum((4, 5)) for r, (s, t, m) in pick.items()})


def toys(cat, n=100, f=None, z=None):
    """Poisson toys around the fit to data, constrained parameters drawn from their priors: bias and coverage in A."""
    z = load(cat) if z is None else z
    f = fit_data(z, NOMINAL[cat]) if f is None else f
    rng = np.random.default_rng(5)
    draw = f.sigma < 0.9
    out = []
    for _ in range(n):
        h, g = deepcopy(f), deepcopy(f)
        h.th[draw] = rng.normal(size=draw.sum()) * f.sigma[draw]
        s, m, _ = f.expect(h.th)
        g.Y = rng.poisson(np.maximum(s + m + rng.normal(size=len(m)) * np.sqrt(f.var), 1e-6)).astype(float)
        g.run(f.th)
        t, q = total(h, z), total(g, z)
        out.append((q[0] / t[0], np.log(q[0] / t[0]) / (q[1] / q[0]), q[4] / t[4], (q[4] - t[4]) / q[5], g.edm))
    o = np.array(out)
    ms = lambda x: f"{np.median(x):+.2f} (68% half-width {np.diff(np.quantile(x, [.16, .84]))[0]/2:.2f})"
    print(f"{cat} {n} toys: 2NP ratio median {np.median(o[:,0]):.2f}, pull of ln {ms(o[:,1])}; total nonprompt ratio {np.median(o[:,2]):.3f}, pull {ms(o[:,3])}; not converged {(o[:,4]>1e-3).sum()}")


if __name__ == "__main__":
    globals()[sys.argv[1]](sys.argv[2])
