#!/usr/bin/env python3
"""Conditional Gaussian-mixture density (mixture density network) for the muon curvature response.

Target: the MARGINAL density of the analysis-level response q = (q/p)_reco / (q/p)_gen of a
generator-matched muon, given the generated muon (no angular residuals: conditioning on the
fitted angles narrows the curvature density and makes the variation weights noisier).

    t = (q - 1) / s0(genpt, |geneta|, class)
    f(q) = 1/(s0 Z) sum_k pi_k N(t; mu_k, sigma_k),   Z = sum_k pi_k [Phi(t_hi) - Phi(t_lo)]

s0 is a fixed robust width (68 % half-width of q in coarse cells of the training data,
smoothed, bilinear in (log genpt, |geneta|)) so that t is O(1) everywhere. Z normalises the
density on the training window q in [qlo, qhi] (the training selection |q - 1| < 0.5; the table
grid is the same window), i.e. the likelihood is the truncated one. pi, mu, sigma come from an
MLP (smooth activation) of

    (log genpt, geneta, gencharge, pixel class [npix > 0], tau source).

F, f, f', f'' are analytic (sums of Gaussians and their CDFs), C-infinity in q: what the exact
resolution formula delta f = 1/2 d2/dq2 [D f] needs. Rational-quadratic splines are not used
(their second derivative has kinks).

Monitored every epoch on the held-out muons (10 % by event number), in cells of
(genpt, |geneta|, class): the normalisation identities of the variation weights
    N1 = s <f'/f>,  N2 = s^2 <f''/f>   (s = 68 % half-width of the cell),
which vanish for the true density (up to the boundary terms f(qhi)-f(qlo) of the window).

Inputs: npz shards, either the full training set (keys genpt, geneta, gencharge, npix, source,
qopr_nom, mediumid, isglobal, pfreliso04, dxybs, event, ...) or the per-file Z inputs of the
flow study (gen_pt, pt, eta, charge, n_pixel_hits, muon_source, object_mask, event).
Selection: mediumid, isglobal, pfreliso04 < 0.15, |dxybs| < 0.05, |q - 1| < 0.5. Rows are
unweighted (|generator weight| = 1 for these samples).

Run (inside the WRemnants container on a GPU worker):
  python train_muon_response_mdn.py --inputs '<dir>/*.npz' --cache <dir>/cache.npz --out <dir>/model
"""

import argparse
import glob
import json
import math
import os
import time

import numpy as np

QLO, QHI = 0.5, 1.5
HOLDOUT_MOD, HOLDOUT_KEY = 10, 7
TAU_SOURCE = 15  # genPartFlav of a muon from a tau decay
LOGPT_REF = math.log(40.0)

# monitoring cells
MON_PT = np.array([10.0, 20.0, 25.0, 30.0, 35.0, 40.0, 45.0, 50.0, 60.0, 100.0])
MON_ETA = np.array([0.0, 0.4, 0.8, 1.2, 1.6, 2.0, 2.4])

# s0 cells
S0_LOGPT = np.log(np.geomspace(3.0, 300.0, 31))
S0_ETA = np.linspace(0.0, 2.5, 26)

# pixel-less fraction histogram (prompt muons): pT bins centred on the table nodes 10..100
FR_PT = np.arange(9.0, 101.0 + 1e-9, 2.0)
FR_ETA = np.linspace(-2.4, 2.4, 49)


# ------------------------------------------------------------------ data
def load_shard(fn):
    d = np.load(fn, allow_pickle=False)
    k = set(d.files)
    if "genpt" in k:
        genpt, geneta, gq = (
            d["genpt"].astype(np.float64),
            d["geneta"].astype(np.float64),
            d["gencharge"].astype(np.int8),
        )
        q = d["qopr_nom"].astype(np.float64)
        sel = (
            (d["mediumid"] != 0)
            & (d["isglobal"] != 0)
            & (d["pfreliso04"] < 0.15)
            & (np.abs(d["dxybs"]) < 0.05)
        )
        npix, src, ev = d["npix"], d["source"], d["event"]
        proc = (
            d["proc"].astype(np.int8) if "proc" in k else np.full(len(q), -1, np.int8)
        )
    elif "gen_pt" in k:  # flow-study Z inputs
        genpt, geneta, gq = (
            d["gen_pt"].astype(np.float64),
            d["gen_eta"].astype(np.float64),
            d["gen_charge"].astype(np.int8),
        )
        pt, eta, ch = (
            d["pt"].astype(np.float64),
            d["eta"].astype(np.float64),
            d["charge"].astype(np.float64),
        )
        q = (ch / (pt * np.cosh(eta))) / (gq / (genpt * np.cosh(geneta)))
        sel = d["object_mask"] != 0
        npix, src, ev = d["n_pixel_hits"], d["muon_source"], d["event"]
        proc = np.full(len(q), 2, np.int8)
    else:
        raise RuntimeError(f"unknown shard format {fn}: {sorted(k)[:10]}")
    sel &= np.isfinite(q) & (np.abs(q - 1.0) < 0.5) & np.isfinite(genpt) & (genpt > 0)
    out = dict(
        genpt=genpt[sel].astype(np.float32),
        geneta=geneta[sel].astype(np.float32),
        gq=gq[sel],
        cls=(npix[sel] > 0).astype(np.int8),
        tau=(src[sel] == TAU_SOURCE).astype(np.int8),
        q=q[sel].astype(np.float32),
        hold=((ev[sel].astype(np.uint64) % np.uint64(HOLDOUT_MOD)) == HOLDOUT_KEY),
        proc=proc[sel],
    )
    return out, int(len(sel))


def pack(o):
    """compact per-muon record: genpt, geneta, q (float32) and flags (bit 0 charge > 0, 1 pixel hit, 2 tau, 3 held out)"""
    flags = (
        (o["gq"] > 0).astype(np.uint8)
        | (o["cls"].astype(np.uint8) << 1)
        | (o["tau"].astype(np.uint8) << 2)
        | (o["hold"].astype(np.uint8) << 3)
    )
    return dict(genpt=o["genpt"], geneta=o["geneta"], q=o["q"], flags=flags)


def unpack_flags(flags):
    gq = np.where(flags & 1, 1, -1).astype(np.int8)
    return (
        gq,
        ((flags >> 1) & 1).astype(np.int8),
        ((flags >> 2) & 1).astype(np.int8),
        ((flags >> 3) & 1).astype(bool),
    )


def prepare_one(job):
    """select one shard and write its compact record (skipped if it exists)"""
    fn, cachedir = job
    out = os.path.join(cachedir, os.path.basename(fn).replace(".npz", "") + ".mdn.npz")
    if not os.path.exists(out):
        o, n = load_shard(fn)
        procs, cnt = np.unique(o["proc"], return_counts=True)
        tmp = out + f".{os.getpid()}.tmp.npz"
        np.savez(tmp, nrows=np.int64(n), procs=procs, proc_counts=cnt, **pack(o))
        os.replace(tmp, out)
    return out


def load_all(files, cachedir, nproc=8):
    """per-shard compact records (made if missing), concatenated in host memory"""
    from concurrent.futures import ProcessPoolExecutor

    os.makedirs(cachedir, exist_ok=True)
    t0 = time.time()
    with ProcessPoolExecutor(nproc) as ex:
        recs = list(ex.map(prepare_one, [(f, cachedir) for f in files]))
    print(f"{len(recs)} compact shards ready, {time.time() - t0:.0f} s", flush=True)
    sizes, nrows, pc = [], 0, {}
    for r in recs:
        with np.load(r) as z:
            sizes.append(len(z["q"]))
            nrows += int(z["nrows"])
            for p, c in zip(z["procs"], z["proc_counts"]):
                pc[int(p)] = pc.get(int(p), 0) + int(c)
    ntot = int(np.sum(sizes))
    d = {
        k: np.empty(ntot, dt)
        for k, dt in (
            ("genpt", np.float32),
            ("geneta", np.float32),
            ("q", np.float32),
            ("flags", np.uint8),
        )
    }
    pos = 0
    for i, r in enumerate(recs):
        with np.load(r) as z:
            n = sizes[i]
            for k in d:
                d[k][pos : pos + n] = z[k]
            pos += n
        if i % 100 == 0:
            print(f"  loaded {i + 1}/{len(recs)}, {time.time() - t0:.0f} s", flush=True)
    print(
        f"{len(files)} shards: {nrows} rows, {ntot} selected ({d['genpt'].nbytes * 3 / 1e9 + ntot / 1e9:.1f} GB); per proc {pc}",
        flush=True,
    )
    return d, nrows, pc


# ------------------------------------------------------------------ fixed width s0
def robust_width_grid(d, min_count=300):
    """68 % half-width of q in cells of (log genpt, |geneta|) per class; a sparse cell takes the
    width of the finest coarsening (2^l x 2^l blocks of cells) with enough muons; then log s0 is smoothed
    """
    lp, ae = np.log(d["genpt"].astype(np.float64)), np.abs(
        d["geneta"].astype(np.float64)
    )
    npt, neta = len(S0_LOGPT) - 1, len(S0_ETA) - 1
    ip = np.clip(np.digitize(lp, S0_LOGPT) - 1, 0, npt - 1)
    ie = np.clip(np.digitize(ae, S0_ETA) - 1, 0, neta - 1)
    rng = np.random.default_rng(1)
    grid = np.full((2, npt, neta), np.nan)
    for c in (0, 1):
        mc = d["cls"] == c
        qq_all = d["q"][mc].astype(np.float64)
        for lev in range(8):
            if np.isfinite(grid[c]).all():
                break
            f = 2**lev
            bp, be = ip[mc] // f, ie[mc] // f
            nbe = (neta + f - 1) // f
            idx = bp * nbe + be
            order = np.argsort(idx, kind="stable")
            idx_s, qq = idx[order], qq_all[order]
            nb = ((npt + f - 1) // f) * nbe
            bounds = np.searchsorted(idx_s, np.arange(nb + 1))
            for j in range(nb):
                lo, hi = bounds[j], bounds[j + 1]
                if hi - lo < min_count:
                    continue
                x = qq[lo:hi]
                if len(x) > 200000:
                    x = rng.choice(x, 200000, replace=False)
                q16, q84 = np.quantile(x, [0.16, 0.84])
                sp, se = slice((j // nbe) * f, (j // nbe + 1) * f), slice(
                    (j % nbe) * f, (j % nbe + 1) * f
                )
                blk = grid[c, sp, se]
                blk[~np.isfinite(blk)] = 0.5 * (q84 - q16)
        if not np.isfinite(grid[c]).all():
            raise RuntimeError(f"too few muons of class {c} for the s0 grid")
        lg = np.log(grid[c])
        pad = np.pad(lg, 1, mode="edge")
        sm = (
            sum(
                pad[1 + a : 1 + a + npt, 1 + b : 1 + b + neta] * w
                for a, b, w in [(-1, 0, 1), (1, 0, 1), (0, -1, 1), (0, 1, 1), (0, 0, 4)]
            )
            / 8.0
        )
        grid[c] = np.exp(sm)
    return grid


def s0_eval(torch, grid_t, logpt, abseta, cls):
    """bilinear in (log pt, |eta|) on the cell centres, clamped"""
    cp = torch.as_tensor(
        0.5 * (S0_LOGPT[1:] + S0_LOGPT[:-1]), dtype=logpt.dtype, device=logpt.device
    )
    ce = torch.as_tensor(
        0.5 * (S0_ETA[1:] + S0_ETA[:-1]), dtype=logpt.dtype, device=logpt.device
    )
    x = torch.clamp(logpt, cp[0], cp[-1])
    y = torch.clamp(abseta, ce[0], ce[-1])
    i = torch.clamp(
        torch.searchsorted(cp, x.contiguous(), right=True) - 1, 0, len(cp) - 2
    )
    j = torch.clamp(
        torch.searchsorted(ce, y.contiguous(), right=True) - 1, 0, len(ce) - 2
    )
    fx = (x - cp[i]) / (cp[i + 1] - cp[i])
    fy = (y - ce[j]) / (ce[j + 1] - ce[j])
    g = grid_t.to(logpt.dtype)
    c = cls.long()
    return (
        (1 - fx) * (1 - fy) * g[c, i, j]
        + fx * (1 - fy) * g[c, i + 1, j]
        + (1 - fx) * fy * g[c, i, j + 1]
        + fx * fy * g[c, i + 1, j + 1]
    )


# ------------------------------------------------------------------ model
def build_model(torch, K=16, hidden=256, layers=4, nfourier=0):
    nn = torch.nn

    class MDN(nn.Module):
        def __init__(self):
            super().__init__()
            self.K = K
            self.nfourier = nfourier
            mods, nin = [], 5 + 2 * nfourier
            for _ in range(layers):
                mods += [nn.Linear(nin, hidden), nn.SiLU()]
                nin = hidden
            self.body = nn.Sequential(*mods)
            self.head = nn.Linear(hidden, 3 * K)
            with torch.no_grad():
                self.head.weight.mul_(0.01)
                b = self.head.bias
                b.zero_()
                b[K : 2 * K] = torch.linspace(-1.5, 1.5, K)  # means in t
                b[2 * K :] = torch.linspace(-0.5, 1.5, K)  # log widths: core to tails

        def forward(self, x):
            if self.nfourier:
                k = torch.arange(1, self.nfourier + 1, dtype=x.dtype, device=x.device)
                ph = (
                    x[:, 1:2] * (1.2 * math.pi / 2.4) * k
                )  # geneta in units of the half range
                x = torch.cat([x, torch.sin(ph), torch.cos(ph)], dim=-1)
            h = self.head(self.body(x))
            logit, mu, raw = (
                h[:, : self.K],
                h[:, self.K : 2 * self.K],
                h[:, 2 * self.K :],
            )
            logsig = 6.0 * torch.tanh(raw / 6.0)  # sigma in [e^-6, e^6] in units of s0
            mu = 30.0 * torch.tanh(mu / 30.0)  # means within +-30 s0
            return torch.log_softmax(logit, dim=-1), mu, logsig

    return MDN()


def features(torch, genpt, geneta, gq, cls, tau):
    return torch.stack(
        [
            torch.log(genpt) - LOGPT_REF,
            geneta / 1.2,
            gq.to(genpt.dtype),
            cls.to(genpt.dtype),
            tau.to(genpt.dtype),
        ],
        dim=-1,
    )


def mixture_terms(torch, logpi, mu, logsig, t):
    """per-component log weight * pdf, z, sigma for t [N] (broadcast to [N, K])"""
    sig = torch.exp(logsig)
    z = (t[:, None] - mu) / sig
    logc = logpi - 0.5 * z * z - logsig - 0.5 * math.log(2 * math.pi)
    return logc, z, sig


def log_norm(torch, logpi, mu, logsig, tlo, thi):
    """log of the mixture mass inside the window, in float64 (the difference of two CDFs)"""
    dt = torch.float64
    sig = torch.exp(logsig.to(dt))
    m = mu.to(dt)
    P = torch.special.ndtr((thi.to(dt)[:, None] - m) / sig) - torch.special.ndtr(
        (tlo.to(dt)[:, None] - m) / sig
    )
    z = (torch.exp(logpi.to(dt)) * P).sum(-1).clamp_min(1e-300)
    return torch.log(z).to(logpi.dtype)


def eval_batch(torch, model, grid_t, b, want_derivs=False):
    """log f(q) (truncated, in q) and optionally s f'/f, s^2 f''/f with s = s0"""
    s0 = s0_eval(torch, grid_t, torch.log(b["genpt"]), torch.abs(b["geneta"]), b["cls"])
    x = features(torch, b["genpt"], b["geneta"], b["gq"], b["cls"], b["tau"])
    logpi, mu, logsig = model(x)
    t = (b["q"] - 1.0) / s0
    logc, z, sig = mixture_terms(torch, logpi, mu, logsig, t)
    lse = torch.logsumexp(logc, dim=-1)
    lz = log_norm(torch, logpi, mu, logsig, (QLO - 1.0) / s0, (QHI - 1.0) / s0)
    logf = lse - torch.log(s0) - lz
    if not want_derivs:
        return logf, None, None, s0
    r = torch.exp(logc - lse[:, None])
    d1 = (r * (-z / sig)).sum(-1)  # s0 f'/f
    d2 = (r * (z * z - 1.0) / (sig * sig)).sum(-1)  # s0^2 f''/f
    return logf, d1, d2, s0


# ------------------------------------------------------------------ monitoring
def mon_cells(genpt, geneta, cls):
    ip = np.digitize(genpt, MON_PT) - 1
    ie = np.digitize(np.abs(geneta), MON_ETA) - 1
    ok = (ip >= 0) & (ip < len(MON_PT) - 1) & (ie >= 0) & (ie < len(MON_ETA) - 1)
    cell = (cls.astype(np.int64) * (len(MON_PT) - 1) + ip) * (len(MON_ETA) - 1) + ie
    return np.where(ok, cell, -1)


def cell_widths(q, cell, ncell):
    w = np.full(ncell, np.nan)
    n = np.zeros(ncell)
    order = np.argsort(cell, kind="stable")
    cs, qs = cell[order], q[order]
    bnd = np.searchsorted(cs, np.arange(-1, ncell + 1))
    for c in range(ncell):
        a, b = bnd[c + 1], bnd[c + 2]
        n[c] = b - a
        if b - a >= 100:
            q16, q84 = np.quantile(qs[a:b], [0.16, 0.84])
            w[c] = 0.5 * (q84 - q16)
    return w, n


def summarize_identities(acc):
    """acc: [ncell, 5] sums of (1, n1, n1^2, n2, n2^2) with n1 = s f'/f, n2 = s^2 f''/f (s = cell width)"""
    out = {}
    npc = (len(MON_PT) - 1) * (len(MON_ETA) - 1)
    for c, name in enumerate(("nopix", "pix")):
        a = acc[c * npc : (c + 1) * npc]
        n = a[:, 0]
        ok = n >= 100
        if not ok.any():
            continue
        a, n = a[ok], n[ok]
        m1, m2 = a[:, 1] / n, a[:, 3] / n
        e1 = np.sqrt(np.maximum(a[:, 2] / n - m1**2, 0) / n)
        e2 = np.sqrt(np.maximum(a[:, 4] / n - m2**2, 0) / n)
        out[name] = dict(
            ncell=int(ok.sum()),
            nmu=int(n.sum()),
            N1_mean=float(np.average(m1, weights=n)),
            N1_rms=float(np.sqrt(np.average(m1**2, weights=n))),
            N1_maxabs=float(np.abs(m1).max()),
            N1_chi2ndf=float(np.mean((m1 / e1) ** 2)),
            N2_mean=float(np.average(m2, weights=n)),
            N2_rms=float(np.sqrt(np.average(m2**2, weights=n))),
            N2_maxabs=float(np.abs(m2).max()),
            N2_chi2ndf=float(np.mean((m2 / e2) ** 2)),
            stat_N1=float(np.sqrt(np.average(e1**2, weights=n))),
            stat_N2=float(np.sqrt(np.average(e2**2, weights=n))),
        )
    return out


# ------------------------------------------------------------------ main
def parse_args():
    p = argparse.ArgumentParser(
        description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter
    )
    p.add_argument(
        "--inputs", nargs="+", required=True, help="npz shards (globs allowed)"
    )
    p.add_argument(
        "--cacheDir",
        required=True,
        help="directory of the compact per-shard records (made if missing)",
    )
    p.add_argument(
        "--prepareOnly", action="store_true", help="only make the compact records"
    )
    p.add_argument("--out", default=None)
    p.add_argument("--K", type=int, default=16)
    p.add_argument("--hidden", type=int, default=256)
    p.add_argument("--layers", type=int, default=4)
    p.add_argument(
        "--etaFourier",
        type=int,
        default=24,
        help="add sin/cos of k pi eta/2.4, k = 1..N, to the inputs",
    )
    p.add_argument("--epochs", type=int, default=10)
    p.add_argument("--batch", type=int, default=65536)
    p.add_argument("--lr", type=float, default=2e-3)
    p.add_argument("--wd", type=float, default=0.0)
    p.add_argument(
        "--chunkRows",
        type=int,
        default=32 * 1024 * 1024,
        help="rows moved to the GPU and shuffled together",
    )
    p.add_argument(
        "--blockRows",
        type=int,
        default=1 << 22,
        help="contiguous rows per block of a chunk (chunk = random blocks)",
    )
    p.add_argument(
        "--maxRows",
        type=int,
        default=0,
        help="use at most this many training rows (0: all)",
    )
    p.add_argument(
        "--maxHeld",
        type=int,
        default=0,
        help="use at most this many held-out rows (0: all)",
    )
    p.add_argument("--device", default="cuda")
    p.add_argument("--nproc", type=int, default=8)
    p.add_argument("--seed", type=int, default=42)
    return p.parse_args()


def main():
    args = parse_args()
    files = sorted(set(sum((glob.glob(g) for g in args.inputs), [])))
    files = [f for f in files if not f.endswith(".tmp.npz")]
    # shards of a directory with a manifest: only the finished ones it lists
    keep, manifests = [], {}
    for f in files:
        man = os.path.join(os.path.dirname(f), "manifest.json")
        if os.path.exists(man):
            if man not in manifests:
                with open(man) as fm:
                    manifests[man] = set(json.load(fm).get("shards", {}))
            if os.path.basename(f) not in manifests[man]:
                continue
        keep.append(f)
    if len(keep) < len(files):
        print(
            f"{len(files) - len(keep)} shards not (yet) in their manifest are skipped",
            flush=True,
        )
    files = keep
    d, nrows_raw, proc_counts = load_all(files, args.cacheDir, args.nproc)
    if args.prepareOnly:
        return
    import torch

    torch.manual_seed(args.seed)
    rng = np.random.default_rng(args.seed)
    os.makedirs(args.out, exist_ok=True)

    hold = (d["flags"] & 8) != 0
    itr, iva = np.flatnonzero(~hold), np.flatnonzero(hold)
    del hold
    if args.maxRows and args.maxRows < len(itr):
        itr = np.sort(rng.choice(itr, args.maxRows, replace=False))
    if args.maxHeld and args.maxHeld < len(iva):
        iva = np.sort(rng.choice(iva, args.maxHeld, replace=False))
    TR = {k: v[itr] for k, v in d.items()}
    VA = {k: v[iva] for k, v in d.items()}
    del d, itr, iva
    ntr, nva = len(TR["q"]), len(VA["q"])
    gq_tr, cls_tr, tau_tr, _ = unpack_flags(TR["flags"])
    print(
        f"training {ntr}, held out {nva}; pixel-less fraction {1 - cls_tr.mean():.4f}, tau fraction {tau_tr.mean():.4f}",
        flush=True,
    )

    # fixed width s0 from (a subsample of) the training muons
    sub = rng.choice(ntr, min(ntr, 50_000_000), replace=False)
    grid = robust_width_grid(
        dict(
            genpt=TR["genpt"][sub],
            geneta=TR["geneta"][sub],
            cls=cls_tr[sub],
            q=TR["q"][sub],
        )
    )
    del sub
    print(
        "s0 grid at 40 GeV, |eta| 0.05/1.05/2.05: nopix %s, pix %s"
        % tuple(
            np.round(
                grid[c, np.searchsorted(S0_LOGPT, math.log(40.0)) - 1, [0, 10, 20]], 4
            )
            for c in (0, 1)
        ),
        flush=True,
    )

    # pixel-less fraction of prompt muons in (pT node, eta bin, charge), all muons
    hargs = dict(bins=[FR_PT, FR_ETA, [-2, 0, 2]])
    cnt_all = np.zeros((len(FR_PT) - 1, len(FR_ETA) - 1, 2))
    cnt_nopix = np.zeros_like(cnt_all)
    for X in (TR, VA):
        gq, cl, ta, _ = unpack_flags(X["flags"])
        for a in range(0, len(gq), 1 << 26):
            sl = slice(a, a + (1 << 26))
            pr = ta[sl] == 0
            pts = np.stack([X["genpt"][sl][pr], X["geneta"][sl][pr], gq[sl][pr]], -1)
            cnt_all += np.histogramdd(pts, **hargs)[0]
            cnt_nopix += np.histogramdd(pts[cl[sl][pr] == 0], **hargs)[0]
    del gq_tr, cls_tr, tau_tr

    # held-out monitoring cells and their widths
    gq_va, cls_va, tau_va, _ = unpack_flags(VA["flags"])
    ncell = 2 * (len(MON_PT) - 1) * (len(MON_ETA) - 1)
    vcell = mon_cells(VA["genpt"], VA["geneta"], cls_va)
    ws = rng.choice(nva, min(nva, 30_000_000), replace=False)
    widths, _ = cell_widths(VA["q"][ws], vcell[ws], ncell)
    del ws

    dev = torch.device(args.device)
    torch.backends.cuda.matmul.allow_tf32 = False
    grid_t = torch.from_numpy(grid).to(dev, torch.float32)
    widths_t = torch.from_numpy(np.nan_to_num(widths, nan=0.0)).to(dev, torch.float32)

    def to_dev(X, sl, cell=None):
        g = {
            k: torch.from_numpy(np.ascontiguousarray(X[k][sl])).to(
                dev, non_blocking=True
            )
            for k in ("genpt", "geneta", "q", "flags")
        }
        fl = g.pop("flags").to(torch.int16)
        g["gq"] = torch.where((fl & 1) != 0, 1, -1).to(torch.int8)
        g["cls"] = ((fl >> 1) & 1).to(torch.int8)
        g["tau"] = ((fl >> 2) & 1).to(torch.int8)
        if cell is not None:
            g["cell"] = torch.from_numpy(cell[sl]).to(dev)
        return g

    model = build_model(torch, args.K, args.hidden, args.layers, args.etaFourier).to(
        dev
    )
    opt = torch.optim.AdamW(model.parameters(), lr=args.lr, weight_decay=args.wd)
    steps_per_epoch = max(1, ntr // args.batch)
    total = steps_per_epoch * args.epochs
    sched = torch.optim.lr_scheduler.OneCycleLR(
        opt,
        max_lr=args.lr,
        total_steps=total + 10,
        pct_start=0.03,
        final_div_factor=100.0,
    )
    nblk = (ntr + args.blockRows - 1) // args.blockRows
    blk_per_chunk = max(1, args.chunkRows // args.blockRows)

    def validate():
        model.eval()
        acc = torch.zeros(ncell, 5, dtype=torch.float64, device=dev)
        nll = torch.zeros(2, dtype=torch.float64, device=dev)
        nn_ = torch.zeros(2, dtype=torch.float64, device=dev)
        with torch.no_grad():
            for a in range(0, nva, 1 << 21):
                b = to_dev(VA, slice(a, min(a + (1 << 21), nva)), vcell)
                logf, d1, d2, s0 = eval_batch(torch, model, grid_t, b, True)
                c = b["cls"].long()
                nll.index_add_(0, c, -logf.double())
                nn_.index_add_(0, c, torch.ones_like(logf, dtype=torch.float64))
                cell = b["cell"]
                ok = cell >= 0
                k = widths_t[cell.clamp_min(0)] / s0
                n1, n2 = k * d1, k * k * d2
                vals = torch.stack(
                    [torch.ones_like(d1), n1, n1 * n1, n2, n2 * n2], -1
                ).double()[ok]
                acc.index_add_(0, cell[ok], vals)
        model.train()
        nll_c = (nll / nn_.clamp_min(1)).cpu().numpy()
        return (
            float(nll.sum() / nn_.sum()),
            nll_c,
            summarize_identities(acc.cpu().numpy()),
        )

    log = []
    v0 = validate()
    print(f"epoch 0: held-out NLL {v0[0]:.5f}", flush=True)
    best = (math.inf, None)
    t0 = time.time()
    step = 0
    nbad = 0
    for ep in range(1, args.epochs + 1):
        order = rng.permutation(nblk)
        run, nrun, done = 0.0, 0, 0
        for c0 in range(0, nblk, blk_per_chunk):
            blks = order[c0 : c0 + blk_per_chunk]
            idx = np.concatenate(
                [
                    np.arange(b * args.blockRows, min((b + 1) * args.blockRows, ntr))
                    for b in blks
                ]
            )
            C = to_dev(TR, idx)
            n = len(idx)
            perm = torch.randperm(n, device=dev)
            for s in range(n // args.batch):
                if step >= total:
                    break
                b = {
                    k: v[perm[s * args.batch : (s + 1) * args.batch]]
                    for k, v in C.items()
                }
                logf, _, _, _ = eval_batch(torch, model, grid_t, b)
                loss = -logf.mean()
                opt.zero_grad(set_to_none=True)
                loss.backward()
                gn = torch.nn.utils.clip_grad_norm_(model.parameters(), 10.0)
                if not (torch.isfinite(loss) and torch.isfinite(gn)):
                    nbad += 1
                    bad = ~torch.isfinite(logf)
                    print(
                        f"  non-finite step {step} (loss {float(loss)}, grad norm {float(gn)}): {int(bad.sum())} rows,"
                        f" e.g. genpt {b['genpt'][bad][:3].tolist()} geneta {b['geneta'][bad][:3].tolist()} q {b['q'][bad][:3].tolist()}",
                        flush=True,
                    )
                    if nbad > 20:
                        raise RuntimeError("too many non-finite steps")
                    opt.zero_grad(set_to_none=True)
                    sched.step()
                    step += 1
                    continue
                opt.step()
                sched.step()
                step += 1
                if s % 50 == 0:
                    run += float(loss.detach())
                    nrun += 1
            done += n
            del C, perm
        vl, vlc, ident = validate()
        rec = dict(
            epoch=ep,
            train_nll=run / max(nrun, 1),
            val_nll=vl,
            val_nll_nopix=float(vlc[0]),
            val_nll_pix=float(vlc[1]),
            identities=ident,
            time=time.time() - t0,
            lr=sched.get_last_lr()[0],
        )
        log.append(rec)
        msg = f"epoch {ep}: train {rec['train_nll']:.5f} held-out {vl:.5f} (nopix {vlc[0]:.4f}, pix {vlc[1]:.5f}), {rec['time']:.0f} s"
        for c, r in ident.items():
            msg += f"\n   {c:5s}: N1 mean {r['N1_mean']:+.4f} rms {r['N1_rms']:.4f} (stat {r['stat_N1']:.4f}, chi2/n {r['N1_chi2ndf']:.2f})   N2 mean {r['N2_mean']:+.4f} rms {r['N2_rms']:.4f} (stat {r['stat_N2']:.4f}, chi2/n {r['N2_chi2ndf']:.2f})"
        print(msg, flush=True)
        if vl < best[0]:
            best = (
                vl,
                {k: v.detach().cpu().clone() for k, v in model.state_dict().items()},
            )
        ckpt = dict(
            state_dict=best[1],
            config=dict(
                K=args.K,
                hidden=args.hidden,
                layers=args.layers,
                nfourier=args.etaFourier,
                qlo=QLO,
                qhi=QHI,
                logpt_ref=LOGPT_REF,
            ),
            s0_grid=grid,
            s0_logpt_edges=S0_LOGPT,
            s0_eta_edges=S0_ETA,
            frac_pt_edges=FR_PT,
            frac_eta_edges=FR_ETA,
            cnt_all=cnt_all,
            cnt_nopix=cnt_nopix,
            ntrain=ntr,
            nheld=nva,
            nrows_raw=nrows_raw,
            proc_counts=proc_counts,
            nfiles=len(files),
            files=files,
            args=vars(args),
            best_val_nll=best[0],
        )
        torch.save(ckpt, os.path.join(args.out, "mdn.pt"))
        with open(os.path.join(args.out, "training_log.json"), "w") as fo:
            json.dump(log, fo, indent=1)
    print(f"done: best held-out NLL {best[0]:.5f}", flush=True)


if __name__ == "__main__":
    main()
