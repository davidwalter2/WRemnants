"""Select same-charge CVH tracks matched to the requested generator species."""

from files import base, patterns
from pathlib import Path
import os, multiprocessing as mp, numpy as np, awkward as ak, uproot, random

out = Path(os.environ["O"])


def run(job, study=False):
    k, i, f = job
    dest = (out / "extension" if study else out) / f"{k}_{i:04}.npy"
    if dest.exists():
        return
    had = k in ["K", "Pi"]
    prefix = "Track_" if had else "Muon_"
    cols = ["genPartIdx", "cvhidealPt", "cvhidealEta", "cvhidealCharge", "cvhidealNValidPixelHits"]
    extra = study and k not in ("W", "Z")
    more = [
        "pt",
        "eta",
        "phi",
        "cvhidealPhi",
        "cvhidealNValidHits",
        "highPurity",
        "ptErr",
        "dxy",
        "nTrackerLayers",
    ]
    with uproot.open(f) as file:
        t = file["Events"]
        a = t.arrays(
            [prefix + x for x in cols]
            + (
                [prefix + x for x in more] + ["PV_z", "Pileup_nTrueInt", "GenPart_phi"]
                if extra
                else []
            )
            + ["GenPart_" + x for x in ["pt", "eta", "pdgId", "genPartIdxMother"]]
        )
    flat = lambda x: ak.to_numpy(ak.flatten(a[x]))
    idx, pt, eta, c, h = [flat(prefix + x) for x in cols]
    n = ak.to_numpy(ak.num(a.GenPart_pt))
    off = np.cumsum(n) - n
    valid = (idx >= 0) & (idx < np.repeat(n, ak.to_numpy(ak.num(a[prefix + cols[0]]))))
    g = (idx + np.repeat(off, ak.to_numpy(ak.num(a[prefix + cols[0]]))))[valid]
    pdg = flat("GenPart_pdgId")
    p, e = flat("GenPart_pt")[g], flat("GenPart_eta")[g]
    ch = c[valid]
    mask = (
        (pdg[g] == ch * dict(K=321, Pi=211).get(k, -13))
        & (p >= 1)
        & (p < (210 if study else 100))
        & (abs(e) < 2.4)
        & (pt[valid] > 0)
        & (abs(ch) == 1)
        & (abs(eta[valid]) < 3)
    )
    if not had:
        mom = flat("GenPart_genPartIdxMother")
        parent = np.where(mom >= 0, mom + np.repeat(off, n), -1)
        anc = parent[g]
        for _ in range(6):
            anc = np.where((anc >= 0) & (abs(pdg[anc]) == 13), parent[anc], anc)
        mask &= (anc >= 0) & np.isin(
            abs(pdg[anc]), dict(J=[443], Y=[553, 100553, 200553], W=[24], Z=[23, 22])[k]
        )
    with np.errstate(all="ignore"):
        q = p * np.cosh(e) / (pt[valid] * np.cosh(eta[valid]))
    fields = [p, e, ch, h[valid] > 0, q]
    if study and not extra:
        mask &= p >= 60
    if extra:
        rp, re, rf, phi, hits, pure, err, dxy, layers = [flat(prefix + v)[valid] for v in more]
        ev = np.repeat(np.arange(len(n)), ak.to_numpy(ak.num(a[prefix + cols[0]])))[valid]
        dphi = lambda x: (x + np.pi) % (2 * np.pi) - np.pi
        dr = np.hypot(e - eta[valid], dphi(phi - flat("GenPart_phi")[g]))
        with np.errstate(all="ignore"):
            raw = p * np.cosh(e) / (rp * np.cosh(re))
            fields.extend(
                [
                    rp,
                    raw,
                    hits,
                    h[valid],
                    pure,
                    err / rp,
                    dxy,
                    layers,
                    dr,
                    ak.to_numpy(a.PV_z)[ev],
                    ak.to_numpy(a.Pileup_nTrueInt)[ev],
                    p / pt[valid],
                ]
            )
        if not had:
            ix = np.flatnonzero(mask)
            evs = ev[ix]
            partner = np.full(len(p), -1)
            pair = (
                (evs[:-1] == evs[1:]) & (anc[ix[:-1]] == anc[ix[1:]]) & (ch[ix[:-1]] != ch[ix[1:]])
            )
            l, r = ix[:-1][pair], ix[1:][pair]
            partner[l], partner[r] = r, l
            j = partner
            mass = np.sqrt(
                np.maximum(0, 2 * rp * rp[j] * (np.cosh(re - re[j]) - np.cos(rf - rf[j])))
            )
            fields.extend(
                [
                    np.where(j >= 0, mass, -1),
                    np.where(j >= 0, np.hypot(e - e[j], dphi(rf - rf[j])), -1),
                    np.where(j >= 0, rp[j], -1),
                    np.where(j >= 0, q[j], -1),
                ]
            )
    x = np.column_stack(fields)[mask].astype("f4")
    tmp = dest.with_suffix(".tmp.npy")
    np.save(tmp, x)
    tmp.replace(dest)
    if i % 25 == 0:
        print(k, i, len(x), np.percentile(x[:, 4], [16, 50, 84]) if len(x) else "-", flush=True)


if __name__ == "__main__":
    jobs = []
    for k, v in patterns.items():
        paths = []
        for d in sorted(base.glob(v)):
            fs = sorted(d.glob("*/*/*.root"))
            random.Random(797).shuffle(fs)
            print(d, len(fs), flush=True)
            paths += fs[: dict(K=160, Pi=160, J=32, Y=24, W=32, Z=60)[k]]
        manifest = out / f"{k}.txt"
        if manifest.exists():
            paths = [Path(f) for f in manifest.read_text().splitlines()]
        elif os.getenv("SLURM_ARRAY_TASK_ID", "0") == "0":
            manifest.write_text("".join(str(f) + "\n" for f in paths))
        jobs.extend((k, i, f) for i, f in enumerate(paths))
    random.Random(42).shuffle(jobs)
    jobs = jobs[
        int(os.getenv("SLURM_ARRAY_TASK_ID", 0)) :: int(os.getenv("SLURM_ARRAY_TASK_COUNT", 1))
    ]
    with mp.Pool(3) as pool:
        list(pool.imap_unordered(run, jobs))
