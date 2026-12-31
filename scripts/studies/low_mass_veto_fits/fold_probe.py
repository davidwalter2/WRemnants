"""Inspect the two ABCD snapshots on the same unmodified dense Rabbit inputs.

The point-weight fit uses symmetric log-normal templates, two folds, static
BB-lite gamma profiling and SmoothExtendedABCDIsoMT with cubic polynomials.
This probes the effect of guards at fixed parameters, without refitting.
"""

import argparse
import json
from pathlib import Path

import h5py
import hdf5plugin  # noqa: F401
import numpy as np
from wums import ioutils


SHAPE = (48, 32, 2, 2, 3)
REGIONS = (("Bx", "B", "D"), ("Ax", "A", "C"))
GUARDS = ("off", "min3", "min30", "deviation", "bound", "protected")


def location(b):
    i, j, q, iso, mt = map(int, np.unravel_index(b, SHAPE))
    return dict(bin=int(b), eta_bin=i, eta_lo=round(i * 0.1 - 2.4, 1),
                pt_lo=26 + j, charge=2 * q - 1, relIso_bin=iso, mt_bin=mt,
                region=REGIONS[iso][mt])


def fake_scale(names, params):
    # The model multiplies the Fake tensor by exp(Chebyshev polynomial).
    regions = ("A", "B", "C", "Ax", "Bx")
    expected = [f"Fake_ch0_{r}_eta{i}_charge{q}_poly{k}"
                for r in regions for i in range(48) for q in range(2) for k in range(4)]
    if names is not None:
        assert np.array_equal(names, expected)
    pt = 2 * (np.arange(32) + 0.5) / 32 - 1
    basis = np.polynomial.chebyshev.chebvander(pt, 3)
    logs = np.einsum("reqk,pk->repq", params.reshape(5, 48, 2, 4), basis)
    a, b, c, ax, bx = logs
    z = dict(zip(regions, logs))
    z["D"] = c + ax + 2 * b - bx - 2 * a
    return np.exp(np.stack([z[r] for row in REGIONS for r in row], -1).ravel())


def read_point(path, systs):
    with h5py.File(path) as snap:
        names = snap["parms"].asstr()[:]
        x = snap["x"][:]
        info = dict(path=str(path), **dict(snap.attrs))
    assert np.array_equal(names[-len(systs):], systs) and np.isfinite(x).all()
    theta = x[-len(systs):]
    i = np.argmax(np.abs(theta[1:])) + 1
    info.update(largest_constrained=systs[i], largest_pull=theta[i])
    return info, theta, fake_scale(names[:-len(systs)], x[:-len(systs)])


def small(f, key):
    a = f[key]
    return a[:].reshape(a.attrs["original_shape"])


def stream(f, theta, shape):
    full, halves = f["hlogk"], f["hlogk_folds"]
    nb, np_ = shape
    ns = theta.shape[0]
    assert list(full.attrs["original_shape"]) == [nb, np_, ns]
    assert list(halves.attrs["original_shape"]) == [2, nb, np_, ns]
    # Stream the flattened datasets. Retain only the two contracted columns
    # and a fold norm. Read individual rows for leading terms at the end.
    width = np_ * ns
    exponents = np.empty((3, nb, np_, 2))
    norms = np.empty((2, nb, np_))
    for lo in range(0, nb, 192):
        hi = min(lo + 192, nb)
        block = full[lo*width:hi*width].reshape(-1, ns)
        exponents[0, lo:hi] = (block @ theta).reshape(-1, np_, 2)
        for fold in range(2):
            shift = fold * nb
            delta = halves[(shift+lo)*width:(shift+hi)*width].reshape(-1, ns)
            delta -= block
            norms[fold, lo:hi] = np.linalg.norm(delta, axis=-1).reshape(-1, np_)
            exponents[fold+1, lo:hi] = (delta @ theta).reshape(-1, np_, 2)
        if lo % (192 * 16) == 0:
            print(f"Read {hi} of {nb} bins", flush=True)
    assert np.isfinite(exponents).all() and np.isfinite(norms).all()
    return exponents, norms


def profile(yields, active, k, obs):
    """Per-bin profiled NLL, including the gamma constraint at fixed full kstat."""
    u = (yields * active).sum(-1)
    v = (yields * ~active).sum(-1)
    # v contains the zero-variance contribution, including the fitted Fake.
    a = u * (u + k)
    b = u * (v - obs - k) + k * v
    disc = np.hypot(b, 2 * np.sqrt(a * k * v))
    with np.errstate(divide="ignore", invalid="ignore"):
        beta = np.where(b >= 0, 2 * k * v / (disc + b), (disc - b) / (2 * a))
        beta = np.where((u == 0) | (k == 0), 1.0, beta)
        mu = beta * u + v
        data_term = mu - obs - np.where(obs > 0, obs * np.log(mu / obs), 0)
    return data_term + k * (beta - 1 - np.log(beta))


def leading_terms(f, systs, theta, b, p, fold, nproc):
    ns = len(systs)
    k = (b * nproc + p) * ns
    full = f["hlogk"][k:k+ns]
    j = k + fold * f["hlogk"].size
    half = f["hlogk_folds"][j:j+ns]
    terms = (half - full) * theta
    order = np.argsort(-np.abs(terms[1:]))[:8] + 1
    return [dict(name=systs[i], pull=theta[i], logk=full[i], logk_fold=half[i],
                 exponent_difference=terms[i]) for i in order if terms[i] != 0]


def diagnose(base, sample, test="off"):
    probe = base / "checks/probe"
    tag = f"{sample}_abcd_debiased"
    snap = "fitresults_snapshot.hdf5"
    trial = base / "checks/fits" / test / tag / snap
    saved = probe / (sample + ("_min30" if test == "min30" else "") + "_in_progress.hdf5")
    if saved.exists():
        trial = saved
    protected = base / "fits" / tag / snap
    path = base / "inputs" / f"WMass_eta_pt_charge_relIso_mt_{tag}" / "WMass.hdf5"
    with h5py.File(path) as f:
        meta = ioutils.pickle_load_h5py(f["meta"])
        assert meta["symmetric_tensor"] and meta["systematic_type"] == "log_normal"
        axes = meta["channel_info"]["ch0"]["axes"]
        assert "_".join(a.name for a in axes) == "eta_pt_charge_relIso_mt"
        assert tuple(a.size for a in axes) == SHAPE
        np.testing.assert_allclose(axes[1].edges, np.arange(26, 59))
        procs = f["hprocs"].asstr()[:]
        systs = f["hsysts"].asstr()[:]
        prior = f["hconstraintweights"][:]
        assert procs[0] == "Fake" and systs[0] == "massShiftW100MeV"
        assert prior[0] == 0 and np.all(prior[1:] == 1)
        h, hf, w, w2, wf2, obs = (
            small(f, key) for key in
            ("hnorm", "hnorm_folds", "hsumw", "hsumw2", "hsumw2_folds", "hdata_obs")
        )
        np.testing.assert_allclose(hf.sum(0), h, atol=1e-8)
        assert np.all(hf >= 0) and obs.shape == (np.prod(SHAPE),)
        active = w2 > 0
        count = np.divide(w*w, w2, out=np.full_like(w2, np.inf), where=active)
        split = (wf2 > 0).any(0)
        k = np.divide((w*active).sum(1)**2, w2.sum(1), out=np.zeros_like(obs, dtype=float),
                      where=w2.sum(1) > 0)
        min3, min30 = (split & (count < limit) for limit in (3, 30))
        points = [read_point(p, systs) for p in (trial, protected)]
        # SmoothExtendedABCD casts the initial polynomial coefficients to
        # float32 before transferring them to the fit precision.
        aux = f["auxiliary/initial_params_SmoothExtendedABCDIsoMT_Fake_ch0"]
        assert aux["order"][0] == 3
        initial = aux["params"][:].astype(np.float32).astype(float)
        dref = h[:, 1:].sum(1) + h[:, 0] * fake_scale(None, initial)
        vref = dref + w2.sum(1)
        assert np.all(dref > 0)
        ex, norms = stream(f, np.column_stack([s[1] for s in points]), h.shape)
        norms[hf == 0] = 0
        dev = norms.max(0)
        noisy = dev > 0.1
        result = dict(sample=sample, test=test, tensor=str(path), scope=(
            "No refits. Objective changes from applying guards at fixed physical "
            "parameters. Per-cell shares are one-at-a-time substitutions and do "
            "not add linearly. The saved point does not establish a unique cause."
        ), min3_cells=min3.sum(), min30_cells=min30.sum(),
            deviation_cells=noisy.sum(), deviation_after_min30=(noisy & ~min30).sum())
        for ip, (info, theta, fake) in enumerate(points):
            full_exp = ex[0, :, :, ip]
            delta = np.where(hf > 0, ex[1:, :, :, ip], 0)
            scale = np.exp(full_exp)
            scale[:, 0] *= fake
            full = h * scale
            halves = 2 * hf * scale * np.exp(delta)
            central = profile(full, active, k, obs)
            # Fitter._compute_mcstat_bb_compensator. Even static gamma BB-lite
            # moves with the total active yield. Rabbit includes this in the
            # optimizer loss and removes it from its goodness-of-fit statistic.
            u = (full * active).sum(1)
            v = dref + np.divide(u*u, k, out=np.zeros_like(u), where=k > 0)
            comp = 0.5 * dref * (1 / vref - 1 / v)
            def contribution(y):
                return 2 * central - profile(y, active, k, obs).mean(0) + comp
            # For the threshold-only replay, keep the low-count cells shared
            # when measuring the effect of individual remaining split responses.
            shared = min30 if ip == 0 and test == "min30" else np.zeros_like(min30)
            halves = np.where(shared, full, halves)
            cells = contribution(halves)
            prior_nll = 0.5 * np.dot(theta[1:], theta[1:])
            guarded = {}
            for guard in GUARDS:
                d = delta
                if guard in ("deviation", "protected"):
                    d = np.where(noisy, 0, d)
                if guard in ("bound", "protected"):
                    d = d / (1 + (d / 0.5)**2)
                y = 2 * hf * scale * np.exp(d)
                if guard in ("min3", "min30", "protected"):
                    y = np.where(min3 if guard == "min3" else min30, full, y)
                guarded[guard] = contribution(y).sum() + prior_nll
            which = ("unprotected" if test == "off" else test) if ip == 0 else "protected"
            if "loss" in info:
                info["loss_minus_replay"] = info["loss"] - guarded[test if ip == 0 else "protected"]
            # Share just the fold exponents for one process in each bin, at
            # otherwise unchanged yields. Keeping the raw nominal folds here
            # separates a split variation from a difference of nominal yields.
            gain = np.zeros_like(h)
            for p in range(len(procs)):
                y = halves.copy()
                y[:, :, p] = np.where(shared[:, p], full[:, p], 2 * hf[:, :, p] * scale[:, p])
                gain[:, p] = contribution(y) - cells
            leaders = []
            for ij in np.argsort(-gain.ravel())[:10]:
                b, p = map(int, np.unravel_index(ij, h.shape))
                if gain[b, p] <= 0:
                    break
                fold = int(np.argmax(np.abs(halves[:, b, p] - 2*hf[:, b, p]*scale[b, p])))
                row = dict(**location(b), process=procs[p], data=obs[b],
                    full_nominal=h[b, p], fold_nominal=hf[:, b, p],
                    kstat=float(count[b, p]) if active[b, p] else None,
                    fold_kstat=np.divide(hf[:, b, p]**2, wf2[:, b, p],
                        out=np.zeros(2), where=wf2[:, b, p] > 0),
                    min3=min3[b, p], min30=min30[b, p], deviation=noisy[b, p],
                    deviation_norm=norms[:, b, p], full_exponent=full_exp[b, p],
                    fold_minus_full_exponent=delta[:, b, p],
                    prediction=full[b, p], half_prediction=halves[:, b, p],
                    total_prediction=full[b].sum(), total_half_prediction=halves[:, b].sum(-1),
                    full_nll=central[b], jackknife_nll=cells[b],
                    nll_increase_sharing_this_cell=gain[b, p], leading_fold=fold,
                    leading_terms=leading_terms(f, systs, theta, b, p, fold, len(procs)))
                leaders.append(row)
            info.update(guard_nll=guarded, constraint_nll=prior_nll,
                        bb_compensator=comp.sum(),
                        nll_without_compensator={g: val-comp.sum() for g, val in guarded.items()},
                        full_nll_before_jackknife=central.sum() + prior_nll,
                        negative_bins=int((cells < 0).sum()), most_negative_bin={
                            **location(cells.argmin()), "nll": cells.min()},
                        largest_abs_exponent_difference=float(np.abs(delta).max()),
                        largest_nll_increases=leaders)
            result[which] = info
    return result


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("base", type=Path)
    parser.add_argument("sample", choices=["pre", "post"])
    parser.add_argument("--test", choices=["off", "min30"], default="off")
    parser.add_argument("--suffix", default="", help="Optional output suffix, e.g. _v2")
    args = parser.parse_args()
    out = args.base / "checks/probe" / f"{args.sample}{args.suffix}.json"
    if out.exists():
        raise FileExistsError(out)
    answers = diagnose(args.base, args.sample, args.test)
    text = json.dumps(answers, indent=2, allow_nan=False, default=lambda obj: obj.tolist())
    out.parent.mkdir(parents=True, exist_ok=True)
    with out.open("x") as f:
        f.write(text + "\n")
    for label in ("unprotected" if args.test == "off" else args.test, "protected"):
        row = answers[label]
        print(label, row["guard_nll"], "loss minus replay", row.get("loss_minus_replay"))
        if row["largest_nll_increases"]:
            print(row["largest_nll_increases"][0])


if __name__ == "__main__":
    main()
