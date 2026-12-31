"""Compare resolution caches for the same Nano file and refine the largest differences."""
import argparse
import json
from pathlib import Path
import numpy as np
import uproot
from muon_flow_cache_closure import ETA, MASS, accepted, dimuon_mass, pair_indices


def cache(path, data):
    with uproot.open(path) as f:
        tree = f["MuonWeights"]
        meta = json.loads(str(f["Meta"]))
        for key in ("entry", "muon_index", "run", "lumi", "event"):
            if not np.array_equal(tree[key].array(library="np"), data[key]):
                raise ValueError(f"{key} mismatch in {path}")
        w = tree["weight"].array(library="np")
        if w.shape != (len(data["entry"]), 72) or not np.isfinite(w).all() or w.min() <= 0:
            raise ValueError(f"Invalid weights in {path}")
    return w, meta


def templates(data, a, b):
    pairs = pair_indices(data)
    pt, eta, phi = (data[k][pairs].astype(float) for k in ("pt", "eta", "phi"))
    mass = dimuon_mass(pt, eta, phi)
    selected = accepted(pt, mass)
    pairs, mass, eta = pairs[selected], mass[selected], eta[selected]
    sign = np.sign(data["gen_weight"][pairs[:, 0]])
    denom = sign.sum()
    m0 = np.average(mass, weights=sign)
    eta_max = np.where(abs(eta[:, 0]) > abs(eta[:, 1]), eta[:, 0], eta[:, 1])
    bins = (np.searchsorted(ETA, eta_max, side="right") - 1) * (len(MASS)-1) + np.searchsorted(MASS, mass, side="right") - 1
    nom = np.bincount(bins, weights=sign, minlength=(len(ETA)-1)*(len(MASS)-1))
    p, q = pairs.T
    delta = sign[:, None] * (b[p].astype(float) * b[q] - a[p].astype(float) * a[q])
    bin_delta = np.stack([np.bincount(bins, weights=x, minlength=nom.size) for x in delta.T])
    return dict(events=len(pairs), signed_yield=float(denom),
                max_abs_bin_yield_change=float(abs(bin_delta).max()),
                max_bin_change_over_sqrt_nominal=float((abs(bin_delta[:, nom > 0])/np.sqrt(nom[nom > 0])).max()),
                per_mode_fractional_yield_change=(delta.sum(axis=0)/denom).tolist(),
                per_mode_first_moment_change_MeV=(1000*(mass-m0)@delta/denom).tolist())


def main():
    p = argparse.ArgumentParser(description=__doc__)
    for path in ("inputs", "original", "optimized", "output"):
        p.add_argument(path, type=Path)
    p.add_argument("--refine", type=Path, help="checkpoint for full-boundary tests at orders 24, 48 and 96")
    p.add_argument("--device", default="cuda")
    args = p.parse_args()
    with np.load(args.inputs) as z:
        d = {k: z[k] for k in z.files if k != "delta_s2"}
    a, ma = cache(args.original, d)
    b, mb = cache(args.optimized, d)
    for key in ("source_uuid", "source_entries", "checkpoint_sha256", "variation_scale", "density_state"):
        if ma[key] != mb[key]:
            raise ValueError(f"Incompatible {key}")
    diff = b.astype(float) - a
    maxima = abs(diff).max(axis=1)
    rows = np.argsort(-maxima, kind="stable")[:32]
    w, v = np.unravel_index(abs(diff).argmax(), diff.shape)
    report = dict(rows=len(a), variations=a.shape[1], ids_equal=True,
                  original_meta=ma, optimized_meta=mb, unequal_weights=int(np.count_nonzero(diff)),
                  unequal_rows=int(np.count_nonzero(maxima)), max_abs=float(maxima.max()),
                  rms=float(np.sqrt(np.mean(diff**2))), row_max_quantiles=dict(zip(
                      ("p50","p90","p99","p999","p9999"),np.quantile(maxima,[.5,.9,.99,.999,.9999]).tolist())),
                  per_mode_mean=diff.mean(axis=0).tolist(),
                  worst=dict(entry=int(d["entry"][w]), muon_index=int(d["muon_index"][w]),
                             mode=int(v), original=float(a[w,v]), optimized=float(b[w,v])),
                  templates=templates(d,a,b))
    def save():
        args.output.write_text(json.dumps(report, indent=2) + "\n")
    save()
    if args.refine:
        from muon_flow_cache import weights
        cfg = (d, args.refine, args.device)
        out = {}
        for order in (24,48,96):
            out[order] = weights(*cfg, order, 8, ma["variation_scale"], rows=rows, full_boundaries=True, kernel_device=args.device)
        ref = out[96].astype(float)
        def err(x):
            delta = x-ref
            return dict(max_abs=float(abs(delta).max()), rms=float(np.sqrt(np.mean(delta**2))))
        report["highest_discrepancy_rows_full_boundary_refinement"] = dict(
            rows=len(rows), max_order=96, per_order_error={k:err(x) for k,x in out.items() if k<96},
            original_error=err(a[rows]), optimized_error=err(b[rows]),
            worst_pair_weights_by_order={k:float(x[np.where(rows==w)[0][0],v]) for k,x in out.items()})
        save()


if __name__ == "__main__":
    main()
