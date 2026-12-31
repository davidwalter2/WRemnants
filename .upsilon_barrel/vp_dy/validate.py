"""Check regenerated low-mass DY candidates and the numerical VP weighting."""
import json
from pathlib import Path
import sys
import numpy as np
import uproot
import h5py
from wremnants.upsilon_quantiles import AngularMap
from wremnants.upsilon_samples import LUMINOSITY_FB
from wremnants.vacuum_polarization import load_vacuum_polarization

base = Path(".upsilon_barrel")
raw = "dyraw_alca"
cols = ("run", "luminosityBlock", "event", "cat", "pt", "mass", "y", "costheta", "phi",
        "raw_weight", "prefireNom", "systWeights")
vp = load_vacuum_polarization()
grid = AngularMap.load(base / "vp_model/angular_map.hdf5")
nr = len(grid.cells) * grid.n_phi_bins * grid.n_costheta_bins
for sample in ("dy2to10", "dy10to50"):
    n = p = tails = 0
    qmin = wmin = np.inf
    qmax = wmax = -np.inf
    nvar = None
    sample_ref = json.loads((base / "refined_bkg" / f"{sample}_normalization.json").read_text())
    pb_per_gen = sample_ref["pb_per_signed_event"]
    sums = np.zeros((2, nr))
    sumsq = np.zeros_like(sums)
    yield_by_y = np.zeros((2, 3))
    hard_tail = np.zeros(4)
    for new in sorted((base / "vp_dy" / raw).glob(f"{sample}_*of*.root")):
        if ".part." in new.name:
            continue
        if len(sys.argv) > 1 and n >= int(sys.argv[1]):
            break
        with uproot.open(new, handler=uproot.source.file.MemmapSource) as f, uproot.open(
            base / "refined_bkg" / raw / new.name, handler=uproot.source.file.MemmapSource
        ) as ref:
            m, o = [json.loads(str(src["metadata"])) for src in (f, ref)]
            for k in ("rows", "input_entries", "sign_sum", "files", "syst_weight_names"):
                assert m[k] == o[k], (new, k)
            a = f["Events"].arrays([*cols, "massVlhe", "cosThetaCSlhe"], library="np")
            b = ref["Events"].arrays(list(cols), library="np")
            def ordering(sample):
                return np.lexsort((sample["pt"], sample["event"], sample["luminosityBlock"], sample["run"]))
            ia, ib = ordering(a), ordering(b)
            for k in cols:
                av, bv = a[k][ia], b[k][ib]
                if av.dtype == object:
                    av, bv = np.stack(av), np.stack(bv)
                np.testing.assert_array_equal(av, bv, err_msg=f"{new} {k}")
            q = a["massVlhe"]
            w = vp(q)
            assert np.all(np.abs(a["cosThetaCSlhe"]) <= 1.000000001)
            n += 1
            p += len(q)
            qmin, qmax = min(qmin, q.min()), max(qmax, q.max())
            wmin, wmax = min(wmin, w.min()), max(wmax, w.max())
            tails += (q >= 20).sum().item()
            nvar = len(m["syst_weight_names"])
            c, ct, phi = grid.indices(*(a[k] for k in ("cat","pt","y","mass","costheta","phi")))
            keep = c >= 0
            r = (c[keep] * grid.n_costheta_bins + ct[keep]) * grid.n_phi_bins + phi[keep]
            y = np.searchsorted([0.55, 1.25], np.abs(a["y"][keep]), side="right")
            nominal = a["raw_weight"][keep] * pb_per_gen * a["prefireNom"][keep]
            gen_weights = (nominal, nominal*w[keep])
            for i, v in enumerate(gen_weights):
                sums[i] += np.bincount(r, weights=v, minlength=nr)
                sumsq[i] += np.bincount(r, weights=v*v, minlength=nr)
                yield_by_y[i] += 1000 * LUMINOSITY_FB * np.bincount(y, weights=v, minlength=3)
            edges = [0, grid.mass_edges[0], grid.mass_edges[-1], 20, np.inf]
            hard_tail += 1000*LUMINOSITY_FB*np.histogram(q[keep], edges, weights=gen_weights[1])[0]
    result = dict(sample=sample, shards=n, selected=p, variations=nvar, qmin=qmin, qmax=qmax,
                  wmin=wmin, wmax=wmax, above20=tails, before_by_y=yield_by_y[0].tolist(),
                  after_by_y=yield_by_y[1].tolist(), weighted_after_by_Q=hard_tail.tolist())
    if len(sys.argv) == 1:
        assert p == sample_ref["rows"]
        for i, folder in enumerate(("refined_full", "vp_model")):
            path = base / folder / f"fill_{sample}.hdf5"
            with h5py.File(path) as f:
                np.testing.assert_allclose(sums[i], f["nominal_pb"][:].sum(axis=0), rtol=1e-9, atol=1e-13)
                np.testing.assert_allclose(sumsq[i], f["sumw2_pb2"][:].sum(axis=0), rtol=1e-9, atol=1e-13)
        (base / "vp_model" / f"{sample}_validation.json").write_text(json.dumps(result, indent=2) + "\n")
    print(json.dumps(result), flush=True)
