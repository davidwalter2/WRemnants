"""Change only low-mass DY nuisance responses in copies of the SR input.

The diagnostic fits test the direct Z response and the indirect Fake response
separately, keeping every process and all 198 Gaussian constraints. The full
nominal prediction and statistical errors do not change.
In the weakMask test the fake-background derivatives come instead from the
same smoothing after masking all sideband residuals below one nominal sigma.
"""
import argparse
import json
from pathlib import Path
import shutil

import h5py
import hdf5plugin  # noqa: F401
import numpy as np


def prepare(base, treatment, weak_mask=False):
    tag = f"post_sr_{treatment}"
    src = base / "inputs" / f"WMass_eta_pt_charge_{tag}" / "WMass.hdf5"
    with h5py.File(src) as f:
        names = f["hsysts"].asstr()[:]
        procs = f["hprocs"].asstr()[:].tolist()
        columns = np.flatnonzero(np.char.startswith(names.astype(str), "QCDscaleZmumuLowMass"))
        assert len(columns) == 198 and np.all(np.diff(columns) == 1)
        sl = slice(columns[0], columns[-1] + 1)
        controls = ("Fake", "Z")
        other = [i for i, p in enumerate(procs) if p not in controls]
        for proc in (["Fake"] if weak_mask else controls):
            i = procs.index(proc)
            variant = "weakMask" if weak_mask else "no" + proc
            out = base / "checks/inputs" / variant / tag
            out.mkdir(parents=True, exist_ok=True)
            tmp = out / "WMass.partial"
            shutil.copyfile(src, tmp)
            replacement = 0.0
            audit = dict(source=str(src), changed_process=proc, variant=variant, columns=names[columns].tolist())
            if weak_mask:
                with np.load(base / "checks/replay/fake_logk.npz") as result:
                    order = [result["names"].tolist().index(n) for n in names[columns]]
                    original = result["raw"][:, order]
                    replacement = result["one_sigma"][:, order]
                    assert np.isfinite(replacement).all()
            with h5py.File(tmp, "r+") as g:
                for key in ("hlogk", "hlogk_folds"):
                    if key not in f:
                        continue
                    data = f[key]
                    shape = data.attrs["original_shape"]
                    assert tuple(shape[-2:]) == (len(procs), len(names))
                    a = data[...].reshape(shape)
                    assert not np.any(a[..., other, sl])
                    view = a[..., i, sl]
                    audit[key] = dict(nonzero=int(np.count_nonzero(view)),
                                      max_abs=float(np.max(np.abs(view))))
                    assert np.isfinite(a).all() and np.any(view)
                    if weak_mask:
                        np.testing.assert_allclose(view, np.broadcast_to(original, view.shape), rtol=0, atol=1e-8)
                        audit[key]["max_abs_change"] = float(np.max(np.abs(view - replacement)))
                    view[...] = replacement
                    g[key][...] = a.reshape(data.shape)
                    del a, view
                g.attrs["dy_diagnostic"] = f"Low-mass DY scale response test {variant}"
            with h5py.File(tmp) as g:
                for key in ("hdata_obs", "hnorm", "hsumw2", "hconstraintweights", "hsysts", "hprocs"):
                    assert np.array_equal(g[key][...], f[key][...]), key
                for key in ("hlogk", "hlogk_folds"):
                    if key not in f:
                        continue
                    shape = f[key].attrs["original_shape"]
                    expected = f[key][...].reshape(shape)
                    expected[..., i, sl] = replacement
                    assert np.array_equal(g[key][...], expected.ravel())
                    del expected
            tmp.replace(out / "WMass.hdf5")
            print(proc, audit["hlogk"], flush=True)
            (out / "changes.json").write_text(json.dumps(audit, indent=2) + "\n")


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("base", type=Path)
    parser.add_argument("treatment", choices=["inflated", "debiased", "weakMask", "weakMaskDebiased"])
    args = parser.parse_args()
    if args.treatment.startswith("weakMask"):
        prepare(args.base, "inflated" if args.treatment == "weakMask" else "debiased", weak_mask=True)
    else:
        prepare(args.base, args.treatment)
