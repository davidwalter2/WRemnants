"""Compare both public fitters' WUMS files with upstream Rabbit's reader."""
from pathlib import Path
import sys

import h5py
import numpy as np
from rabbit import io_tools


def load(folder):
    with h5py.File(folder / "fitresults.hdf5") as handle:
        result = io_tools.get_fitresult(handle)
        hist = result["parms"].get()
        labels = np.asarray(list(hist.axes["parms"]))
        idx = labels.argsort()
        cov = result["cov"].get().values()[np.ix_(idx, idx)]
        return (labels[idx], hist.values()[idx], cov, float(result["nllvalreduced"]),
                float(result["edmval"]))


def compare(root):
    failed = []
    refs = {}
    for case in ("asimov", "reference", "svd", "svd2d", "invalid_reg", "invalid_mapping"):
        records = {}
        for engine in ("tf", "jax"):
            folder = root / engine / case
            rc = int((folder / "exit").read_text())
            if case.startswith("invalid"):
                print(engine, case, "exit", rc, "file", (folder / "fitresults.hdf5").exists())
                if not rc or (folder / "fitresults.hdf5").exists():
                    failed.append((engine, case))
                continue
            if rc:
                failed.append((engine, case))
                continue
            names, p, cov, nll, edm = record = load(folder)
            records[engine] = record
            slope = p[list(names).index("slope_background")]
            print(engine, case, f"npar={len(p)} slope_background={slope:.12g}",
                  f"nll_reduced={nll:.12g} edm={edm:.4g}")
            if not all(np.isfinite(x).all() for x in (p, cov, nll, edm)):
                failed.append((engine, case, "nonfinite"))
            if case == "asimov" and (abs(slope - 1.5) > 1e-8 or abs(nll) > 1e-8):
                failed.append((engine, case, "shift"))
            if case == "reference":
                refs[engine] = record
            elif case.startswith("svd") and engine in refs:
                np.testing.assert_array_equal(names, refs[engine][0])
                shift = np.max(abs(p - refs[engine][1]))
                print(engine, case, "max_change_from_unregularized", shift)
                if shift < 1e-4:
                    failed.append((engine, case, "no response"))
        if len(records) == 2:
            tf, jax = records["tf"], records["jax"]
            np.testing.assert_array_equal(tf[0], jax[0])
            for metric, a, b in zip(("parameter", "covariance", "nll_reduced"), tf[1:4], jax[1:4]):
                delta = np.abs(a - b)
                labels = [tf[0][i] for i in np.unravel_index(np.argmax(delta), delta.shape)]
                print(case, f"max_abs_delta_{metric}={delta.max():.8g}", *labels)
                if delta.max() > 1e-6:
                    failed.append((case, metric, "absolute difference > 1e-6"))
    if failed:
        raise SystemExit(f"Check failed for {failed}")


if __name__ == "__main__":
    compare(Path(sys.argv[1]))
