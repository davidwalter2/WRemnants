"""Compare every mapping, uncertainty and chi-square in the Dec 29 reference."""
import sys
from pathlib import Path

import h5py
import numpy as np

from rabbit import io_tools


def difference(key, x, y):
    if x.shape != y.shape:
        print(key, "shape mismatch", x.shape, y.shape)
        return
    delta = abs(x - y)
    index = np.unravel_index(delta.argmax(), delta.shape)
    print(key, f"n={x.size} max_abs={delta.max():.8g} tf={x[index]:.10g} jax={y[index]:.10g}",
          "close" if np.allclose(x, y, rtol=1e-6, atol=1e-6) else "DIFFER")


def compare_tree(key, a, b):
    if isinstance(a, dict):
        if set(a) != set(b):
            print(key, "tf_only", sorted(a.keys() - b.keys()), "jax_only", sorted(b.keys() - a.keys()))
        for name in sorted(a.keys() & b.keys()):
            compare_tree(f"{key}/{name}", a[name], b[name])
    elif hasattr(a, "get") and hasattr(b, "get"):
        x, y = a.get(), b.get()
        if x.axes.name != y.axes.name or any(list(u) != list(v) for u, v in zip(x.axes, y.axes)):
            print(key, "axes mismatch", x.axes.name, y.axes.name)
        difference(key, x.values(), y.values())
        # Unweighted histograms can expose counts as Poisson variances.
        if x.view().dtype.names or y.view().dtype.names:
            if x.view().dtype.names != y.view().dtype.names:
                print(key, "storage mismatch", x.view().dtype.names, y.view().dtype.names)
            else:
                difference(f"{key}/variance", x.variances(), y.variances())
        if key.endswith("/impacts_grouped"):
            for h, engine in ((x, "tf"), (y, "jax")):
                p, labels = map(list, h.axes)
                if "slope_signal" in p:
                    print(engine, "slope_signal", {k: float(h.values()[p.index("slope_signal"), labels.index(k)])
                                                 for k in ("stat", "binByBinStat") if k in labels})
    else:
        print(key, "tf", a, "jax", b)


def report(ref, out):
    with h5py.File(ref / "tf_full/fitresults.hdf5") as tf, h5py.File(out / "jax/full/fitresults.hdf5") as jax:
        tf_results, tf_meta = io_tools.get_fitresult(tf, meta=True)
        jax_results, jax_meta = io_tools.get_fitresult(jax, meta=True)
        for engine, meta in (("tf", tf_meta), ("jax", jax_meta)):
            details = meta.get("meta_info", {})
            print(engine, "meta_info", sorted(details), "input keys", sorted(meta.get("meta_info_input", {})))
            print(engine, "git_hash", details.get("git_hash"), "command", details.get("command"))
        compare_tree("full", tf_results, jax_results)
        # On this Poisson tensor, isolate the effect of using the optional
        # input covariance in the diagnostic without changing the fit.
        for name, mapping in jax_results["mappings"].items():
            channel = mapping["channels"]["ch1"]
            obs = channel["hist_nobs"].get().values().ravel()
            residual = channel["hist_prefit_inclusive"].get().values().ravel() - obs
            cov = mapping["hist_prefit_inclusive_cov"].get().values()
            input_cov = channel["cov_data_obs"].get().values().reshape(cov.shape)
            for kind, data_cov in (("poisson", np.diag(obs)), ("input", input_cov)):
                chi2 = residual @ np.linalg.solve(cov + data_cov, residual)
                print("prefit_chi2_recomputed", name, kind, chi2)
    with h5py.File(out / "tf/no_bb/fitresults.hdf5") as tf, h5py.File(out / "jax/no_bb/fitresults.hdf5") as jax:
        compare_tree("no_bb", io_tools.get_fitresult(tf), io_tools.get_fitresult(jax))
    for engine, baseline in (("tf", ref / "tf_full"), ("jax", out / "jax/full")):
        for case in ("no_hessian", "no_folds"):
            folder = out / engine / case
            rc = int((folder / "exit").read_text())
            print(engine, case, "exit", rc)
            if case == "no_folds":
                for line in (folder / "run.log").read_text().splitlines():
                    if "warn" in line.lower() and "fold" in line.lower():
                        print(engine, case, line)
            if rc:
                continue
            with h5py.File(baseline / "fitresults.hdf5") as fh, h5py.File(folder / "fitresults.hdf5") as ch:
                full = io_tools.get_fitresult(fh)
                result = io_tools.get_fitresult(ch)
                difference(f"{engine}/{case}/parms", full["parms"].get().values(), result["parms"].get().values())
                if case == "no_hessian":
                    for key in full["mappings"]:
                        def errors(fit):
                            channel = fit["mappings"][key]["channels"]["ch1"]
                            return np.sqrt(channel["hist_postfit_inclusive"].get().variances())
                        normal = errors(full)
                        skipped = errors(result)
                        ratio = skipped / normal
                        print(engine, key, "postfit sigma first bin", normal.flat[0], "noHessian", skipped.flat[0],
                              "min and max ratios", ratio.min(), ratio.max())


if __name__ == "__main__":
    report(Path(sys.argv[1]), Path(sys.argv[2]))
