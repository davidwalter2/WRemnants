"""Print the maximum constrained pull and current objective in diagnostic fits."""
import argparse
from pathlib import Path

import h5py
import hdf5plugin  # noqa: F401
import numpy as np


def inspect(base, snapshot):
    tag = snapshot.parent.name
    with h5py.File(next((base / "inputs").glob(f"WMass_*_{tag}/WMass.hdf5"))) as inp:
        names = inp["hsysts"].asstr()[:]
        mask = inp["hconstraintweights"][:] > 0
    with h5py.File(snapshot) as f:
        assert np.array_equal(names, f["parms"].asstr()[-len(names):])
        values = f["x"][-len(names):]
        index = np.argmax(np.where(mask, np.abs(values), 0))
        return {
            "test": snapshot.parents[1].name, "fit": tag,
            "reason": f.attrs["reason"], "iteration": int(f.attrs.get("iteration", -1)),
            "loss": float(f.attrs.get("loss", np.nan)), "largest": names[index],
            "pull": float(values[index]), "finite": bool(np.all(np.isfinite(values))),
        }


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("base", type=Path)
    args = p.parse_args()
    for path in sorted((args.base / "checks/fits").glob("*/*/fitresults_snapshot.hdf5")):
        print(inspect(args.base, path))
