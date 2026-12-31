import os

os.environ["SUFFIX"] = ".pilot"
import fit
import numpy as np


def pilot(k):
    for f in sorted(fit.out.glob(k + "_*.npy")):
        yield int(f.stem.split("_")[1]), np.load(f, mmap_mode="r")


fit.data = pilot
for k in ["K", "J", "W"]:
    try:
        fit.fit(k)
    except Exception:
        import traceback

        traceback.print_exc()
