from pathlib import Path
import os, numpy as np

d = Path(os.environ["O"]) / "extension"
for k in ["J", "Y", "K", "Pi", "W", "Z"]:
    files = sorted(d.glob(k + "_????.npy"))
    x = np.concatenate([np.load(f) for f in files[: 6 if k in ["J", "Y"] else 90]])
    print(k, len(x), flush=True)
    p, e, c, h, q = x[:, :5].T
    if k in "WZ":
        print(np.histogram(p, [60, 80, 100, 120, 140, 160, 180, 190, 200, 210])[0], np.sum(h == 0))
        continue
    print(np.percentile(x, [1, 50, 99], axis=0).round(4))
    if k in ("J", "Y"):
        print("mass", np.histogram(x[:, 17], np.arange(8, 11, 0.1))[0])
    for sel in [q > 0, q < 0.9, q > 1.1, q > 1.5]:
        if not sel.any():
            continue
        print(sel.sum(), np.median(x[sel, 5:17], axis=0).round(5), x[sel, 9].mean())
