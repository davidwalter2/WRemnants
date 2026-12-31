"""Compare the rabbit fits of make_tensor.py (without and with k-fold de-biasing) to the numpy fit. <cat> <outdir>"""

import os
import sys

import numpy as np

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from study import NOMINAL, ONE, cut, fit_data, load, total

import rabbit.io_tools as io

cat, out = sys.argv[1:]
z = load(cat)
f = fit_data(z, NOMINAL[cat])
t = total(f, z)
print(f"{cat} numpy : A 2NP {t[0]:.0f} +- {t[1]:.0f}, total nonprompt {t[4]:.0f} +- {t[5]:.0f}")
k = f.nm
ref, err = f.th[:k].copy(), np.sqrt(np.diag(f.cov))[:k]
mc = sum(cut(z["val_" + x], "A") for x in ONE)
for m in ("none", "kfold"):
    r = io.get_fitresult(f"{out}/{cat}/{m}/fitresults.hdf5")
    h = r["parms"].get()
    val = dict(zip(h.axes[0], zip(h.values(), np.sqrt(h.variances()))))
    v = np.array([val[f"{cat}_{n}"] for n in f.names[:k]])
    f.th[:k] = v[:, 0]
    a = f.signal(f.th, "A", fine=True)[0].sum()
    np1 = val["norm_1NP"]
    shapes = np.array([val[f"shape_1NP_{n[2:]}"][0] for n in f.lin_names]) * f.sigma[f.nm + f.nn]
    n1 = np.exp(0.1 * np1[0]) * (mc * np.exp(sum(s * b for s, b in zip(shapes, f.lin.values())))).sum()
    d = (v[:, 0] - ref) / err
    print(f"  rabbit {m:5s}: EDM {float(r['edmval']):.1e}, A 2NP {a:.0f}, total nonprompt {a+n1:.0f}; ln f {v[f.names.index('f')][0]:+.3f} +- {v[f.names.index('f')][1]:.3f} (numpy {ref[f.names.index('f')]:+.3f} +- {err[f.names.index('f')]:.3f}), 1NP scale {0.1*np1[0]:+.3f} +- {0.1*np1[1]:.3f}; largest shift to numpy {np.abs(d).max():.2f} sigma ({f.names[np.argmax(np.abs(d))]}), error ratio {np.median(v[:,1]/err):.3f}")
