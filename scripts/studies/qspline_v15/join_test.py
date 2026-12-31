"""Cross-check point and folded paths with the independent SciPy reference."""

from fit import lr, np, out
import ROOT

ROOT.gInterpreter.ProcessLine(".O 3")
from wremnants.production import muon_calibration as m
from pathlib import Path

for fn in [
    m.common.calib_filepaths["quantile_splines_file"],
    out / "combined.npz",
    out / "K.npz",
    out / "Pi.npz",
    *(
        out / "extension" / (name + ".npz")
        for name in ("muon200", "K150", "Kquality", "Pi150", "Piquality")
    ),
]:
    z = lr.ResponseModel(str(fn))
    r = m.make_quantile_spline_response(str(fn))
    err = np.zeros(4)
    jumps = np.zeros(4)
    n = 0
    for i, j in np.ndindex(len(z.eta_edges) - 1, 2):
        for p in [3.0, 38.0, 90.0, 199.0]:
            ev = r.muon(p, i, j)
            points = []
            for typ in ("pix", "nopix"):
                c = z.cell(typ, i, j)
                for s in (-1, 1):
                    start = c.junction([p])[s][0]
                    t = start + s * np.array([0.0, 1e-10, 0.01, 0.15, 0.45, 0.51, 1.2])
                    vals = np.array(c.Q(t, c.pt_functions(np.full(len(t), p))))
                    jumps = np.maximum(jumps, abs(vals[:, 0] - vals[:, 1]) / (1 + abs(vals[:, 0])))
                    assert np.all(vals[1] > 0)
                    points.extend(vals[0])
            q = np.sort(points)
            expected = np.stack(z.evaluate("all", i, j, p, q), axis=1)
            actual = []
            for v in q:
                y = ev(v)
                actual.append([y.F, y.f, y.fp, y.fpp])
            err = np.maximum(err, np.max(abs(actual - expected) / (1 + abs(expected)), axis=0))
            n += len(q)
    print(fn, n, "jump", jumps, "error", err, flush=True)
    assert np.max(err) < 1.0e-4 and np.max(jumps) < 1.0e-4
