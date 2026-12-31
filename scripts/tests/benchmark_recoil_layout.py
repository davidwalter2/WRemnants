"""Compare default and contiguous recoil tensor fills on narf 51ee1df.

Run with setup.sh sourced and four CPUs. Each pair alternates the order.
The timer covers GetValue including copy-back, excluding booking. Synthetic
weights are dense. The first pair includes cold JIT costs.
"""

import ROOT, hist, numpy as np, time, inspect, gc

ROOT.ROOT.EnableImplicitMT(4)
import narf.histutils as hu

src = (
    inspect.getsource(hu._histo_boost)
    .replace(
        "view = _hist.view(flow = True)",
        'view = _hist.tmp = np.zeros((1500,36864),order="F").T.reshape(_hist.view(flow=True).shape,order="F")',
    )
    .replace(
        "res._GetPtr()\n            return res._hist\n",
        "res._GetPtr()\n            np.copyto(res._hist.view(flow=True), res._hist.tmp)\n            return res._hist\n",
    )
)
assert "np.copyto" in src and "tmp = np.zeros" in src
ns = dict(vars(hu))
exec(src, ns)


def trial(f, n, bins):
    df = (
        ROOT.RDataFrame(n)
        .Define("x", f"int((rdfentry_*2654435761ULL % 1000000007ULL)%{bins})")
        .Define(
            "t",
            "Eigen::TensorFixedSize<double,Eigen::Sizes<1500>> t; for(int i=0;i<1500;++i)t(i)=1.+(i%101)*0.0001; return t;",
        )
    )
    axes = []
    cols = []
    stride = 1
    for j, d in enumerate([48, 32, 2, 3, 2, 2]):
        axes.append(hist.axis.Integer(0, d, flow=False))
        cols.append("x" + str(j))
        df = df.Define(cols[-1], f"int((x/{stride})%{d})")
        stride *= d
    r = f(
        df,
        "bench",
        axes,
        cols + ["t"],
        storage=hist.storage.Double(),
        force_atomic=True,
    )
    t = time.perf_counter()
    h = r.GetValue()
    elapsed = time.perf_counter() - t
    v = h.view(flow=True)
    print(
        n,
        bins,
        "contiguous" if hasattr(h, "tmp") else "default",
        v.strides,
        round(elapsed, 4),
    )
    return v


a, b = hu._histo_boost, ns["_histo_boost"]
for size in (36864,):
    for f, g in [(a, b), (b, a), (a, b), (b, a)]:
        u = trial(f, 250000, size)
        v = trial(g, 250000, size)
        assert np.array_equal(u, v)
        del u, v
        gc.collect()
