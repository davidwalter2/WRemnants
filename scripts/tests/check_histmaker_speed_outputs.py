"""Check the saved 24-thread baseline and optimized outputs, including flow bins.
Run with setup.sh sourced. Compare stored fields with atol=rtol=1e-9.
"""

import numpy as np, h5py, glob, wums.ioutils as io, gc


def check(path):
    with h5py.File(path) as a, h5py.File(path.replace("_base_", "_opt_")) as b:
        print(path, list(a), list(b))
        assert set(a) - {"meta_info"} == set(b) - {"meta_info"}
        for p in set(a) - {"meta_info"}:
            x, y = [io.pickle_load_h5py(f[p]) for f in (a, b)]
            assert x["event_count"] == y["event_count"]
            x, y = x["output"], y["output"]
            assert set(x) == set(y)
            mx = mr = 0
            bad = 0
            largest = []
            for k in list(x):
                h, g = x.pop(k).get(), y.pop(k).get()
                assert h.axes == g.axes and h.storage_type == g.storage_type, k
                v = g.view(flow=True)
                largest.append((v.nbytes, k, v.shape, v.strides))
                for field in v.dtype.names or [None]:
                    va, vb = [t.view(flow=True) for t in (h, g)]
                    if field:
                        va, vb = va[field], vb[field]
                    for i in range(0, va.size, 500000):
                        u, w = [
                            (
                                np.asarray(t).ravel(order="K")[i : i + 500000]
                                if not field
                                else np.asarray(t).T.flat[i : i + 500000]
                            )
                            for t in (va, vb)
                        ]
                        assert np.isfinite(u).all() and np.isfinite(w).all(), k
                        d = abs(u - w)
                        mx = max(mx, d.max())
                        mr = max(mr, (d / np.maximum(abs(u), 1e-12)).max())
                        bad += np.count_nonzero(d > 1e-9 + 1e-9 * abs(u))
            print(p, len(largest), mx, mr, bad, sorted(largest, reverse=True)[:3])
            assert not bad, p


for f in sorted(
    glob.glob(
        "/ceph/submit/data/user/d/david_w/WMassAnalysis/histmaker_results/261210_histmakerSpeed_bench/clean_slurm/*_base_*.hdf5"
    )
):
    check(f)
    gc.collect()
