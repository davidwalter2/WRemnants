"""Compare paired tensors cell by cell and measure split-template noise in the signal process."""

from pathlib import Path
import json
import h5py
import hdf5plugin
import numpy as np

root = Path("/ceph/submit/data/user/d/david_w/WMassAnalysis/rabbit_results/261221_v9PointDebias")


def compare(tag):
    signal = "Z" if tag == "z" else "W"
    with h5py.File(root / (tag + "_point") / "input.hdf5") as a, h5py.File(
        root / (tag + "_folded") / "input.hdf5"
    ) as b:
        report = {}
        for key in (
            "hsysts",
            "hprocs",
            "hsystsnoconstraint",
            "hconstraintweights",
            "hdata_obs",
            "hnorm",
            "hnorm_folds",
            "hsumw",
            "hsumw2",
            "hsumw2_folds",
        ):
            x, y = a[key][:], b[key][:]
            if np.array_equal(x, y):
                report[key] = 0
            else:
                report[key] = float(abs(x - y).max())
                np.testing.assert_allclose(x, y, atol=1e-10, rtol=1e-10)
        print(tag, report, flush=True)
        groups = dict(zip(a["hsystgroups"].asstr(), a["hsystgroupidxs"]))
        nb, np_, ns = a["hlogk"].attrs["original_shape"]
        assert tuple(a["hlogk_folds"].attrs["original_shape"]) == (2, nb, np_, ns)
        j = list(a["hprocs"].asstr()).index(signal)
        family = {
            label: groups[label]
            for label in ("scaleCrctn", "resolutionCrctn", "scaleClosCrctn", "scaleClosACrctn")
        }
        ind = np.concatenate(list(family.values()))
        assert len(np.unique(ind)) == len(ind)
        non = np.ones(ns, bool)
        non[ind] = False
        names = a["hsysts"].asstr()[:]
        norm = a["hnorm"][:].reshape(nb, np_)[:, j].clip(min=0.0)
        ncell = nb * np_ * ns
        vals = np.zeros((2, 3, nb, len(ind)))
        for i in range(3):
            changed = np.zeros(ns)
            dkey = "hlogk_folds" if i else "hlogk"
            start = max(0, i - 1) * ncell
            for lo in range(0, nb, 256):
                hi = min(lo + 256, nb)
                sl = slice(start + lo * np_ * ns, start + hi * np_ * ns)
                x, y = [f[dkey][sl].reshape(-1, np_, ns) for f in (a, b)]
                assert np.isfinite(x).all() and np.isfinite(y).all()
                changed = np.maximum(changed, abs(x - y).max(axis=(0, 1)))
                for k, m in enumerate((x, y)):
                    vals[k, i, lo:hi, :] = m[:, j, :][:, ind]
            diff = names[(changed > 1e-10) & non]
            report["changed_other" + str(i)] = [len(diff), float(changed[non].max()), diff[:6].tolist()]
            print(tag, i, report["changed_other" + str(i)], flush=True)
        for label, ids in family.items():
            idx = np.isin(ind, ids)
            regions = {"all": np.ones(nb, bool)}
            if signal == "W":
                regions.update(sr=np.arange(nb) % 6 == 2, sb=np.arange(nb) % 6 != 2)
            for region, mask in regions.items():

                def weighted_square(v):
                    return (v[:, mask, :][:, :, idx] ** 2 * norm[None, mask, None]).sum(axis=1)

                den = weighted_square(vals[:, 0])
                num = weighted_square(0.5 * (vals[:, 1] - vals[:, 2]))
                ratio = np.sqrt(np.divide(num, den, out=np.full_like(num, np.nan), where=den > 0))
                report[label + "_" + region] = np.nanmedian(ratio, axis=1).tolist()
        print(tag, report["resolutionCrctn_all"], flush=True)
        return report


def check_cell():
    """Verify the single-cell edit independently of the builder's group selection."""
    with h5py.File(root / "post/input.hdf5") as src, h5py.File(root / "post-cell/input.hdf5") as alt:
        for key in ("hsysts", "hprocs", "hnorm", "hnorm_folds", "hsumw2_folds", "hdata_obs"):
            np.testing.assert_array_equal(src[key][:], alt[key][:])
        nb, np_, ns = src["hlogk"].attrs["original_shape"]
        names = src["hsysts"].asstr()[:]
        response = np.array([s.startswith(("Scale_", "ScaleClos", "Resolution_")) for s in names])
        assert response.sum() == 289
        # Ax, eta = 0.2-0.3, 50-51 GeV, positive charge.
        i = np.ravel_multi_index((26, 24, 1, 1, 0), (48, 32, 2, 2, 3))
        assert i == 10281
        idx = i * np_ + src["hprocs"].asstr()[:].tolist().index("Z")
        changed = [0, 0]
        for start in range(0, nb * np_, 2048):
            end = min(start + 2048, nb * np_)
            part = slice(start*ns, end*ns)
            full = src["hlogk"][part].reshape(-1, ns)
            np.testing.assert_array_equal(full.ravel(), alt["hlogk"][part])
            for f in range(2):
                shift = f * nb * np_ * ns
                rows = slice(shift + part.start, shift + part.stop)
                expected = src["hlogk_folds"][rows].reshape(-1, ns)
                actual = alt["hlogk_folds"][rows]
                changed[f] += int(np.count_nonzero(expected.ravel() != actual))
                if start <= idx < end:
                    expected[idx-start, response] = full[idx-start, response]
                np.testing.assert_array_equal(actual, expected.ravel())
        assert min(changed) > 0
        return changed


if __name__ == "__main__":
    reports = {tag: compare(tag) for tag in ("z", "gen", "clean")}
    (root / "validation.json").write_text(json.dumps(reports, indent=2))
    (root / "cell_check.json").write_text(json.dumps(check_cell()))
