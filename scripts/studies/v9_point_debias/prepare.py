"""Drop efficiency parameters in two-fold dense Rabbit tensors, or share just their responses."""

import sys
from pathlib import Path
import h5py
import hdf5plugin
import numpy as np

A = Path("/ceph/submit/data/user/d/david_w/WMassAnalysis")
B = A / "rabbit_results"
O = B / "261221_v9PointDebias"
case = sys.argv[1]


def source(tag):
    if tag in ("post", "pre"):
        return (
            A
            / f"261216_lowMassVetoFits/inputs/WMass_eta_pt_charge_relIso_mt_{tag}_abcd_debiased/WMass.hdf5"
        )
    if tag.startswith("z_"):
        return O / f"ZMassDilepton_etaAbsEta_mll_{tag}/ZMassDilepton.hdf5"
    sample, style = tag.split("_")
    return (
        B
        / ("261213_mwDiagnostics" if sample == "clean" else "261213_genFoldingProd")
        / f"WMass_eta_pt_charge_relIso_mt_{style}/WMass.hdf5"
    )


tag = case.split("-")[0]
src = source(tag)
dest = O / case / "input.hdf5"
dest.parent.mkdir(exist_ok=True, parents=True)
if dest.exists():
    sys.exit(0)
tmp = dest.with_suffix(".part")
print(src, dest, flush=True)
with h5py.File(src) as f, h5py.File(tmp, "w") as out:
    names = f["hsysts"].asstr()[:]
    groups = f["hsystgroups"].asstr()[:]
    indices = f["hsystgroupidxs"][:]
    eff = np.zeros(len(names), bool)
    eff[dict(zip(groups, indices))["muon_eff_all"]] = True
    assert all(
        not (s.startswith(("effStat_", "effSyst_", "upsilonIsoSF_")) ^ bool(a))
        for s, a in zip(names, eff)
    )
    keep = ~eff
    share = np.zeros(len(names), bool)
    if case.endswith("-shared"):
        keep[:] = True
        share = eff
    if case.endswith("-common"):
        share = np.array(
            [
                s.startswith(("Scale_correction_unc", "Resolution_correction_smearing_variation"))
                for s in names
            ]
        )
        assert share.sum() == 216, share.sum()
    low = None
    if case.endswith(("-response", "-other", "-reslow", "-res0low", "-cell")):
        response = np.zeros(len(names), bool)
        for label in ("resolutionCrctn", "scaleCrctn", "scaleClosCrctn", "scaleClosACrctn"):
            response[dict(zip(groups, indices))[label]] = True
        assert response.sum() == 289 and not np.any(eff & response)
        share = (~response & keep) if case.endswith("-response") else response
        if case.endswith("-cell"):
            procs = f["hprocs"].asstr()[:].tolist()
            low = np.zeros((18432, len(procs)), bool)
            low[10281, procs.index("Z")] = True
            low = low.ravel()
        if case.endswith("low"):
            sw, sw2 = f["hsumw"][:], f["hsumw2"][:]
            active = (f["hsumw2_folds"][:].reshape(2, -1) > 0).any(axis=0)
            low = active & (sw**2 < 30 * sw2)
            assert low.sum() == 28302
            if case.endswith("-res0low"):
                share = names == "Resolution_correction_smearing_variation0"
                assert share.sum() == 1
    if case.endswith("-iso"):
        keep = ~np.array([s.startswith(("effStat_iso_", "effSyst_iso_")) for s in names])
    remap = np.where(keep, np.cumsum(keep) - 1, -1)
    print(
        "eff",
        eff.sum(),
        "shared",
        share.sum(),
        "retained",
        keep.sum(),
        "original",
        len(names),
        flush=True,
    )
    assert all(keep[f["hnoiidxs"][:]]) and all(
        s in names[keep] for s in f["hsystsnoconstraint"].asstr()[:]
    )
    out.attrs["source"] = str(src)
    out.attrs["case"] = case
    for k in f:
        if k not in (
            "hlogk",
            "hlogk_folds",
            "hconstraintweights",
            "hsysts",
            "hsystgroups",
            "hsystgroupidxs",
            "hnoiidxs",
        ):
            f.copy(k, out)
    out["hnoiidxs"] = remap[f["hnoiidxs"][:]].astype("i4")
    out.create_dataset("hsysts", data=f["hsysts"][:][keep], dtype=f["hsysts"].dtype)
    out["hconstraintweights"] = f["hconstraintweights"][:][keep]
    out["hconstraintweights"].attrs["original_shape"] = np.array([keep.sum()])
    ids = [remap[ix][keep[ix]].astype("i4") for ix in indices]
    live = [i for i, x in enumerate(ids) if len(x)]
    out.create_dataset("hsystgroups", data=f["hsystgroups"][:][live], dtype=f["hsystgroups"].dtype)
    g = out.create_dataset("hsystgroupidxs", (len(live),), dtype=h5py.vlen_dtype(np.dtype("i4")))
    for j, i in enumerate(live):
        g[j] = ids[i]
    n = len(names)
    m = keep.sum()
    for k in ("hlogk", "hlogk_folds"):
        x = f[k]
        shape = x.attrs["original_shape"]
        assert shape[-1] == n and len(shape) == (3 if k == "hlogk" else 4)
        nr = x.size // n
        y = out.create_dataset(
            k,
            (nr * m,),
            dtype=x.dtype,
            chunks=(min(m * 192, nr * m),),
            **hdf5plugin.Blosc(cname="lz4", clevel=2, shuffle=1),
        )
        y.attrs["original_shape"] = np.r_[shape[:-1], m]
        stride = f["hlogk"].size // n
        for block in range(0, nr, stride):
            for i in range(0, stride, 3072):
                j = min(stride, i + 3072)
                a = x[(block + i) * n : (block + j) * n].reshape(-1, n)
                if k == "hlogk_folds" and share.any():
                    rows = np.s_[:, share] if low is None else np.ix_(low[i:j], share)
                    a[rows] = f["hlogk"][i * n : j * n].reshape(-1, n)[rows]
                y[(block + i) * m : (block + j) * m] = np.ascontiguousarray(a[:, keep]).ravel()
        print(k, y.attrs["original_shape"], flush=True)
    assert set(f.keys()) == set(out.keys())
    for key in ("hdata_obs", "hnorm", "hnorm_folds", "hsumw", "hsumw2", "hsumw2_folds"):
        np.testing.assert_array_equal(f[key][:], out[key][:])
    assert np.array_equal(out["hsysts"].asstr()[:], names[keep])
tmp.replace(dest)
