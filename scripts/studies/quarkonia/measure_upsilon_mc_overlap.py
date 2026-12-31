"""Measure the shared finite-MC covariance of the MuOnia and single-muon detector templates."""

import argparse
import json
from collections import defaultdict
from pathlib import Path

import h5py
import numpy as np
import uproot

from measure_upsilon_trigger_overlap import IDENTITY, KEY_DTYPE, MUONIA_COLUMNS
from singlemu_upsilon_binning import DetectorGrid, RECO_COLUMNS
from wremnants.upsilon_quantiles import AngularMap
from wremnants.upsilon_samples import LUMINOSITY_FB


def selected(rows, grid, muonia):
    keys, bins, wts, chunks, pts, masses = [], [], [], [], [], []
    file_sets = []
    columns = MUONIA_COLUMNS if muonia else RECO_COLUMNS
    weights = ["weight", "prefireNom"] if muonia else ["nominal_weight"]
    for ichunk, row in enumerate(rows):
        with uproot.open(row["path"], handler=uproot.source.file.MemmapSource) as f:
            if muonia:
                paths = json.loads(str(f["metadata"]))["files"]
            else:
                paths = json.loads(Path(row["path"]).with_name("job.json").read_text())["filepaths"]
            file_sets.append(set(paths))
            for a in f["Events"].iterate([*IDENTITY, *columns, *weights], step_size="16 MB", library="np"):
                index = grid.indices(*(a[k] for k in columns))
                if muonia:
                    cell, theta, phi = index
                    index = np.where(cell >= 0, (cell*grid.n_costheta_bins+theta)*grid.n_phi_bins+phi, -1)
                    w = a["weight"].astype(float)*a["prefireNom"].astype(float)
                else:
                    w = a["nominal_weight"].astype(float)*row["pb_per_weight"]
                use = index >= 0
                key = np.empty(use.sum(), dtype=KEY_DTYPE)
                for field in IDENTITY:
                    key[field] = a[field][use]
                keys.append(key)
                bins.append(index[use].astype(np.int32))
                wts.append(w[use])
                chunks.append(np.full(len(key), ichunk, dtype=np.int32))
                pts.append(a["pt" if muonia else "ptll"][use])
                masses.append(a["mass" if muonia else "mll"][use])
    if not keys:
        return (np.empty(0, dtype=KEY_DTYPE), np.empty(0, dtype='i4'), np.empty(0),
                np.empty(0, dtype='i4'), np.empty(0), np.empty(0), file_sets)
    keys = np.concatenate(keys)
    order = np.argsort(keys)
    return (keys[order], *(np.concatenate(x)[order] for x in (bins, wts, chunks, pts, masses)), file_sets)


def match(mu, sm):
    mk, _, _, mc, mp, mm, mf = mu
    sk, _, _, sc, sp, smass, sf = sm
    lo = np.searchsorted(mk, sk, side="left")
    hi = np.searchsorted(mk, sk, side="right")
    n = hi-lo
    j = np.repeat(np.arange(len(sk)), n)
    i = lo[j] + np.arange(len(j)) - np.repeat(np.cumsum(n)-n, n)
    common = np.array([[not a.isdisjoint(b) for b in sf] for a in mf])
    ok = common[mc[i], sc[j]]
    discarded = int((~ok).sum())
    i, j = i[ok], j[ok]
    ambiguous = (np.bincount(i, minlength=len(mk))[i] > 1) | (np.bincount(j, minlength=len(sk))[j] > 1)
    if ambiguous.any():
        conflict = np.flatnonzero(ambiguous)
        print("First conflicting candidates (Mu/SM indices, pT, mass):",
              [(int(i[k]), int(j[k]), float(mp[i[k]]), float(sp[j[k]]), float(mm[i[k]]), float(smass[j[k]]))
               for k in conflict[:10]], flush=True)
    return i, j, discarded, int(ambiguous.sum())


def summarize(bins, weights, n):
    return np.asarray([np.bincount(bins, x, minlength=n) for x in (weights, weights**2)])


def sparse(pairs, products):
    keys, inverse, counts = np.unique(pairs, return_counts=True, return_inverse=True)
    return keys, np.bincount(inverse, products, minlength=len(keys)), counts


def main(args):
    inventory = json.loads((args.singlemu/"inventory.json").read_text())
    mug = AngularMap.load(args.muonia_grid)
    smg = DetectorGrid.read(args.singlemu/"grid.hdf5")
    nr = len(mug.cells)*mug.n_costheta_bins*mug.n_phi_bins
    mc_lumi = 1000*LUMINOSITY_FB
    sm_lumi = 1000*inventory["lumi_fb"]
    grouped = defaultdict(list)
    for row in inventory["shards"]:
        if not row["is_data"]:
            name = row["sample"].removesuffix("_2016PostVFP")
            name = {"Zmumu2to10":"dy2to10", "Zmumu10to50":"dy10to50"}.get(name, name)
            grouped[name].append(row)
    covariance, pairs, marginal_sm, diagnostic = [], [], {}, {}
    for name, rows in sorted(grouped.items()):
        if args.sample and args.sample != name:
            continue
        mpaths = sorted(args.muonia_skims.glob(f"{name}_*of*.root"))
        if not mpaths:
            if rows[0]["process"] not in ("Y1S", "Y2S", "Y3S", "Charmonium"):
                raise ValueError(f"Missing MuOnia background input for {name}")
            continue
        mu = selected([dict(path=p) for p in mpaths], mug, True)
        sm = selected(rows, smg, False)
        mu_sum = summarize(mu[1], mu[2], nr)
        with h5py.File(args.muonia_templates/f"fill_{name}.hdf5") as ref:
            for observed, col in zip(mu_sum, ("nominal_pb", "sumw2_pb2")):
                np.testing.assert_allclose(observed, ref[col][:].sum(axis=0), rtol=2e-9, atol=3e-14)
        proc = rows[0]["process"]
        marginal_sm.setdefault(proc, np.zeros((2, smg.nreco)))
        marginal_sm[proc] += summarize(sm[1], sm[2], smg.nreco)
        i, j, discarded, ambiguous = match(mu, sm)
        files_mu, files_sm = set.union(*mu[-1]), set.union(*sm[-1])
        if not files_mu & files_sm:
            raise ValueError(f"No common input paths for {name}, e.g. {min(files_mu)} and {min(files_sm)}")
        pair = smg.nreco*mu[1][i].astype(np.int64) + sm[1][j]
        product = (mu[2][i]*mc_lumi)*(sm[2][j]*sm_lumi)
        pairs.append(pair)
        covariance.append(product)
        diag = dict(events_muonia=len(mu[0]), events_singlemu=len(sm[0]), shared=len(i),
                    common_input_files=len(files_mu & files_sm), muonia_files=len(files_mu),
                    singlemu_files=len(files_sm), disjoint_source_pairs=discarded, ambiguous_pairs=ambiguous,
                    sum_weight_product=float(product.sum()))
        diagnostic[name] = diag
        print(name, json.dumps(diag), flush=True)

    if any(x["ambiguous_pairs"] for x in diagnostic.values()):
        raise ValueError("Multiple same-ID matches sharing input files need disambiguation before covariance publication")
    if not args.sample:
        with h5py.File(args.singlemu/"fit/barrel_response.hdf5") as f:
            processes = json.loads(f.attrs["processes"])
            for proc, values in marginal_sm.items():
                indices = [processes.index(proc)]
                if proc == "DY":
                    indices.append(processes.index("DYFeedIn"))
                for obs, key in zip(values, ("nominal_pb", "sumw2_pb2")):
                    np.testing.assert_allclose(obs, f[key][:][indices].sum(axis=0), rtol=2e-9, atol=3e-14)
    key, product, count = sparse(np.concatenate(pairs), np.concatenate(covariance))
    mi, si = np.divmod(key, smg.nreco)
    tmp = args.output.with_suffix(".part.hdf5")
    with h5py.File(tmp, "w") as f:
        for k, arr in (("muonia_bin", mi), ("singlemu_bin", si), ("count", count), ("sum_weight_product", product)):
            f.create_dataset(k, data=arr, compression="gzip")
        f.attrs.update(sample_diagnostics=json.dumps(diagnostic), muonia_lumi_pb_inverse=mc_lumi,
                       singlemu_lumi_pb_inverse=sm_lumi, muonia_grid=str(args.muonia_grid.resolve()),
                       muonia_templates=str(args.muonia_templates.resolve()), singlemu=str(args.singlemu.resolve()))
    tmp.replace(args.output)
    print(f"Shared {count.sum():,} selected MC entries in {len(key):,} bin pairs; "
          f"sum of weight products {product.sum():,.4f} events²", flush=True)


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("output", type=Path)
    p.add_argument("--singlemu", type=Path, default=Path(".upsilon_singlemu_pt200"))
    p.add_argument("--muonia-skims", type=Path, default=Path(".upsilon_barrel/prefire_bkg"))
    p.add_argument("--muonia-templates", type=Path, default=Path(".upsilon_barrel/prefire_lumi"))
    p.add_argument("--muonia-grid", type=Path, default=Path(".upsilon_barrel/highpt_125/angular_map.hdf5"))
    p.add_argument("--sample")
    main(p.parse_args())
