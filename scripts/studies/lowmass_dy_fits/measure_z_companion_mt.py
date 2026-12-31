"""Measure Z companion veto probabilities and paired OS/SS differences in W-like mT.

Each leg is counted once in one of four mutually exclusive OS/SS outcomes.
The table uncertainties are statistical, with independent MC normalizations
held fixed and the background sumw2 included in the data subtraction.
"""
import argparse
import csv
import json
import math
from pathlib import Path

import h5py
import numpy as np
from scipy.stats import chi2
from wums import ioutils


DATA = "SingleMuon_2016PostVFP"
DY = "Zmumu_2016PostVFP"
CHARGES = ("plus", "minus")
MASK = np.array([[0, 0, 1, 1], [0, 1, 0, 1]])
BINS = {"inclusive": (0., np.inf), "mw": (0., 20., 40., np.inf),
        "wlike": (0., 22.5, 45., np.inf),
        "fine": (0., 20., 40., 60., 70., 80., 90., 100., 120., np.inf)}


def read_joint(folder, partial):
    samples, inventory = {}, {}
    prior_axes = None
    dz_cuts = set()
    for path in sorted(folder.glob("*shard_*.hdf5")):
        manifest = json.loads((folder/"manifests"/(path.stem.split("_")[-1]+".json")).read_text())
        with h5py.File(path, "r") as src:
            metadata = ioutils.pickle_load_h5py(src["meta_info"])
            dz_cuts.add(metadata["args"].get("zCompanionMaxDz"))
            if len(dz_cuts) != 1:
                raise ValueError(f"Mixed companion Δdz working points at {path}")
            names = {k for k in src if k.endswith("_2016PostVFP")}
            if names != set(manifest):
                raise ValueError(f"{path} disagrees with manifest datasets")
            for name in names:
                record = ioutils.pickle_load_h5py(src[name])
                ds, out = record["dataset"], record["output"]
                files = ds["filepaths"]
                xsec = None if ds["is_data"] else ds["xsec"]*record.get("gen_filter_eff", 1.)
                meta = inventory.setdefault(name, dict(files=set(), sumw=0., xsec=xsec, lumi=0.))
                if (sorted(files) != sorted(manifest[name]) or len(files) != len(set(files))
                        or meta["files"].intersection(files) or meta["xsec"] != xsec):
                    raise ValueError(f"Invalid shard coverage or cross section for {name} in {path}")
                meta["files"].update(files)
                meta["sumw"] += record["weight_sum"]
                meta["lumi"] += record.get("lumi", 0.)
                legs = []
                for q in CHARGES:
                    h = out[f"zcomp_{q}_joint"].get()
                    raw = out[f"zcomp_{q}_joint_raw"].get()
                    if h.axes.name != ("mt","passIso","failOS","failSS","mass"):
                        raise ValueError(f"Unexpected axes {h.axes.name}")
                    axes = tuple(h.axes[axis].edges for axis in ("mt","mass"))
                    if prior_axes is None:
                        prior_axes = axes
                    for now,old in zip(axes,prior_axes):
                        np.testing.assert_array_equal(now,old)
                    a = np.stack([h.values(), h.variances(), raw.values()], axis=-1)
                    np.testing.assert_allclose(raw.sum(flow=True).value, a[...,2].sum(), atol=1e-8)
                    if ds["is_data"]:
                        np.testing.assert_array_equal(a[...,0],a[...,2])
                    # For passIso=True, summing both matched SS outcomes must recover
                    # the event definition of the existing Z mass plot, bin by bin.
                    if f"zcomp_{q}_zmass" in out:
                        old = out[f"zcomp_{q}_zmass"].get()
                        np.testing.assert_allclose(a[:,1,:,:,:,0].sum(axis=(0,2)),
                                                   old.values(), atol=1e-7, rtol=1e-8)
                    legs.append(a)
                if name in samples:
                    samples[name] += legs
                else:
                    samples[name] = np.stack(legs)
    if not {DATA,DY} <= set(samples):
        raise ValueError("Both data and DY are required")
    lumi = inventory[DATA]["lumi"]
    expected = json.loads((folder/"input_summary.json").read_text())
    if not partial:
        if len(list(folder.glob("*shard_*.hdf5"))) != expected["shards"]:
            raise ValueError("Missing production shards")
        np.testing.assert_allclose(lumi, expected["luminosity_fb"], rtol=1e-7)
        if {k:len(v["files"]) for k,v in inventory.items()} != {k:v["files"] for k,v in expected["datasets"].items()}:
            raise ValueError("Incomplete manifest coverage")
    for name,a in samples.items():
        m = inventory[name]
        w = 1. if name == DATA else 1000*lumi*m["xsec"]/m["sumw"]
        a[...,0] *= w
        a[...,1] *= w**2
    return samples, prior_axes, lumi, dz_cuts.pop()


def rates(a):
    """OS and SS marginal fractions, including their shared-event covariance."""
    y, v = a[:,:2].T
    n = y.sum()
    if n <= 0:
        return np.full(2,np.nan),np.full((2,2),np.nan)
    f = (MASK @ y) / n
    g = (MASK - f[:,None]) / n
    return f, (g * v) @ g.T


def ratios(f, vf, m, vm):
    # An empty or nonpositive weighted denominator does not measure a ratio.
    # Keep signed data-minus-background numerators, including negative ones.
    m = np.where(m > 0, m, np.nan)
    with np.errstate(divide="ignore",invalid="ignore"):
        r = f / m
        d_data, d_mc = 1./m, -f/m**2
        return r, d_data[:,None]*vf*d_data + d_mc[:,None]*vm*d_mc


def error(v): return math.sqrt(max(0.,v)) if np.isfinite(v) else np.nan


def pair_ratio(values,covariance):
    a,b = values
    if b <= 0:
        return np.nan,np.nan
    g = np.array([1./b,-a/b**2])
    return a/b,error(g@covariance@g)


def write_table(out, rows):
    with out.open("w",newline="") as f:
        writer = csv.DictWriter(f,fieldnames=list(rows[0]))
        writer.writeheader()
        writer.writerows(rows)


def compare_to_uncapped(out, baseline):
    """Check nested selections and compute conditional retention with its covariance."""
    keys = ("mass_window", "binning", "mt_low", "mt_high", "charge", "isolation")
    def load(path):
        groups = {}
        with (path/"joint_counts.csv").open() as f:
            for row in csv.DictReader(f):
                group = groups.setdefault(tuple(row[k] for k in keys), {})
                cells = group.setdefault(row["sample"], np.full((4, 3), np.nan))
                idx = 2*int(row["fail_os"]) + int(row["fail_ss"])
                cells[idx] = [float(row[k]) for k in ("yield_value", "sumw2", "raw")]
        return groups

    old, new = load(baseline), load(out)
    if old.keys() != new.keys():
        raise ValueError("Different mT, isolation or Z-mass categories in comparison")
    output = []
    for key in new:
        prior, current = old[key], new[key]
        if prior.keys() != current.keys():
            raise ValueError(f"Different samples in {key}")
        for sample in prior:
            before, after = prior[sample], current[sample]
            np.testing.assert_allclose(after.sum(axis=0), before.sum(axis=0), rtol=1e-8, atol=1e-6,
                                       err_msg=f"Denominator changed in {key} {sample}")
            if after[3,2] > before[3,2]:
                raise ValueError(f"Number failing both signs increased in {key} {sample}")
        for group in (prior, current):
            sub = group["data"].copy()
            sub[:,0] -= group["background"][:,0]
            sub[:,1] += group["background"][:,1]
            group["subtracted"] = sub
        for sample in current:
            for sign, mask in zip(("OS","SS"), MASK.astype(bool)):
                y, v, n = current[sample][mask].sum(axis=0)
                y0, v0, n0 = prior[sample][mask].sum(axis=0)
                if n > n0 or v > v0 + max(1e-5, 1e-8*v0):
                    raise ValueError(f"Veto outcomes are not nested in {key} {sample} {sign}")
                f = y/y0 if y0 > 0. else np.nan
                ef = error(((1.-f)**2*v + f**2*max(0., v0-v))/y0**2) if y0 > 0. else np.nan
                output.append(dict(zip(keys, key), sample=sample, sign=sign, uncapped_fail=y0,
                                   capped_fail=y, retention=f, retention_error=ef))
    write_table(out/"dz_retention.csv", output)


def write_mass_spectra(path, groups, mt, mass):
    with path.open("w", newline="") as f:
        w = csv.writer(f)
        w.writerow(("binning","mt_low","mt_high","charge","isolation","fail_os","fail_ss",
                    "mass_low","mass_high","sample","yield_value","sumw2","raw"))
        for kind in ("inclusive","mw","wlike"):
            for lo,hi in zip(BINS[kind][:-1],BINS[kind][1:]):
                sl = slice(list(mt).index(lo), list(mt).index(hi))
                for name,h in groups.items():
                    array = h[:,sl].sum(axis=1)
                    for (q,i,o,s,m),y in np.ndenumerate(array[...,0]):
                        _,v,n = array[q,i,o,s,m]
                        w.writerow((kind,lo,hi,CHARGES[q],("fail","pass")[i],o,s,mass[m],
                                    mass[m+1],name,y,v,int(n)))


def summarize(key, region, rows, comparison, cells):
    data,z,bg = region["data"],region["dy"],region["background"]
    sub = data.copy()
    sub[:,0] -= bg[:,0]
    sub[:,1] += bg[:,1]
    # Raw MC counts have no common weight scale across datasets. Only the
    # raw data and MC components are exported, with their individual yields.
    for proc,arr in region.items():
        for idx,(y,v,n) in enumerate(arr):
            cells.append(dict(key,sample=proc,fail_os=idx//2,fail_ss=idx%2,
                              yield_value=y,sumw2=v,raw=int(n)))
    samps = dict(data=data,dy=z,background=bg,all_mc=z+bg,subtracted=sub)
    stats = {sample:rates(a) for sample,a in samps.items()}
    f,vf = stats["subtracted"]
    m,vm = stats["dy"]
    rf,vrf = ratios(f,vf,m,vm)
    sf,vsf = ratios(1.-f,vf,1.-m,vm)
    for j,sign in enumerate(("OS","SS")):
        select = MASK[j].astype(bool)
        row = dict(key,sign=sign)
        for sample,a in samps.items():
            row[sample+"_total"] = a[:,0].sum()
            row[sample+"_fail"] = a[select,0].sum()
            row[sample+"_fail_error"] = error(a[select,1].sum())
            row[sample+"_fail_fraction"] = stats[sample][0][j]
            row[sample+"_fail_fraction_error"] = error(stats[sample][1][j,j])
        row.update(failure_ratio=rf[j],failure_ratio_error=error(vrf[j,j]),
                   survival_sf=sf[j],survival_sf_error=error(vsf[j,j]))
        # Non-DY scale variation checks sensitivity to the mean subtracted
        # counts. It is separate from their MC statistical uncertainties.
        for label,bscale in (("down",.7),("up",1.3)):
            alt = data.copy()
            alt[:,0] -= bscale * bg[:,0]
            fa = rates(alt)[0][j]
            row["subtracted_fraction_bkg_"+label] = fa
        rows.append(row)
    pair = dict(key)
    for k,(r,v) in {**stats,"failure_ratio":(rf,vrf),"survival_sf":(sf,vsf)}.items():
        d = np.array([1.,-1.])
        pair[k+"_os_minus_ss"] = r[0]-r[1]
        pair[k+"_os_minus_ss_error"] = error(d@v@d)
        pair[k+"_os_over_ss"], pair[k+"_os_over_ss_error"] = pair_ratio(r,v)
        pair[k+"_cov_os_ss"] = v[0,1]
    comparison.append(pair)


def constant_tests(rows, groups, span, quantities):
    """Inverse-variance constant test on disjoint bins for a fixed charge."""
    samples = {}
    for r in rows:
        if r["binning"] not in ("mw","fine","wlike"):
            continue
        key = tuple(r[k] for k in groups)
        samples.setdefault(key,[]).append(r)
    results = []
    for k,items in samples.items():
        for val in quantities:
            a = np.array([[r[val], r[val+"_error"]] for r in items])
            a = a[np.isfinite(a).all(axis=1) & (a[:,1] > 0)]
            if len(a) < 2:
                continue
            y,sigma = a.T
            w = 1/sigma**2
            fit = np.average(y,weights=w)
            c2 = np.sum(((y-fit)/sigma)**2)
            results.append(dict(zip(groups,k), test=span,observable=val,n=len(a),
                                average=fit,average_error=1/np.sqrt(w.sum()),
                                chi2=c2,ndof=len(a)-1,p_value=chi2.sf(c2,len(a)-1)))
    return results


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("input",type=Path)
    parser.add_argument("output",type=Path)
    parser.add_argument("--partial",action="store_true",help="Process completed shards at their covered data luminosity")
    parser.add_argument("--compare-uncapped", type=Path, help="Existing measurement directory for the same full sample")
    args = parser.parse_args()
    samples, axes, lumi, max_dz = read_joint(args.input,args.partial)
    mt,mass = axes
    data = samples.pop(DATA)
    dy = samples.pop(DY)
    background = sum(samples.values(),start=np.zeros_like(dy))
    groups = dict(data=data,dy=dy,background=background)
    rows,pairs,cells = [],[],[]
    for mlo,mhi in ((60,120),(80,100)):
        mbin = slice(list(mass).index(mlo),list(mass).index(mhi))
        for label,bounds in BINS.items():
            for lo,hi in zip(bounds[:-1],bounds[1:]):
                mts = slice(list(mt).index(lo),list(mt).index(hi))
                for ic,charge in enumerate(CHARGES):
                    for ii,iso in enumerate(("fail","pass")):
                        region = {}
                        for category,h in groups.items():
                            # (mT, OS, SS, Z mass, yield/variance/raw) -> (four outcomes,stat)
                            region[category] = h[ic,mts,ii,:,:,mbin,:].sum(axis=(0,3)).reshape(4,3)
                        key = dict(mass_window=f"{mlo}_{mhi}",binning=label,mt_low=lo,mt_high=hi,
                                   charge=charge,isolation=iso)
                        summarize(key,region,rows,pairs,cells)
    fit_cols = ["subtracted_fail_fraction","dy_fail_fraction","failure_ratio","survival_sf"]
    c = constant_tests(rows,["mass_window","binning","charge","isolation","sign"],"across_mt",fit_cols)
    c += constant_tests(rows,["mass_window","binning","charge","mt_low","mt_high","sign"],"across_iso",fit_cols)
    c += constant_tests(pairs,["mass_window","binning","charge","isolation"],"across_mt",
                        ["subtracted_os_minus_ss","dy_os_minus_ss","failure_ratio_os_over_ss"])
    # Rows from different constancy tests have different grouping metadata.
    all_cols = dict.fromkeys(k for r in c for k in r)
    c = [{k:r.get(k) for k in all_cols} for r in c]
    args.output.mkdir(parents=True,exist_ok=True)
    write_table(args.output/"veto_rates.csv",rows)
    write_table(args.output/"os_ss_comparison.csv",pairs)
    write_table(args.output/"joint_counts.csv",cells)
    write_table(args.output/"constancy.csv",c)
    if args.compare_uncapped:
        compare_to_uncapped(args.output, args.compare_uncapped)
    write_mass_spectra(args.output/"joint_mass_spectra.csv",groups,mt,mass)
    dz_description = "" if max_dz is None else f", |Muon_dz[tag] - Muon_dz[companion]|<{max_dz:g} cm"
    definitions = dict(luminosity_fb=lumi, datasets=len(samples)+2, partial=args.partial,
                       max_abs_delta_dz_cm=max_dz,
                       data=DATA, signal=DY, backgrounds=sorted(samples),
                       rate="At least one qualifying KF OS (or SS) companion / all eligible legs, for fixed charge.",
                       data_signal="Data minus non-signal templates; variances of disjoint data and MC bins added.",
                       mT="W-like corrected recoil with opposite Z leg hidden; no mT or deltaPhi selection.",
                       errors="Statistical, delta-method with signed event weights and common OS/SS outcomes.",
                       constant_test="Inverse variance fit across disjoint mT or iso bins of each fixed charge, statistical errors only; Gaussian approximation. For near-zero or negative background-subtracted yields compare both mass windows and inspect template statistics.",
                       cuts=f"pT_KF>3, |eta_KF|<2.4, looseId, m(pair)<12, deltaR<1{dz_description}; both Z legs excluded.")
    (args.output/"rates_metadata.json").write_text(json.dumps(definitions,indent=2)+"\n")
    print(f"{lumi:.9f} fb-1, {len(samples)+2} datasets")


if __name__ == "__main__":
    main()
