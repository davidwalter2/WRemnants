"""Joint Kalman-muon data, DY background and linearized Upsilon signal histograms."""
import argparse
import hashlib
import json
from pathlib import Path

import h5py
import numpy as np
import uproot

from build_upsilon_quantiles import BR_MUMU, MC, inputs
from make_upsilon_templates import MOMENTS, RECO, spin_basis
from wremnants.upsilon_samples import PB_PER_GEN_WEIGHT
from wremnants.upsilon_quantiles import AngularMap


def truth_grid(detector_cells):
    """At central |Y| follow the barrel pT grid; forward follow high-category pT."""
    grid = []
    for cat, y_probe, yl, yh in ((1, .6, 0., 1.25), (2, 2.2, 1.25, 2.4)):
        cat_id, low, high, _, _, mass_bin = detector_cells.T
        rows = detector_cells[(cat_id==cat) & (low<=y_probe) & (high>y_probe) & (mass_bin==0)]
        bounds = sorted((p,q) for p,q in rows[:,3:5])
        if not bounds or bounds[0][0]!=13 or not np.isinf(bounds[-1][1]) or any(
            x[1]!=y[0] for x,y in zip(bounds,bounds[1:])
        ):
            raise ValueError("Non-contiguous active truth pT range")
        grid.extend((yl,yh,p,q) for p,q in bounds)
    return np.array(grid)


def truth_bin(grid, pt, y):
    result = np.full(pt.shape,-1,dtype=np.int32)
    y = np.abs(y)
    for yl,yh in np.unique(grid[:,:2],axis=0):
        rows = np.flatnonzero(np.all(grid[:,:2]==(yl,yh),axis=1))
        ok = (y>=yl)&(y<yh)&(pt>=grid[rows[0],2])&np.isfinite(pt)
        result[ok] = rows[np.searchsorted(grid[rows,2],pt[ok],side="right")-1]
    return result


def fill_shard(path, sample, maps, grid, out, migration):
    ncell=len(grid)
    ntruth=4+3*ncell
    sig=sample in PB_PER_GEN_WEIGHT
    columns=["cat", *RECO, "weight"]
    if sig:
        columns+=["matched","state","genpt","geny","gencostheta","genphi"]
    keys,values=[],[]
    used=unmatched=out_rows=0
    norm=variance=0.
    with uproot.open(path,handler=uproot.source.file.MemmapSource) as f:
        out.attrs["metadata"]=str(f["metadata"])
        for a in f["Events"].iterate(columns,step_size=200000,library="np"):
            selected=(a["cat"]>0)&(a["pt"]>=13)
            if sig:
                unmatched += int(np.sum(selected & ~a["matched"]))
                selected &= a["matched"]
            if not selected.any():
                continue
            a={k:v[selected] for k,v in a.items()}
            cells,qc,qp=maps.indices(a["cat"],a["pt"],a["y"],a["mass"],a["costheta"],a["phi"])
            keep=cells>=0
            out_rows+=int((~keep).sum())
            a={k:v[keep] for k,v in a.items()}
            w=a["weight"].copy()
            r=(cells[keep]*maps.nquantiles+qc[keep])*maps.nquantiles+qp[keep]
            t=np.zeros(len(w),dtype=np.int64)
            basis=np.zeros((len(w),4))
            basis[:,0]=1
            if sig:
                s=a["state"]
                if not np.all((s>=1)&(s<=3)):
                    raise ValueError("Invalid matched Upsilon state")
                w*=PB_PER_GEN_WEIGHT[sample]*BR_MUMU[s]
                g=truth_bin(grid,a["genpt"],a["geny"])
                reco=truth_bin(grid,a["pt"],a["y"])
                # Axis index zero is outside the proposed generator domain.
                np.add.at(migration,(s-1,g+1,reco+1),w)
                good=g>=0
                t[:]=s
                t[good]=4+(s[good]-1)*ncell+g[good]
                basis[good]=spin_basis(a["gencostheta"][good],a["genphi"][good])
            weighted=w[:,None]*basis
            if not np.isfinite(weighted).all():
                raise ValueError(f"Nonfinite template weights in {path}")
            used+=len(w)
            norm+=w.sum()
            variance+=w@w
            k,inv=np.unique(r.astype(np.int64)*ntruth+t,return_inverse=True)
            keys.append(k)
            values.append(np.column_stack([np.bincount(inv, weights=b) for arr in
                                           (weighted, weighted**2) for b in arr.T]))
    k=np.concatenate(keys) if keys else np.empty(0,dtype=int)
    unique,inv=np.unique(k,return_inverse=True)
    v=np.concatenate(values) if values else np.empty((0,8))
    total=np.column_stack([np.bincount(inv,weights=b) for b in v.T])
    if not np.allclose(total[:,[0,4]].sum(axis=0),[norm,variance],rtol=1e-10):
        raise ValueError(f"Nominal or variance closure failed in {path}")
    for name,x in (("reco_index",unique//ntruth),("truth_index",unique%ntruth),
                   ("sumw",total[:,:4]),("sumw2",total[:,4:])):
        out.create_dataset(name,data=x,compression="lzf")
    out.attrs.update(used=used,unmatched=unmatched,outside_grid=out_rows)
    return used,out_rows,unmatched,norm


def build(directory):
    map_path=directory/"angular_map.hdf5"
    maps=AngularMap.load(map_path)
    grid=truth_grid(maps.cells)
    path=directory/"templates_quantiles.hdf5"
    tmp=path.with_suffix(".part.hdf5")
    migration=np.zeros((3,len(grid)+1,len(grid)+1))
    totals={}
    with h5py.File(tmp,"w") as out, h5py.File(map_path) as frozen:
        for key in ("cells","phi_cdf","costheta_cdf","mass_edges"):
            frozen.copy(key,out.require_group("detector"))
        out.attrs["map_sha256"]=hashlib.sha256(map_path.read_bytes()).hexdigest()
        out.attrs["moments"]=json.dumps(MOMENTS)
        out.attrs["reco_index"]="(cell * nquantiles + costheta_quantile_bin) * nquantiles + phi_quantile_bin"
        out.attrs["nquantiles"]=maps.nquantiles
        out.attrs["truth_index"]="0 data or DY; 1..3 matched signal outside truth grid; 4+(state-1)*ncells+cell"
        out["truth/cells"]=grid
        out["truth/cells"].attrs["columns"]="abs_y_lo,abs_y_hi,pt_lo_GeV,pt_hi_GeV"
        for sample in ["data",*MC]:
            results=[fill_shard(p,sample,maps,grid,out.create_group("shards/"+p.stem),migration)
                     for p in inputs(directory,sample)]
            total=np.sum(results,axis=0)
            totals[sample]=dict(used=int(total[0]),outside=int(total[1]),unmatched=int(total[2]),sumw=total[3])
            print(sample,totals[sample],flush=True)
        out["truth/matched_migration"]=migration
        out["truth/matched_migration"].attrs["dimensions"]="state,truth cell+1,detector kinematics in truth grid+1"
        out.attrs["totals"]=json.dumps(totals)
    with np.load(directory/"detector_cells.npz") as cells:
        if totals["data"]["used"]!=cells["data_counts"].sum():
            raise ValueError("Selected data fail closure with occupancy scan")
    tmp.replace(path)


if __name__=="__main__":
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument("directory",type=Path)
    build(p.parse_args().directory)
