import shutil, json, h5py, numpy as np, sys
from pathlib import Path
from types import SimpleNamespace
from singlemu_upsilon_response import build, fill_state, generator, STATES
from singlemu_upsilon_binning import DetectorGrid
from export_upsilon_reweighting import reference
p=Path(".upsilon_singlemu/pilot")
src=p/'grid.hdf5'
inclusive=p/'response_test_grid.hdf5'
if not src.exists():
    from singlemu_upsilon_binning import GEN_PT_EDGES, RECO_PT_EDGES
    p.mkdir(exist_ok=True)
    src=p/"response_only_detector_grid.hdf5"
    g=DetectorGrid(RECO_PT_EDGES,GEN_PT_EDGES)
    ng=len(g.cells)
    g.cell_offsets=np.arange(ng+1)*g.nphi*3
    g.band_offsets=np.tile(np.arange(g.nphi)*3, (ng,1))
    g.cos_cuts=np.tile(np.array([-1/3,1/3]), (ng,g.nphi,1))
    with h5py.File(src,"w") as f:
        for k in ("cell_offsets","band_offsets","cos_cuts","reco_pt_edges","gen_pt_edges","abs_y_edges","mass_edges","phi_edges"):
            f[k]=getattr(g,k)

shutil.copy(src,inclusive)
with h5py.File(inclusive, "r+") as f:
    del f["gen_pt_edges"]
    f["gen_pt_edges"]=[0., np.inf]
inv=Path(".upsilon_singlemu/pilot-inventory.json")
source=Path(".upsilon_mz_reweight/reference")
grid=DetectorGrid.read(src)
inventory=json.loads(inv.read_text())
for i,s in enumerate(STATES[:3],1):
    rows=[r for r in inventory["shards"] if r["process"]==s]
    rate,cov,info=reference(source, i, grid.gen_pt_edges,grid.abs_y_edges,4,rows[0]["xsec_pb"])
    h=np.zeros((*rate.shape,9))
    h[...,0],h[...,1]=rate,(2/3)*rate
    count,w2,rr,bb,oo,r,_,_,_,_=fill_state(grid,s,rows,h.reshape(-1,9))
    low=bb[:3]
    frac=np.cumsum(low,axis=-1) / low.sum(axis=-1)[:,None]
    print(f"pilot {s} 0–35 selected cumulative fractions: up to 23 {frac[:,1]} up to 25 {frac[:,2]} up to 28 {frac[:,3]} up to 30 {frac[:,4]}",flush=True)
    print("conditional rank per cell",np.linalg.matrix_rank(r),flush=True)
args=SimpleNamespace(grid=inclusive,inventory=inv,source=source,output=p/"check_modeled.hdf5")
build(args)
print("Response construction passed pilot",flush=True)
