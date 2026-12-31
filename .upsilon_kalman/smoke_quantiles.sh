#!/bin/bash
set -eu
cd /work/submit/david_w/WRemnants
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 PYTHONDONTWRITEBYTECODE=1
export MPLCONFIGDIR="/tmp/test_quantiles_${SLURM_JOB_ID}"
export PYTHONPATH="scripts/studies/quarkonia:."
py=/home/submit/david_w/.claude/skills/cms-plots/.venv/bin/python
work="/tmp/quantile_synthetic_${SLURM_JOB_ID}"
mkdir "$work"
"$py" - "$work" <<'PY'
import sys,h5py,numpy as np
from build_upsilon_quantiles import MC,raw_arrays
from pathlib import Path
d=Path(sys.argv[1])
rng=np.random.default_rng(55)
cells=[[cat,-1.25,1.25,13,np.inf,im] for cat in [1,2] for im in range(10)]
counts=np.arange(520,540)
raw=raw_arrays()
for x in raw.values(): x[:,0,:]=30.
np.savez(d/'detector_cells.npz',cells=cells,data_counts=counts,total_data_above_13=counts.sum(),**raw)
for s in MC:
 with h5py.File(d/f'quantiles_{s}.hdf5','w') as h:
  h['cells']=cells
  h['fine']=rng.uniform(.3,.9,(2,len(cells),32,32))
  h['holdout_sumw2']=np.ones((len(cells),32,32))
  for k,x in raw_arrays().items():
   x[:,1:,:]=rng.uniform(.001,.008,x[:,1:,:].shape)
   h['raw/'+k]=x
PY
"$py" scripts/studies/quarkonia/build_upsilon_quantiles.py "$work" finalize
ls -lh "$work/plots" | tail -5
