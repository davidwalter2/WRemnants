#!/bin/bash
# SubMIT Slurm array. Pass a complete frozen DY skim filename for a single shard.
set -euo pipefail
cd "${SLURM_SUBMIT_DIR:-/work/submit/david_w/WRemnants}"
src=.upsilon_barrel/prefire_bkg
if [[ -n "${1:-}" ]]; then
    name=$1
else
    ordered=("$src"/dy2to10_*of*.root "$src"/dy10to50_*of*.root)
    name=$(basename "${ordered[${SLURM_ARRAY_TASK_ID:?}]}")
fi
dir=.upsilon_barrel/dy_unfolded/truth
if [[ -f "$dir/${name%.root}.json" ]]; then exit 0; fi
image=/cvmfs/unpacked.cern.ch/gitlab-registry.cern.ch/bendavid/cmswmassdocker/wmassdevrolling:latest
exec singularity exec --bind /tmp,/work/submit,/scratch/submit,/home/submit,/ceph/submit,/cvmfs "$image" \
    env PYTHONPATH="$PWD:$PWD/wums:$PWD/narf" PYTHONDONTWRITEBYTECODE=1 OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 \
    python3 -u scripts/histmakers/upsilon_dy_truth.py "$name" --threads "${SLURM_CPUS_PER_TASK:-6}"
