#!/bin/bash
set -eu
i=$SLURM_ARRAY_TASK_ID
# Interleave slices so compatibility issues surface in both during the first wave.
if ((i<192 && i%2==0)); then sample=dy2to10; shard=$((i/2)); n=96
elif ((i<192)); then sample=dy10to50; shard=$((i/2)); n=160
else sample=dy10to50; shard=$((i-96)); n=160; fi
cd /work/submit/david_w/WRemnants
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 PYTHONDONTWRITEBYTECODE=1
exec singularity exec --bind /work/submit,/scratch/submit,/home/submit,/cvmfs /cvmfs/unpacked.cern.ch/gitlab-registry.cern.ch/bendavid/cmswmassdocker/wmassdevrolling:v53 env PYTHONPATH="$PWD:$PWD/wums" python3 scripts/histmakers/upsilon_dy.py scan "$sample" .upsilon_barrel/inputs --manifest .upsilon_kalman/dyraw/manifest.json --shard "$shard" --shards "$n" --threads 2 --barrel-only-absy 1.4
