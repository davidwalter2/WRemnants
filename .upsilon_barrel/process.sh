#!/bin/bash
set -eu
i=$SLURM_ARRAY_TASK_ID
if ((i<3)); then sample=data; n=3; j=$i
elif ((i<5)); then sample=pt0to8; n=2; j=$((i-3))
elif ((i<11)); then sample=pt8to13; n=6; j=$((i-5))
else sample=pt13toInf; n=20; j=$((i-11)); fi
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 PYTHONDONTWRITEBYTECODE=1
cd /work/submit/david_w/WRemnants
exec singularity exec --bind /work/submit,/ceph/submit,/home/submit,/cvmfs /cvmfs/unpacked.cern.ch/gitlab-registry.cern.ch/bendavid/cmswmassdocker/wmassdevrolling:v53 env PYTHONPATH="$PWD" python3 scripts/histmakers/upsilon_unfolding.py "$sample" .upsilon_barrel/inputs --shard "$j" --shards "$n" --threads 2 --barrel-only-absy 1.4
