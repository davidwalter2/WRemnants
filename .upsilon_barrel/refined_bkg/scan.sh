#!/usr/bin/env bash
set -euo pipefail
cd /work/submit/david_w/WRemnants
dir=.upsilon_barrel/refined_bkg
read -r sample shard n < <(sed -n "$((SLURM_ARRAY_TASK_ID+1))p" "$dir/shards.tsv")
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 PYTHONDONTWRITEBYTECODE=1
exec singularity exec --bind /tmp,/work/submit,/scratch/submit,/home/submit,/ceph/submit,/cvmfs /cvmfs/unpacked.cern.ch/gitlab-registry.cern.ch/bendavid/cmswmassdocker/wmassdevrolling:v53 env PYTHONPATH="$PWD:$PWD/wums" python3 -u scripts/histmakers/upsilon_dy.py scan "$sample" "$dir" --manifest "$dir/manifest.json" --shard "$shard" --shards "$n" --threads "$SLURM_CPUS_PER_TASK"
