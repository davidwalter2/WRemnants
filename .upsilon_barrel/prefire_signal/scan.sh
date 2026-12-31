#!/bin/bash
set -euo pipefail
cd /work/submit/david_w/WRemnants
out=.upsilon_barrel/prefire_signal/inputs
export APPTAINER_BIND=/tmp,/run,/home/submit,/work/submit,/scratch/submit,/ceph/submit,/cvmfs
export APPTAINERENV_PYTHONPATH="$PWD:$PWD/wums:$PWD/narf"
export APPTAINERENV_OPENBLAS_NUM_THREADS=1 APPTAINERENV_OMP_NUM_THREADS=1 APPTAINERENV_MKL_NUM_THREADS=1 APPTAINERENV_CUDA_VISIBLE_DEVICES='' APPTAINERENV_PYTHONDONTWRITEBYTECODE=1
img=/cvmfs/unpacked.cern.ch/gitlab-registry.cern.ch/bendavid/cmswmassdocker/wmassdevrolling:latest
for sample in pt13toInf pt8to13 pt0to8; do
  case "$sample" in pt13toInf) n=20;; pt8to13) n=6;; pt0to8) n=2;; esac
  for ((i=0;i<n;i++)); do
     while (( $(jobs -pr | wc -l) >= 5 )); do wait -n; done
     nice -n 12 singularity exec "$img" python3 -u scripts/histmakers/upsilon_unfolding.py "$sample" "$out" --shard "$i" --shards "$n" --threads 2 --muon-prefiring-map > ".upsilon_barrel/prefire_signal/logs/scan_${sample}_${i}.log" 2>&1 &
  done
done
while (( $(jobs -pr | wc -l) )); do wait -n; done
