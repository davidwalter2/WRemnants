#!/usr/bin/env bash
# In v72, after the trainer exports its model, run e.g. disjoint ranges
# 4 35 2 and 5 35 2 on separate explicitly selected GPUs.
set -eo pipefail
out=${1:?follow-up area}
first=${2:?first file}
last=${3:?last file}
stride=${4:-1}
source setup.sh >/dev/null
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 MKL_NUM_THREADS=1 PYTHONDONTWRITEBYTECODE=1
deadline=$((SECONDS+1200))
until [[ -s "$out/training/train/model/flow_scripted.pt" ]]; do
    if (( SECONDS >= deadline )); then exit 1; fi
    sleep 5
done
python -u scripts/studies/muon_flow_training_size.py cache --study "$out" \
    --first "$first" --last "$last" --stride "$stride"
