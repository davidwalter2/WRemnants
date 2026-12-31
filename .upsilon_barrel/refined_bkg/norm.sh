#!/usr/bin/env bash
set -euo pipefail
cd /work/submit/david_w/WRemnants
dir=.upsilon_barrel/refined_bkg
read -r sample shard n < <(sed -n "$((SLURM_ARRAY_TASK_ID+1))p" "$dir/shards.tsv")
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 PYTHONDONTWRITEBYTECODE=1 PYTHONPATH=.:wums
exec ~/.claude/skills/cms-plots/.venv/bin/python -u scripts/histmakers/upsilon_dy.py normalize "$sample" "$dir" --manifest "$dir/manifest.json"
