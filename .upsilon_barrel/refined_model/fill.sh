#!/usr/bin/env bash
set -euo pipefail
cd /work/submit/david_w/WRemnants
src=.upsilon_barrel/refined_bkg
out=.upsilon_barrel/refined_model
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 MKL_NUM_THREADS=1 PYTHONDONTWRITEBYTECODE=1 PYTHONPATH=.:wums
read -r sample _ < <(sed -n "$((SLURM_ARRAY_TASK_ID+1))p" "$src/shards.tsv")
test -s "$src/${sample}_normalization.json"
exec ~/.claude/skills/cms-plots/.venv/bin/python -u scripts/studies/quarkonia/build_upsilon_barrel.py fill "$src" "$out" --sample "$sample" --refined
