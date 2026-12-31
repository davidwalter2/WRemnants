#!/bin/bash
set -eu
cd /work/submit/david_w/WRemnants
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 PYTHONDONTWRITEBYTECODE=1 PYTHONPATH="$PWD:$PWD/wums"
sample=dy2to10
if ((SLURM_ARRAY_TASK_ID==1)); then sample=dy10to50; fi
exec ~/.claude/skills/cms-plots/.venv/bin/python -u scripts/histmakers/upsilon_dy.py normalize "$sample" .upsilon_barrel/inputs
