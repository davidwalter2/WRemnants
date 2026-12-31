#!/bin/bash
set -eu
cd /work/submit/david_w/WRemnants
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 MKL_NUM_THREADS=1 MPLCONFIGDIR=/tmp/ups_bar_${SLURM_JOB_ID} PYTHONDONTWRITEBYTECODE=1
samples=(pt0to8 pt8to13 pt13toInf dy2to10 dy10to50 data)
stage=$1
out=${2:-.upsilon_barrel}
src=${3:-.upsilon_barrel/inputs}
extra=()
if [[ $stage == accumulate || $stage == fill ]]; then extra=(--sample "${samples[$SLURM_ARRAY_TASK_ID]}"); fi
if [[ $out == */phi_shift ]]; then extra+=(--phi-origin 0.7853981633974483 --training-directory .upsilon_barrel); fi
exec /home/submit/david_w/.claude/skills/cms-plots/.venv/bin/python -u scripts/studies/quarkonia/build_upsilon_barrel.py "$stage" "$src" "$out" --gen-source .upsilon_kalman "${extra[@]}"
