#!/bin/bash
set -eu
cd /work/submit/david_w/WRemnants
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 MKL_NUM_THREADS=1 MPLCONFIGDIR=/tmp/upsilon_qplot_${SLURM_JOB_ID} PYTHONDONTWRITEBYTECODE=1
exec /home/submit/david_w/.claude/skills/cms-plots/.venv/bin/python -u scripts/studies/quarkonia/build_upsilon_quantiles.py .upsilon_kalman "$@"
