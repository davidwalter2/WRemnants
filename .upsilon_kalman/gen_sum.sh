#!/bin/bash
set -eu
cd /work/submit/david_w/WRemnants
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 PYTHONDONTWRITEBYTECODE=1 MPLCONFIGDIR=/tmp/ups_gen_${SLURM_JOB_ID}
exec /home/submit/david_w/.claude/skills/cms-plots/.venv/bin/python scripts/studies/quarkonia/make_upsilon_generator_templates.py .upsilon_kalman
