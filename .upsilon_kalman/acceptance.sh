#!/bin/bash
set -eu
cd /work/submit/david_w/WRemnants
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 MPLCONFIGDIR=/tmp/ups_eff_${SLURM_JOB_ID}
exec /home/submit/david_w/.claude/skills/cms-plots/.venv/bin/python scripts/studies/quarkonia/normalize_upsilon_response.py .upsilon_kalman
