#!/bin/bash
set -eu
cd /work/submit/david_w/WRemnants
export OPENBLAS_NUM_THREADS=2 OMP_NUM_THREADS=1 PYTHONDONTWRITEBYTECODE=1 MPLCONFIGDIR=/tmp/ups_angular_${SLURM_JOB_ID}
py=/home/submit/david_w/.claude/skills/cms-plots/.venv/bin/python
"$py" -u scripts/studies/quarkonia/make_upsilon_quantile_templates.py .upsilon_kalman
"$py" -u scripts/analysisTools/unfolding/check_upsilon_response.py .upsilon_kalman/templates_quantiles.hdf5 .upsilon_kalman/response_quantiles.json
