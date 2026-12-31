#!/usr/bin/env bash
set -euo pipefail
cd /work/submit/david_w/WRemnants
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 MKL_NUM_THREADS=1 PYTHONDONTWRITEBYTECODE=1
export PYTHONPATH=.:rabbit:wums MPLCONFIGDIR=/tmp/david_w_upsilon_plot_cache
exec nice -n 10 ~/.claude/skills/cms-plots/.venv/bin/python scripts/studies/quarkonia/report_upsilon_joint_fit.py .upsilon_barrel/refined_outputs .upsilon_barrel/refined_full "$@"
