#!/bin/bash
set -eu
cd /work/submit/david_w/WRemnants
export OPENBLAS_NUM_THREADS=4 OMP_NUM_THREADS=1 PYTHONDONTWRITEBYTECODE=1 MPLCONFIGDIR="${SLURM_TMPDIR:-/tmp}/upsilon-mpl-$SLURM_JOB_ID"
py=/home/submit/david_w/.claude/skills/cms-plots/.venv/bin/python
tag=${2:-selected}
override=()
if [[ -n "${1:-}" ]]; then override=(--truth-trial "$1"); fi
"$py" -u scripts/studies/quarkonia/make_upsilon_templates.py .upsilon_run .upsilon_run/plots/binning.json ".upsilon_run/templates_$tag.hdf5" "${override[@]}"
"$py" -u scripts/analysisTools/unfolding/check_upsilon_response.py ".upsilon_run/templates_$tag.hdf5" ".upsilon_run/response_$tag.json"
