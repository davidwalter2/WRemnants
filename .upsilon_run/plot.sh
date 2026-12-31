#!/bin/bash
set -eu
cd /work/submit/david_w/WRemnants
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 PYTHONDONTWRITEBYTECODE=1
export MPLCONFIGDIR="$(mktemp -d)"
exec /home/submit/david_w/.claude/skills/cms-plots/.venv/bin/python scripts/studies/quarkonia/plot_upsilon_unfolding.py .upsilon_run --outdir .upsilon_run/plots --stitching-factors /work/submit/areimers/zmass/codex_tasks/nanov15_followup/provenance/stitching_factors.json
