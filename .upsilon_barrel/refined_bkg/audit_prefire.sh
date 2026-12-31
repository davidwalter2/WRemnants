#!/bin/bash
set -euo pipefail
cd /work/submit/david_w/WRemnants
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 PYTHONDONTWRITEBYTECODE=1 PYTHONPATH=.
exec /home/submit/david_w/.claude/skills/cms-plots/.venv/bin/python scripts/analysisTools/unfolding/check_upsilon_prefiring.py .upsilon_barrel/refined_bkg/manifest.json .upsilon_barrel/refined_bkg/prefiring_inventory.json --workers 2
