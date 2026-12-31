#!/bin/bash
set -euo pipefail
cd /work/submit/david_w/WRemnants
export PYTHONPATH="$PWD:$PWD/wums:$PWD/narf" PYTHONDONTWRITEBYTECODE=1
export OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 OMP_NUM_THREADS=1
dir=.upsilon_barrel/dy_unfolded
until [[ $(find "$dir/truth" -maxdepth 1 -name '*.json' | wc -l) == 311 ]]; do
    if grep -q 'Traceback' "$dir/logs/compute.log"; then exit 1; fi
    sleep 15
done
nice -n 16 /home/submit/david_w/.claude/skills/cms-plots/.venv/bin/python -u scripts/studies/quarkonia/build_upsilon_dy_response.py
