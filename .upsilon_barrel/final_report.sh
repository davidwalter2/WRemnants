#!/usr/bin/env bash
set -eu
cd /work/submit/david_w/WRemnants
export OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 OMP_NUM_THREADS=1 MPLCONFIGDIR=/tmp/ups_bar_finalplots
export PYTHONPATH="$PWD:$PWD/wums:$PWD/rabbit"
for i in {1..120}; do
    if [[ -s .upsilon_barrel/masked_observed.json && -s .upsilon_barrel/phi_shift/masked_observed.json ]]; then
        exec nice -n 12 /home/submit/david_w/.claude/skills/cms-plots/.venv/bin/python -u scripts/studies/quarkonia/diagnose_upsilon_barrel.py .upsilon_barrel --previous .upsilon_kalman
    fi
    sleep 5
done
exit 1
