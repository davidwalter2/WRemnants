#!/usr/bin/env bash
set -euo pipefail
cd /work/submit/david_w/WRemnants
for ((i=0; i<180; ++i)); do
    if [[ -s .upsilon_barrel/y48_one/masked_asimov.json && -s .upsilon_barrel/y48_two/masked_asimov.json ]]; then
        exec env OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 MKL_NUM_THREADS=1 MPLCONFIGDIR=/tmp/david_w_upsilon_plot_cache \
            PYTHONPATH=.:rabbit:wums PYTHONDONTWRITEBYTECODE=1 nice -n 10 /home/submit/david_w/.claude/skills/cms-plots/.venv/bin/python \
            scripts/studies/quarkonia/compare_upsilon_rapidity_asimov.py .upsilon_barrel/y48_one .upsilon_barrel/y48_two .upsilon_barrel/y48_study
    fi
    sleep 10
done
exit 1
