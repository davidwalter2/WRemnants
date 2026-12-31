#!/usr/bin/env bash
set -euo pipefail
cd /work/submit/david_w/WRemnants
wd=.upsilon_barrel/pt_grid_1to2
out=.upsilon_barrel/pt_grid_study
for ((i=0;i<180;i++)); do
    if [[ -s "$wd/barrel_response.json" && -s "$wd/barrel_response.hdf5" ]]; then
        break
    fi
    sleep 10
done
test -s "$wd/barrel_response.json"
bash .upsilon_barrel/phi_split_scan/run_asimov.sh all "$wd" 0 > "$wd/asimov_fit.log" 2>&1
env OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 MKL_NUM_THREADS=1 MPLCONFIGDIR=/tmp/david_w_upsilon_plot_cache PYTHONDONTWRITEBYTECODE=1 PYTHONPATH=.:rabbit:wums     nice -n 10 /home/submit/david_w/.claude/skills/cms-plots/.venv/bin/python     scripts/studies/quarkonia/compare_upsilon_pt_asimov.py .upsilon_barrel/phi_split_c6 "$wd" "$out"
