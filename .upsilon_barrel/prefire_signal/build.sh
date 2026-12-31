#!/bin/bash
set -euo pipefail
cd /work/submit/david_w/WRemnants
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 MKL_NUM_THREADS=1 NUMEXPR_NUM_THREADS=1 PYTHONDONTWRITEBYTECODE=1 PYTHONPATH=.:wums
py=/home/submit/david_w/.claude/skills/cms-plots/.venv/bin/python
out=.upsilon_barrel/prefire_signal
q=scripts/studies/quarkonia/build_upsilon_barrel.py
pids=()
for sample in pt0to8 pt8to13 pt13toInf; do
   nice -n 10 "$py" -u "$q" fill "$out/inputs" "$out" --sample "$sample" > "$out/logs/fill_$sample.log" 2>&1 &
   pids+=("$!")
done
failed=0
for pid in "${pids[@]}"; do wait "$pid" || failed=1; done
((!failed))
nice -n 10 "$py" -u "$q" combine .upsilon_kalman "$out" > "$out/logs/combine.log" 2>&1
