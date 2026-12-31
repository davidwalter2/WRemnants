#!/bin/bash
set -eu
cd /work/submit/david_w/WRemnants
out=.upsilon_barrel/phi_folded
src=.upsilon_barrel/inputs
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 MKL_NUM_THREADS=1 PYTHONDONTWRITEBYTECODE=1
py=/home/submit/david_w/.claude/skills/cms-plots/.venv/bin/python
build=scripts/studies/quarkonia/build_upsilon_barrel.py
"$py" "$build" train "$src" "$out" --fold-abs-phi --training-directory .upsilon_barrel > "$out/logs/train.log" 2>&1
for batch in "pt13toInf dy10to50 pt0to8 data" "pt8to13 dy2to10"; do
    pids=()
    for sample in $batch; do
        "$py" "$build" fill "$src" "$out" --sample "$sample" > "$out/logs/fill_${sample}.log" 2>&1 &
        pids+=("$!")
    done
    for pid in "${pids[@]}"; do wait "$pid"; done
done
"$py" "$build" combine "$src" "$out" --gen-source .upsilon_kalman > "$out/logs/combine.log" 2>&1
