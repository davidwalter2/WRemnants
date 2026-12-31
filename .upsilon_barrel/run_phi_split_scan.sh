#!/bin/bash
set -eu
cd /work/submit/david_w/WRemnants
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 MKL_NUM_THREADS=1 NUMEXPR_NUM_THREADS=1 PYTHONDONTWRITEBYTECODE=1
py=/home/submit/david_w/.claude/skills/cms-plots/.venv/bin/python
build=scripts/studies/quarkonia/build_upsilon_barrel.py
src=.upsilon_barrel/inputs
n=$SLURM_ARRAY_TASK_ID
out=.upsilon_barrel/phi_split_c$n
mkdir -p "$out/logs"
nice -n 10 "$py" "$build" train "$src" "$out" --training-directory .upsilon_barrel --fold-abs-phi \
    --abs-phi-edges-over-pi 0 .25 .375 .5 .625 .75 1 --n-costheta-bins "$n" > "$out/logs/train.log" 2>&1
for batch in "pt13toInf dy10to50 pt0to8 data" "pt8to13 dy2to10"; do
    jobs=()
    for sample in $batch; do
        nice -n 10 "$py" "$build" fill "$src" "$out" --sample "$sample" > "$out/logs/fill_$sample.log" 2>&1 &
        jobs+=("$!")
    done
    failed=0
    for pid in "${jobs[@]}"; do
        wait "$pid" || failed=1
    done
    if ((failed)); then exit 1; fi
done
nice -n 10 "$py" "$build" combine "$src" "$out" --gen-source .upsilon_kalman > "$out/logs/combine.log" 2>&1
