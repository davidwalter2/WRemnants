#!/bin/bash
set -eu
cd /work/submit/david_w/WRemnants
src=.upsilon_barrel/inputs
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 MKL_NUM_THREADS=1 PYTHONDONTWRITEBYTECODE=1
py=/home/submit/david_w/.claude/skills/cms-plots/.venv/bin/python
build=scripts/studies/quarkonia/build_upsilon_barrel.py
layout() {
    local n=$1
    local out=.upsilon_barrel/phi_folded_c$n
    "$py" "$build" train "$src" "$out" --n-costheta-bins "$n" --fold-abs-phi --training-directory .upsilon_barrel > "$out/logs/train.log" 2>&1 || return 1
    for batch in "pt13toInf dy10to50 pt0to8 data" "pt8to13 dy2to10"; do
        pids=()
        for sample in $batch; do
            "$py" "$build" fill "$src" "$out" --sample "$sample" > "$out/logs/fill_${sample}.log" 2>&1 &
            pids+=("$!")
        done
        failed=0
        for pid in "${pids[@]}"; do wait "$pid" || failed=1; done
        if [[ "$failed" -ne 0 ]]; then return 1; fi
    done
    "$py" "$build" combine "$src" "$out" --gen-source .upsilon_kalman > "$out/logs/combine.log" 2>&1
}
layout 6 &
p6=$!
layout 8 &
p8=$!
failed=0
wait "$p6" || failed=1
wait "$p8" || failed=1
exit "$failed"
