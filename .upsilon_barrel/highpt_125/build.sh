#!/bin/bash
set -euo pipefail
cd /work/submit/david_w/WRemnants
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 MKL_NUM_THREADS=1 NUMEXPR_NUM_THREADS=1 PYTHONDONTWRITEBYTECODE=1
py=/home/submit/david_w/.claude/skills/cms-plots/.venv/bin/python
src=.upsilon_kalman
out=.upsilon_barrel/highpt_125
build() { nice -n 10 "$py" scripts/studies/quarkonia/build_upsilon_barrel.py "$1" "$src" "$out" "${@:2}"; }
build prepare --detector-pt-edges 13 20 21 22 23 24 25 26 27 28 30 32 35 38 42 48 inf --abs-y-edges 0 0.55 1.25 2.4 --highpt-absy-min 1.25 --gen-pt-edges 0 20 22 24 26 28 32 38 48 inf
batch() {
    stage=$1; shift
    pids=()
    for sample in "$@"; do
        build "$stage" --sample "$sample" > "$out/logs/${stage}_$sample.log" 2>&1 &
        pids+=("$!")
    done
    failed=0
    for pid in "${pids[@]}"; do wait "$pid" || failed=1; done
    if ((failed)); then return 1; fi
}
batch accumulate pt13toInf dy10to50 pt8to13 dy2to10 pt0to8
build train --fold-abs-phi --abs-phi-edges-over-pi 0 .25 .375 .5 .625 .75 1 --n-costheta-bins 6
batch fill pt13toInf dy10to50 pt8to13 dy2to10 pt0to8 data
build combine --gen-source .upsilon_kalman
