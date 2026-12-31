#!/usr/bin/env bash
set -euo pipefail
cd /work/submit/david_w/WRemnants
d=.upsilon_barrel/vp_dy
export SLURM_CPUS_PER_TASK=2
if [[ $# -eq 1 ]]; then
    export SLURM_ARRAY_TASK_ID=$1
    exec nice -n 10 bash scripts/studies/quarkonia/run_upsilon_background_scan.sh scan "$d" > "$d/logs/submit82_$1.log" 2>&1
fi
seq 36 310 | xargs -P 12 -n 1 bash "$d/run_submit82.sh"
