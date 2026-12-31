#!/usr/bin/env bash
# Usage on a compute worker: bash .../check_w_object_reference.sh <study> <plus|minus|score>
set -euo pipefail
study=${1:?pass the follow-up study directory}
task=${2:?pass plus, minus or score}
cd /work/submit/david_w/WRemnants
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 PYTHONDONTWRITEBYTECODE=1
python=/home/submit/david_w/.claude/skills/cms-plots/.venv/bin/python
case "$task" in
    plus|minus)
        shopt -s nullglob
        for i in 1 2 3 4; do
            inputs=("$study/w/$task/inputs/NanoV9MCPostVFP_${i}_"*.npz)
            [[ ${#inputs[@]} == 1 ]]
            "$python" scripts/studies/muon_flow_w_object_cdf.py "${inputs[0]}" --output-dir "$study/w/$task/cdf"
        done
        ;;
    score)
        "$python" scripts/studies/muon_flow_w_mass_score.py --study "$study" "${@:3}"
        ;;
    *)
        exit 2
        ;;
esac
