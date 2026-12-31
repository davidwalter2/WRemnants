#!/bin/bash
set -euo pipefail
cd /work/submit/david_w/WRemnants
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 MKL_NUM_THREADS=1
export PYTHONPATH="$PWD:$PWD/wums:$PWD/narf"
py=/home/submit/david_w/.claude/skills/cms-plots/.venv/bin/python
work=.upsilon_mz_validation
nice -n 15 "$py" "$work/preflight.py"
until [ "$(find "$work/runs" -name done.json | wc -l)" -eq 9 ]; do
    if grep -qE 'Traceback|CalledProcessError' "$work/dy.log" "$work/upsilon.log"; then
        exit 1
    fi
    sleep 30
done
nice -n 15 "$py" scripts/studies/quarkonia/validate_unfolded_mz.py merge --payload wremnants-data/data/reweighting/upsilon_prefsr_2016postVFP.json
nice -n 15 "$py" scripts/studies/quarkonia/report_mz_unfolded_upsilon.py
