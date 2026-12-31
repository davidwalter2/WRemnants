#!/usr/bin/env bash
set -euo pipefail
cd /work/submit/david_w/WRemnants
out=.upsilon_barrel/kalman_calibrated
exec 8>"$out/response.lock"
flock -x 8
if [[ -e "$out/barrel_response.hdf5" ]]; then exit 0; fi
export PYTHONPATH="$PWD:$PWD/wums:$PWD/narf:$PWD/rabbit" PYTHONDONTWRITEBYTECODE=1
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 MKL_NUM_THREADS=1
/home/submit/david_w/.claude/skills/cms-plots/.venv/bin/python -u scripts/studies/quarkonia/apply_upsilon_mass_response.py --baseline .upsilon_barrel/dy_unfolded/barrel_response.hdf5 --angular-map .upsilon_barrel/highpt_125/angular_map.hdf5 --source .upsilon_barrel/prefire_signal/inputs --sidebands "$out/sidebands" --calibration .upsilon_dy_joint/calibration/kalman_mass_response.json --output "$out/barrel_response.hdf5"
