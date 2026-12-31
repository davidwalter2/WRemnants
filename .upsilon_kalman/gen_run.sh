#!/bin/bash
set -eu
repo=/work/submit/david_w/WRemnants
exec /cvmfs/cms.cern.ch/common/cmssw-el7 --command-to-run bash "$repo/scripts/studies/quarkonia/run_upsilon_prefsr.sh" "$1" "$repo/.upsilon_kalman/gen" "${SLURM_ARRAY_TASK_ID:-0}" 8000
