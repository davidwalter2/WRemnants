#!/bin/bash
# Run in an allocated Slurm V100 job, keeping the pinned WUMS writer on PYTHONPATH.
set -eo pipefail
s=$(dirname "$(realpath "$0")")
export APPTAINERENV_PYTHONPATH=/work/submit/david_w/WRemnants_wt/261216_lowMassVetoFits/wums
bash "$s/replay_update.sh" "$CUDA_VISIBLE_DEVICES" jax wums "$@"
