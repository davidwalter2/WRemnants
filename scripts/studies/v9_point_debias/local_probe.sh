#!/bin/bash
# One GPU per task on a previously checked host.
set -eo pipefail
gpu=$1
case $gpu in
  1) tag=post-reslow; id=13;;
  2) tag=post-res0low; id=14;;
esac
S=scripts/studies/v9_point_debias
export SLURM_ARRAY_TASK_ID=$id FIT_SCOPE='^Fake_.*'
bash "$S/prepare.sh"
bash "$S/fit.sh" "$gpu" "$tag:off"
