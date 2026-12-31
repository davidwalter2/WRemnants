#!/bin/bash
# Make the two Z tensors and run both guard settings in one short allocation per response.
set -euo pipefail
S=$PWD/scripts/studies/v9_point_debias
styles=(z_point z_folded)
id=$SLURM_ARRAY_TASK_ID
style=${styles[$id]}
: "${CUDA_VISIBLE_DEVICES:?}"
[[ $CUDA_VISIBLE_DEVICES != *,* ]]
uptime
free -g
nvidia-smi --query-gpu=index,uuid,memory.used,memory.total,utilization.gpu --format=csv
nvidia-smi --query-compute-apps=gpu_uuid,pid,used_memory --format=csv
O=/ceph/submit/data/user/d/david_w/WMassAnalysis/rabbit_results/261221_v9PointDebias
if [[ ! -s $O/$style/input.hdf5 ]];then
    bash "$S/zsetup.sh"
    SLURM_ARRAY_TASK_ID=$((9+id)) bash "$S/prepare.sh"
fi
exec bash "$S/fit.sh" "$CUDA_VISIBLE_DEVICES" "$style:off" "$style:standard"
