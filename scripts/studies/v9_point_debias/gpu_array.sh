#!/bin/bash
set -eu
: "${SLURM_JOB_ID:?}" "${CUDA_VISIBLE_DEVICES:?}"
[[ $CUDA_VISIBLE_DEVICES != *,* ]]
echo "$CUDA_VISIBLE_DEVICES $(hostname)"
uptime
free -g
nvidia-smi --query-gpu=index,uuid,memory.used,memory.total,utilization.gpu --format=csv
nvidia-smi --query-compute-apps=gpu_uuid,pid,used_memory --format=csv
# Keep array indices consistent with the fit logs.
tasks=(
    [0]=gen_point:off [1]=gen_point:min30 [2]=gen_point:standard [3]=gen_folded:standard
    [8]=post-shared:min30 [11]=post-response:off [12]=post-other:off [13]=post-shared:off_check
    [14]=post:bound [15]=post:min3 [16]=post:ordinary [17]=post-other:standard
    [18]=post-response:standard [19]=post-shared:standard
    [22]=gen_point:ordinary [23]=gen_folded:ordinary [24]=z_point:ordinary [25]=z_folded:ordinary
    [26]=post-cell:off [27]=gen_folded:off [28]=gen_folded:min30
    [29]=post:off [30]=post:min30 [31]=post:standard
    [32]=pre:off [33]=pre:min30 [34]=pre:standard
    [35]=clean_point:off [36]=clean_folded:off [37]=clean_point:standard
    [38]=clean_folded:standard [39]=post-reslow:off [40]=post-res0low:off [41]=post-common:off
    [42]=post-shared:off
)
case "$SLURM_ARRAY_TASK_ID" in
    13|19) export FIT_SCOPE='^(Fake|massShift|Scale|Resolution|CMS_|pixel|effStat_iso|effSyst_iso).*';;
    26) export FIT_SCOPE='^(Fake|massShift|Scale|Resolution|CMS_|pixel).*';;
    8|11|12|14|15|16|17|18|22|23|39|40) export FIT_SCOPE='^Fake_.*';;
esac
exec bash scripts/studies/v9_point_debias/fit.sh "$CUDA_VISIBLE_DEVICES" "${tasks[$SLURM_ARRAY_TASK_ID]}"
