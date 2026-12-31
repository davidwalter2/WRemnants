#!/bin/bash
#SBATCH --job-name=wz8
#SBATCH --account=mit_general
#SBATCH --partition=mit_normal_gpu
#SBATCH --nodes=1
#SBATCH --gpus-per-node=h200:1
#SBATCH --cpus-per-task=8
#SBATCH --mem=224G
#SBATCH --time=06:00:00
#SBATCH --output=/home/david_w/orcd/pool/wmass/wz8_261221/logs/%x-%j.out
set -eo pipefail
module load apptainer 2>/dev/null || module load apptainer/1.5.2
pool=/home/david_w/orcd/pool/wmass
export WZ_ENGAGING=${WZ_ENGAGING:-$pool/wz8_261221}
cd "$WZ_ENGAGING"
date
hostname
nvidia-smi --query-gpu=index,name,memory.total,memory.used,utilization.gpu --format=csv
echo "Job $SLURM_JOB_ID on GPU $CUDA_VISIBLE_DEVICES"
if [[ ${SLURM_RESTART_COUNT:-0} -gt 0 && -d $2 ]]; then
    mv -- "$2" "$2.interrupted-$SLURM_JOB_ID-$SLURM_RESTART_COUNT"
fi
exec apptainer exec --nv --bind "$pool:$pool" "$pool/images/wmassdev.sif" \
    bash "$WZ_ENGAGING/scripts/wz_run.sh" inside "$1" "$2" "$WZ_ENGAGING/inputs/$3" "$4" "${5:-128}" "${6:-tf-trust-exact}"
