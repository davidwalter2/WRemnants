#!/bin/bash
#SBATCH --partition=submit
#SBATCH --array=0-1
#SBATCH --cpus-per-task=4
#SBATCH --mem=8G
#SBATCH --time=00:25:00
#SBATCH --job-name=upsilon_pt200_final_grid
#SBATCH --output=/work/submit/david_w/WRemnants/.upsilon_singlemu_pt200/final_grid_%A_%a.log
set -euo pipefail
cd "$SLURM_SUBMIT_DIR"
study=.upsilon_singlemu_pt200
if [[ "$SLURM_ARRAY_TASK_ID" == 0 ]]; then
    exec bash "$study/tail_scan.sbatch" "$study/inventory.json" "$study/full_grid_fine"
else
    exec bash "$study/tail_scan.sbatch" "$study/inventory.json" "$study/full_grid_angular" --tail 65 72.5 87.5 inf
fi
