#!/bin/bash
#SBATCH --job-name=upsilon_singlemu
#SBATCH --array=0-167%14
#SBATCH --cpus-per-task=12
#SBATCH --mem=22G
#SBATCH --time=10:00:00
#SBATCH --partition=submit
#SBATCH --output=/work/submit/david_w/WRemnants/.upsilon_singlemu/slurm_full_%A_%a.log
set -euo pipefail
cd /work/submit/david_w/WRemnants
exec .upsilon_singlemu/run_compute.sh run --threads "${SLURM_CPUS_PER_TASK}" --jobs "${SLURM_ARRAY_TASK_ID}"
