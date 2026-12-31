#!/bin/bash
#SBATCH --job-name=upsilon_sm_pilot
#SBATCH --array=0-5%3
#SBATCH --cpus-per-task=2
#SBATCH --mem=8G
#SBATCH --time=00:35:00
#SBATCH --partition=submit
#SBATCH --output=/work/submit/david_w/WRemnants/.upsilon_singlemu/slurm_pilot_%A_%a.log
set -euo pipefail
cd /work/submit/david_w/WRemnants
exec .upsilon_singlemu/run_compute.sh run --threads "${SLURM_CPUS_PER_TASK}" --jobs "${SLURM_ARRAY_TASK_ID}"
