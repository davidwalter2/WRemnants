#!/bin/bash
#SBATCH --partition=submit
#SBATCH --time=00:10:00
#SBATCH --mem=3G
#SBATCH --cpus-per-task=2
#SBATCH --job-name=upsilon_rcheck
#SBATCH --output=/work/submit/david_w/WRemnants/.upsilon_singlemu/pilot/response_validation.log
set -euo pipefail
cd /work/submit/david_w/WRemnants
exec bash .upsilon_singlemu/test_truth.sh .upsilon_singlemu/pilot_response_check.py
