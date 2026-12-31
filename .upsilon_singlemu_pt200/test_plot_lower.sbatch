#!/bin/bash
#SBATCH --partition=submit
#SBATCH --cpus-per-task=2
#SBATCH --mem=6G
#SBATCH --time=00:08:00
#SBATCH --job-name=rabbit_plot_unit
#SBATCH --output=/work/submit/david_w/WRemnants/.upsilon_singlemu_pt200/cli_unit_%j.log
set -eu
cd "$SLURM_SUBMIT_DIR"
export APPTAINER_BIND=/tmp,/work/submit,/home/submit,/cvmfs
export APPTAINERENV_PYTHONPATH="$PWD/rabbit:$PWD/wums:$PWD"
export APPTAINERENV_OPENBLAS_NUM_THREADS=1 APPTAINERENV_OMP_NUM_THREADS=1
export APPTAINERENV_TF_NUM_INTRAOP_THREADS=1 APPTAINERENV_TF_NUM_INTEROP_THREADS=1
export APPTAINERENV_MPLBACKEND=Agg
img=/cvmfs/unpacked.cern.ch/gitlab-registry.cern.ch/bendavid/cmswmassdocker/wmassdevrolling:latest
exec singularity exec "$img" python -m pytest -q rabbit/tests/test_plot_unfolded_comparison.py
