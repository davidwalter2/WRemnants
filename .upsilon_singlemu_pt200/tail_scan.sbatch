#!/bin/bash
#SBATCH --partition=submit
#SBATCH --cpus-per-task=4
#SBATCH --mem=8G
#SBATCH --time=00:25:00
#SBATCH --job-name=upsilon_pt200_grid
#SBATCH --output=/work/submit/david_w/WRemnants/.upsilon_singlemu_pt200/binning_%j.log
set -euo pipefail
cd "$SLURM_SUBMIT_DIR"
export APPTAINER_BIND=/tmp,/run,/home/submit,/work/submit,/scratch/submit,/ceph/submit,/cvmfs
export APPTAINERENV_PYTHONPATH="$PWD:$PWD/rabbit:$PWD/narf:$PWD/wums:/opt/lhapdf/lib/python3.13/site-packages"
export APPTAINERENV_OPENBLAS_NUM_THREADS=4 APPTAINERENV_OMP_NUM_THREADS=4 APPTAINERENV_MKL_NUM_THREADS=4
export APPTAINERENV_TF_NUM_INTEROP_THREADS=1 APPTAINERENV_TF_NUM_INTRAOP_THREADS=1
export APPTAINERENV_PYTHONDONTWRITEBYTECODE=1 APPTAINERENV_CUDA_VISIBLE_DEVICES=""
img=/cvmfs/unpacked.cern.ch/gitlab-registry.cern.ch/bendavid/cmswmassdocker/wmassdevrolling:latest
exec singularity exec "$img" python -u scripts/studies/quarkonia/compare_singlemu_lepton_pt.py "$@"
