#!/bin/bash
#SBATCH --partition=submit
#SBATCH --cpus-per-task=1
#SBATCH --mem=4G
#SBATCH --time=00:30:00
#SBATCH --job-name=upsilon_mc_overlap
#SBATCH --output=.upsilon_singlemu_pt200/mc_overlap_%j.log
set -eu
cd "$SLURM_SUBMIT_DIR"
export APPTAINER_BIND=/tmp,/run,/home/submit,/work/submit,/scratch/submit,/ceph/submit,/cvmfs
export APPTAINERENV_PYTHONPATH="$PWD:$PWD/rabbit:$PWD/narf:$PWD/wums:/opt/lhapdf/lib/python3.13/site-packages"
export APPTAINERENV_OPENBLAS_NUM_THREADS=1 APPTAINERENV_OMP_NUM_THREADS=1 APPTAINERENV_MKL_NUM_THREADS=1
export APPTAINERENV_PYTHONDONTWRITEBYTECODE=1 APPTAINERENV_CUDA_VISIBLE_DEVICES=""
img=/cvmfs/unpacked.cern.ch/gitlab-registry.cern.ch/bendavid/cmswmassdocker/wmassdevrolling:latest
exec singularity exec "$img" python -u scripts/studies/quarkonia/measure_upsilon_mc_overlap.py .upsilon_singlemu_pt200/muonia_mc_overlap.hdf5
