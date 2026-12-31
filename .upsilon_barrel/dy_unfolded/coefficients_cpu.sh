#!/usr/bin/env bash
set -euo pipefail
cd /work/submit/david_w/WRemnants
export APPTAINER_BIND=/tmp,/run,/home/submit,/work/submit,/scratch/submit,/ceph/submit,/cvmfs
export APPTAINERENV_OPENBLAS_NUM_THREADS=16 APPTAINERENV_OMP_NUM_THREADS=16 APPTAINERENV_MKL_NUM_THREADS=16 APPTAINERENV_TF_NUM_INTEROP_THREADS=1 APPTAINERENV_TF_NUM_INTRAOP_THREADS=16 APPTAINERENV_PYTHONDONTWRITEBYTECODE=1 APPTAINERENV_PYTHONPATH="$PWD:$PWD/rabbit:$PWD/wums:$PWD/narf"
export APPTAINERENV_CUDA_VISIBLE_DEVICES=""
img=/cvmfs/unpacked.cern.ch/gitlab-registry.cern.ch/bendavid/cmswmassdocker/wmassdevrolling:latest
nice -n 12 singularity exec "$img" bash scripts/studies/quarkonia/project_upsilon_coefficients.sh .upsilon_barrel/dy_unfolded .upsilon_barrel/dy_unfolded_spectra
