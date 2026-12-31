#!/bin/bash
set -euo pipefail
cd /work/submit/david_w/WRemnants
export APPTAINER_BIND=/tmp,/run,/home/submit,/work/submit,/scratch/submit,/ceph/submit,/cvmfs
export APPTAINERENV_OPENBLAS_NUM_THREADS=1 APPTAINERENV_OMP_NUM_THREADS=1 APPTAINERENV_TF_NUM_INTEROP_THREADS=1 APPTAINERENV_TF_NUM_INTRAOP_THREADS=1
export APPTAINERENV_PYTHONDONTWRITEBYTECODE=1 APPTAINERENV_CUDA_VISIBLE_DEVICES=""
export APPTAINERENV_PYTHONPATH="$PWD:$PWD/narf:$PWD/rabbit:$PWD/wums:$PWD/scripts/studies/quarkonia:/opt/lhapdf/lib/python3.13/site-packages"
img=/cvmfs/unpacked.cern.ch/gitlab-registry.cern.ch/bendavid/cmswmassdocker/wmassdevrolling:latest
exec nice -n 15 singularity exec "$img" python "$@"
