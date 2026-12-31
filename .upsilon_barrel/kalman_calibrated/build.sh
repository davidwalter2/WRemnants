#!/usr/bin/env bash
set -euo pipefail
cd /work/submit/david_w/WRemnants
out=.upsilon_barrel/kalman_calibrated
export PYTHONPATH="$PWD:$PWD/wums:$PWD/narf:$PWD/rabbit" PYTHONDONTWRITEBYTECODE=1
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 MKL_NUM_THREADS=1
bash "$out/prepare.sh"
export APPTAINER_BIND=/tmp,/run,/home/submit,/work/submit,/scratch/submit,/ceph/submit,/cvmfs
export APPTAINERENV_OPENBLAS_NUM_THREADS=4 APPTAINERENV_MKL_NUM_THREADS=4 APPTAINERENV_OMP_NUM_THREADS=4 APPTAINERENV_TF_NUM_INTRAOP_THREADS=4 APPTAINERENV_TF_NUM_INTEROP_THREADS=1 APPTAINERENV_PYTHONDONTWRITEBYTECODE=1 APPTAINERENV_PYTHONPATH="$PYTHONPATH"
image=/cvmfs/unpacked.cern.ch/gitlab-registry.cern.ch/bendavid/cmswmassdocker/wmassdevrolling:latest
singularity exec "$image" python3 -u scripts/studies/quarkonia/setup_upsilon_masked_rabbit.py build "$out"
