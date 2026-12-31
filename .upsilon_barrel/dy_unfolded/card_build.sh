#!/usr/bin/env bash
set -euo pipefail
cd /work/submit/david_w/WRemnants
export APPTAINER_BIND=/tmp,/run,/home/submit,/work/submit,/scratch/submit,/ceph/submit,/cvmfs
export APPTAINERENV_OPENBLAS_NUM_THREADS=4 APPTAINERENV_OMP_NUM_THREADS=4 APPTAINERENV_MKL_NUM_THREADS=4 APPTAINERENV_TF_NUM_INTEROP_THREADS=1 APPTAINERENV_TF_NUM_INTRAOP_THREADS=3 APPTAINERENV_PYTHONDONTWRITEBYTECODE=1 APPTAINERENV_PYTHONPATH="$PWD:$PWD/rabbit:$PWD/wums:$PWD/narf"
img=/cvmfs/unpacked.cern.ch/gitlab-registry.cern.ch/bendavid/cmswmassdocker/wmassdevrolling:latest
D=.upsilon_barrel/dy_unfolded
nice -n 12 singularity exec "$img" python -u scripts/studies/quarkonia/setup_upsilon_masked_rabbit.py build "$D" --baseline .upsilon_barrel/prefire_lumi/barrel_response.hdf5 --dy-response "$D/dy_response.hdf5"
