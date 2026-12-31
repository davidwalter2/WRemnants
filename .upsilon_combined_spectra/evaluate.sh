#!/bin/bash
set -eu
cd /work/submit/david_w/WRemnants
export APPTAINER_BIND=/tmp,/run,/home/submit,/work/submit,/scratch/submit,/ceph/submit,/cvmfs
export APPTAINERENV_PYTHONPATH="$PWD:$PWD/rabbit:$PWD/narf:$PWD/wums:/opt/lhapdf/lib/python3.13/site-packages"
export APPTAINERENV_PYTHONDONTWRITEBYTECODE=1 APPTAINERENV_OPENBLAS_NUM_THREADS=4 APPTAINERENV_OMP_NUM_THREADS=4
exec singularity exec /cvmfs/unpacked.cern.ch/gitlab-registry.cern.ch/bendavid/cmswmassdocker/wmassdevrolling:latest python3 -u scripts/studies/quarkonia/combine_upsilon_spectra.py "$@"
