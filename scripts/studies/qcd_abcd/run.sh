#!/bin/bash
# Run from the WRemnants checkout on a compute node.
set -e
export APPTAINER_BIND="/tmp,/home/submit,/work/submit,/scratch/submit,/ceph/submit,/cvmfs"
img=/cvmfs/unpacked.cern.ch/gitlab-registry.cern.ch/bendavid/cmswmassdocker/wmassdevrolling:latest
export OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 OMP_NUM_THREADS=1 PYTHONDONTWRITEBYTECODE=1
exec nice -n 10 singularity exec "$img" bash -c 'source setup.sh >/dev/null && exec python3 -u scripts/studies/qcd_abcd/skim.py "$@"' bash "$@"
