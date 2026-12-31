#!/bin/bash
set -eo pipefail
S=/work/submit/david_w/WRemnants/scripts/studies/v9_point_debias
img=/cvmfs/unpacked.cern.ch/gitlab-registry.cern.ch/bendavid/cmswmassdocker/wmassdevrolling:v72
exec singularity exec --bind /home/submit,/work/submit,/ceph/submit,/cvmfs "$img" env OPENBLAS_NUM_THREADS=1 BLOSC_NTHREADS=2 python3 -u "$S/validate.py"
