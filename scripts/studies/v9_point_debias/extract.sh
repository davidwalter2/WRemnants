#!/bin/bash
set -eo pipefail
S=/work/submit/david_w/WRemnants/scripts/studies/v9_point_debias
img=/cvmfs/unpacked.cern.ch/gitlab-registry.cern.ch/bendavid/cmswmassdocker/wmassdevrolling:v72
export APPTAINER_BIND=/tmp,/home/submit,/work/submit,/ceph/submit,/scratch/submit,/cvmfs
exec singularity exec "$img" bash "$S/fit.sh" inside python3 "$S/extract.py"
