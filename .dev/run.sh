#!/bin/bash
# run a command inside the wmass container in the worktree
APPTAINER_BIND="/tmp,/home/submit,/work/submit,/scratch/submit,/ceph/submit,/cvmfs,/etc/grid-security,/run" singularity exec /cvmfs/unpacked.cern.ch/gitlab-registry.cern.ch/bendavid/cmswmassdocker/wmassdevrolling:latest bash -c "cd /work/submit/david_w/WRemnants_wt/261204_cfFolding && source setup.sh >/dev/null 2>&1 && export OPENBLAS_NUM_THREADS=8 TF_CPP_MIN_LOG_LEVEL=2 && $*"
