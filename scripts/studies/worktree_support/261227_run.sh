#!/bin/bash
# usage: 261227_run.sh "<cmd>" ; runs inside the container in the 261227_insituDelta worktree
WT=/work/submit/david_w/WRemnants_wt/261227_insituDelta
export APPTAINER_BIND="/tmp,/home/submit,/work/submit,/scratch/submit,/ceph/submit,/cvmfs,/etc/grid-security,/run,/work/submit/david_w/WRemnants/wremnants-data:${WT}/wremnants-data"
export GIT_CONFIG_COUNT=1 GIT_CONFIG_KEY_0=diff.ignoreSubmodules GIT_CONFIG_VALUE_0=all
exec singularity exec /cvmfs/unpacked.cern.ch/gitlab-registry.cern.ch/bendavid/cmswmassdocker/wmassdevrolling:latest bash -c "cd ${WT} && source setup.sh >/dev/null && $1"
