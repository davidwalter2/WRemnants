#!/bin/bash
# usage: run_in_container.sh "<command>"   (runs in the integration worktree, setup.sh sourced)
WT=${WT:-/work/submit/david_w/WRemnants_wt/261221_devIntegration}
export APPTAINER_BIND="/tmp,/home/submit,/work/submit,/scratch/submit,/ceph/submit,/cvmfs,/etc/grid-security,/run,/work/submit/david_w/WRemnants/wremnants-data:${WT}/wremnants-data"
exec singularity exec /cvmfs/unpacked.cern.ch/gitlab-registry.cern.ch/bendavid/cmswmassdocker/wmassdevrolling:latest bash -c "cd ${WT} && source setup.sh >/dev/null && $1"
