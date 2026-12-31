#!/usr/bin/env bash
# Rerun just the JAX portion on submit82 using the TF controls from Slurm.
set -eo pipefail
here=$(dirname "$(realpath "$0")")
out=/ceph/submit/data/user/d/david_w/WMassAnalysis/261231_rabbitVerusJax/chi2/submit82
mkdir "$out"
ln -s ../tf "$out/tf"
image=/cvmfs/unpacked.cern.ch/gitlab-registry.cern.ch/bendavid/cmswmassdocker/wmassdevrolling:v72
timeout 600 singularity exec --bind /tmp,/work/submit,/ceph/submit,/home/submit,/cvmfs "$image" \
    taskset -c 184-187 nice -n 10 bash "$here/run.sh" inside retry 2>&1 | tee "$out/runner.log"
