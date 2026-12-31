#!/bin/bash
set -euo pipefail
repo=/work/submit/david_w/WRemnants
stage="$repo/.upsilon_singlemu_pt200/rabbit_plot_pr"
cd "$stage"
export APPTAINER_BIND=/tmp,/run,/work/submit,/home/submit,/cvmfs
export APPTAINERENV_PYTHONPATH="$stage:$stage/tests:$repo/wums"
export APPTAINERENV_PYTHONDONTWRITEBYTECODE=1
export APPTAINERENV_OPENBLAS_NUM_THREADS=1 APPTAINERENV_OMP_NUM_THREADS=1
test -z "$(git diff --name-only)"
img=/cvmfs/unpacked.cern.ch/gitlab-registry.cern.ch/bendavid/cmswmassdocker/wmassdevrolling:latest
singularity exec "$img" git -C "$stage" commit -m "Show open-bin integrals alongside finite differential spectra"
git rev-parse HEAD
