#!/bin/bash
# Arguments are the QCD skim, prompt W skim, plot folder and optional ROC mode.
set -e
export APPTAINER_BIND="/tmp,/home/submit,/work/submit,/scratch/submit,/ceph/submit,/cvmfs"
img=/cvmfs/unpacked.cern.ch/gitlab-registry.cern.ch/bendavid/cmswmassdocker/wmassdevrolling:latest
export OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 OMP_NUM_THREADS=1 PYTHONDONTWRITEBYTECODE=1 MPLBACKEND=Agg
exec nice -n 10 singularity exec "$img" bash -c 'source setup.sh >/dev/null && exec python3 scripts/plotting/roc_curve.py "$1" "${4:---promptSkim}" "$2" -o "$3" -f . --cmsDecor "Work in progress" -v 1' bash "$@"
