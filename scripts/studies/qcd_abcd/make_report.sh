#!/bin/bash
# Run at the WRemnants root on a compute node. Pass the skim path and output directory.
set -e
export APPTAINER_BIND="/tmp,/home/submit,/work/submit,/scratch/submit,/ceph/submit,/cvmfs"
img=/cvmfs/unpacked.cern.ch/gitlab-registry.cern.ch/bendavid/cmswmassdocker/wmassdevrolling:latest
export OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 OMP_NUM_THREADS=1 PYTHONDONTWRITEBYTECODE=1 MPLBACKEND=Agg
if [ "$#" -eq 2 ]; then
    set -- "$@" --qcdStudy
fi
exec nice -n 10 singularity exec "$img" bash -c 'source setup.sh >/dev/null && exec python3 scripts/plotting/fakes/closure.py "$1" -o "$2" -f . --cmsDecor "Work in progress" -v 1 "${@:3}"' bash "$@"
