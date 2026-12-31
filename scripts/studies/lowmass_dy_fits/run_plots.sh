#!/usr/bin/env bash
set -euo pipefail
cd /work/submit/david_w/WRemnants
export APPTAINER_BIND=/tmp,/run,/home/submit,/work/submit,/scratch/submit,/ceph/submit,/cvmfs
export APPTAINERENV_OPENBLAS_NUM_THREADS=2 APPTAINERENV_OMP_NUM_THREADS=2
export APPTAINERENV_MPLCONFIGDIR=/tmp/lowmass_dy_mpl
export APPTAINERENV_CUDA_VISIBLE_DEVICES=
singularity exec /cvmfs/unpacked.cern.ch/gitlab-registry.cern.ch/bendavid/cmswmassdocker/wmassdevrolling:latest \
  bash -c 'source setup.sh >/dev/null; exec python scripts/studies/lowmass_dy_fits/plot_comparisons.py --manifest scripts/studies/lowmass_dy_fits/comparison_manifest.json --outdir /home/submit/david_w/public_html/WMass/261115_mw_lowMassDY "$@"' bash "$@"
