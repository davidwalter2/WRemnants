#!/usr/bin/env bash
set -euo pipefail
cd /work/submit/david_w/WRemnants
dir=.upsilon_barrel/refined_bkg/validation
export APPTAINER_BIND=/tmp,/run,/home/submit,/work/submit,/ceph/submit,/scratch/submit,/cvmfs
export APPTAINERENV_PYTHONPATH="$PWD/rabbit:$PWD/wums:$PWD/narf:$PWD:$PWD/scripts/studies/quarkonia"
export APPTAINERENV_OPENBLAS_NUM_THREADS=1 APPTAINERENV_OMP_NUM_THREADS=1 APPTAINERENV_MKL_NUM_THREADS=1
export APPTAINERENV_TF_NUM_INTRAOP_THREADS=1 APPTAINERENV_TF_NUM_INTEROP_THREADS=1
export APPTAINERENV_CUDA_VISIBLE_DEVICES="" APPTAINERENV_PYTHONDONTWRITEBYTECODE=1
img=/cvmfs/unpacked.cern.ch/gitlab-registry.cern.ch/bendavid/cmswmassdocker/wmassdevrolling:latest
singularity exec "$img" bash -c '
    set -eu
    dir=.upsilon_barrel/refined_bkg/validation
    card=scripts/studies/quarkonia/setup_upsilon_masked_rabbit.py
    python "$card" build "$dir"
    python rabbit/bin/rabbit_fit.py "$dir/upsilon_masked.hdf5" -o "$dir" -t 0 --postfix observed --unblind --precondition --preconditionBlocks none --minimizerMethod trust-exact --covMode fisher --hvpBatch 8 --saveHists --noChi2 --computeHistErrors --computeHistCov --compositeMapping -m Select Y1S_masked -m Select Y2S_masked -m Select Y3S_masked
    python "$card" check "$dir" --observed'
