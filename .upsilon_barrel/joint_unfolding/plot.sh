#!/usr/bin/env bash
set -euo pipefail
cd /work/submit/david_w/WRemnants
export APPTAINER_BIND=/tmp,/run,/home/submit,/work/submit,/scratch/submit,/ceph/submit,/cvmfs
export APPTAINERENV_PYTHONPATH="$PWD/rabbit:$PWD/wums:$PWD/narf:$PWD"
export APPTAINERENV_CUDA_VISIBLE_DEVICES=""
export APPTAINERENV_PYTHONDONTWRITEBYTECODE=1
export APPTAINERENV_OPENBLAS_NUM_THREADS=1 APPTAINERENV_OMP_NUM_THREADS=1 APPTAINERENV_MKL_NUM_THREADS=1
export APPTAINERENV_TF_NUM_INTRAOP_THREADS=1 APPTAINERENV_TF_NUM_INTEROP_THREADS=1
image=/cvmfs/unpacked.cern.ch/gitlab-registry.cern.ch/bendavid/cmswmassdocker/wmassdevrolling:latest
out=.upsilon_barrel/joint_unfolding
for i in $(seq 1 120); do
    if test -s "$out/observable_covariance.hdf5"; then break; fi
    sleep 5
done
test -s "$out/fitresults_coefficients.hdf5"
singularity exec "$image" python scripts/studies/quarkonia/plot_upsilon_rabbit_spectra.py "$out/fitresults_coefficients.hdf5" -o "$out/plots"
