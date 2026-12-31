#!/usr/bin/env bash
set -euo pipefail
cd /work/submit/david_w/WRemnants
fit=.upsilon_barrel/dy_unfolded
study=.upsilon_barrel/dy_unfolded_spectra
export APPTAINER_BIND=/tmp,/run,/home/submit,/work/submit,/scratch/submit,/ceph/submit,/cvmfs
export APPTAINERENV_PYTHONPATH="$PWD/rabbit:$PWD/wums:$PWD/narf:$PWD"
export APPTAINERENV_PYTHONDONTWRITEBYTECODE=1 APPTAINERENV_CUDA_VISIBLE_DEVICES=""
export APPTAINERENV_OPENBLAS_NUM_THREADS=2 APPTAINERENV_OMP_NUM_THREADS=2 APPTAINERENV_MKL_NUM_THREADS=2
export APPTAINERENV_TF_NUM_INTRAOP_THREADS=2 APPTAINERENV_TF_NUM_INTEROP_THREADS=1
image=/cvmfs/unpacked.cern.ch/gitlab-registry.cern.ch/bendavid/cmswmassdocker/wmassdevrolling:latest
mkdir -p "$study/plots"
nice -n 12 singularity exec "$image" python scripts/studies/quarkonia/plot_upsilon_rabbit_spectra.py "$study/fitresults_coefficients.hdf5" -o "$study/plots"
nice -n 12 singularity exec "$image" python scripts/studies/quarkonia/report_upsilon_dy_fit.py "$fit" "$study" --diagnostics .upsilon_dy_joint/diagnostics
