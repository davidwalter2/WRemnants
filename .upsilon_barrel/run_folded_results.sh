#!/usr/bin/env bash
set -euo pipefail
cd /work/submit/david_w/WRemnants
fit=${1:-.upsilon_barrel/phi_folded}
plots="$fit/plots"
mkdir -p "$plots"
bash .upsilon_barrel/run_masked.sh all "$fit" "${2:-0}" > "$fit/masked_fit.log" 2>&1
export APPTAINER_BIND=/tmp,/run,/home/submit,/work/submit,/scratch/submit,/ceph/submit,/cvmfs
export APPTAINERENV_PYTHONPATH="$PWD/rabbit:$PWD/wums:$PWD/narf:$PWD"
export APPTAINERENV_CUDA_VISIBLE_DEVICES=""
export APPTAINERENV_PYTHONDONTWRITEBYTECODE=1
export APPTAINERENV_OPENBLAS_NUM_THREADS=2 APPTAINERENV_OMP_NUM_THREADS=2 APPTAINERENV_MKL_NUM_THREADS=2
export APPTAINERENV_TF_NUM_INTRAOP_THREADS=2 APPTAINERENV_TF_NUM_INTEROP_THREADS=1
image=/cvmfs/unpacked.cern.ch/gitlab-registry.cern.ch/bendavid/cmswmassdocker/wmassdevrolling:latest
q=scripts/studies/quarkonia
nice -n 10 singularity exec "$image" bash "$q/project_upsilon_coefficients.sh" "$fit" "$fit" > "$fit/projection.log" 2>&1
nice -n 10 singularity exec "$image" python "$q/plot_upsilon_rabbit_spectra.py" "$fit/fitresults_coefficients.hdf5" -o "$plots" > "$fit/spectra_plot.log" 2>&1
env OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 MKL_NUM_THREADS=1 PYTHONDONTWRITEBYTECODE=1 PYTHONPATH="$PWD:$PWD/rabbit:$PWD/wums" nice -n 10 /home/submit/david_w/.claude/skills/cms-plots/.venv/bin/python "$q/plot_upsilon_covariance.py" "$fit/observable_covariance.hdf5" "$plots" > "$fit/covariance_plot.log" 2>&1
env OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 MKL_NUM_THREADS=1 PYTHONDONTWRITEBYTECODE=1 PYTHONPATH="$PWD:$PWD/rabbit:$PWD/wums" nice -n 10 /home/submit/david_w/.claude/skills/cms-plots/.venv/bin/python "$q/plot_upsilon_folded_bins.py" "$fit" > "$fit/binning_plot.log" 2>&1
