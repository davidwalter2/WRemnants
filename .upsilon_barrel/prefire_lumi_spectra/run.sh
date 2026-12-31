#!/bin/bash
set -euo pipefail
cd /work/submit/david_w/WRemnants
fitdir=${1:?Supply the verified observed fit directory}
outdir=.upsilon_barrel/prefire_lumi_spectra
test -s "$fitdir/upsilon_masked.hdf5"
test -s "$fitdir/fitresults_observed.hdf5"
mkdir -p "$outdir/plots"
export APPTAINER_BIND=/tmp,/run,/home/submit,/work/submit,/scratch/submit,/ceph/submit,/cvmfs
export APPTAINERENV_PYTHONPATH="$PWD/rabbit:$PWD/wums:$PWD/narf:$PWD"
export APPTAINERENV_PYTHONDONTWRITEBYTECODE=1 APPTAINERENV_CUDA_VISIBLE_DEVICES=""
export APPTAINERENV_OPENBLAS_NUM_THREADS=2 APPTAINERENV_OMP_NUM_THREADS=2 APPTAINERENV_MKL_NUM_THREADS=2
export APPTAINERENV_TF_NUM_INTRAOP_THREADS=2 APPTAINERENV_TF_NUM_INTEROP_THREADS=1
image=/cvmfs/unpacked.cern.ch/gitlab-registry.cern.ch/bendavid/cmswmassdocker/wmassdevrolling:latest
sha256sum "$fitdir/upsilon_masked.hdf5" "$fitdir/fitresults_observed.hdf5" > "$outdir/input_fit.sha256"
singularity exec "$image" bash scripts/studies/quarkonia/project_upsilon_coefficients.sh "$fitdir" "$outdir" > "$outdir/projection.log" 2>&1
singularity exec "$image" python scripts/studies/quarkonia/plot_upsilon_rabbit_spectra.py "$outdir/fitresults_coefficients.hdf5" -o "$outdir/plots"
sha256sum -c "$outdir/input_fit.sha256"

export PYTHONPATH=".:rabbit:wums" OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 MKL_NUM_THREADS=1
export PYTHONDONTWRITEBYTECODE=1 MPLCONFIGDIR=/tmp/david_w_upsilon_plot_cache
py=/home/submit/david_w/.claude/skills/cms-plots/.venv/bin/python
q=scripts/studies/quarkonia/report_upsilon_joint_fit.py
nice -n 10 "$py" "$q" "$outdir" "$fitdir"
nice -n 10 "$py" "$q" "$outdir" "$fitdir" --report-only
nice -n 10 "$py" .upsilon_barrel/refined_outputs/check_spectra.py "$outdir"
