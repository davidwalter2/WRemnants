#!/bin/bash
set -euo pipefail
repo=/work/submit/david_w/WRemnants
stage="$repo/.upsilon_singlemu_pt200/rabbit_plot_pr"
img=/cvmfs/unpacked.cern.ch/gitlab-registry.cern.ch/bendavid/cmswmassdocker/wmassdevrolling:latest
cd "$stage"
export APPTAINER_BIND=/tmp,/run,/work/submit,/home/submit,/cvmfs
export APPTAINERENV_PYTHONPATH="$stage:$stage/tests:$repo/wums"
export APPTAINERENV_PYTHONDONTWRITEBYTECODE=1
export APPTAINERENV_OPENBLAS_NUM_THREADS=1 APPTAINERENV_OMP_NUM_THREADS=1
export APPTAINERENV_MPLCONFIGDIR=/tmp/rabbit_pr_plot_261207_$UID
export APPTAINERENV_CUDA_VISIBLE_DEVICES=""
singularity exec "$img" bash -c '
set -euo pipefail
files=(bin/rabbit_plot_hists.py tests/test_plot_unfolded_comparison.py)
autoflake --in-place --expand-star-imports --remove-all-unused-imports "${files[@]}"
isort --profile black --line-length 88 "${files[@]}"
black --line-length 88 "${files[@]}"
flake8 "${files[@]}" --select=F401,F402,F403,F404,F405,F406,F407,F601,F602,F621,F622,F631,F632,F633,F634,F701,F702,F704,F706,F707,F721,F722,F723,F821,F822,F823,F831,F901 --max-line-length 88
python -m pytest -q tests/test_plot_unfolded_comparison.py
'
