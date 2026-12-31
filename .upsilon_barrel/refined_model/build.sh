#!/usr/bin/env bash
set -euo pipefail
cd /work/submit/david_w/WRemnants
src=.upsilon_barrel/refined_bkg
out=.upsilon_barrel/refined_model
q=scripts/studies/quarkonia
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 MKL_NUM_THREADS=1 PYTHONDONTWRITEBYTECODE=1 PYTHONPATH=.:wums
~/.claude/skills/cms-plots/.venv/bin/python -u "$q/build_upsilon_barrel.py" combine "$src" "$out" --refined --baseline-response .upsilon_barrel/highpt_125/barrel_response.hdf5
export APPTAINER_BIND=/tmp,/run,/home/submit,/work/submit,/scratch/submit,/ceph/submit,/cvmfs
export APPTAINERENV_PYTHONPATH="$PWD/rabbit:$PWD/wums:$PWD/narf:$PWD"
export APPTAINERENV_PYTHONDONTWRITEBYTECODE=1 APPTAINERENV_OPENBLAS_NUM_THREADS=1 APPTAINERENV_OMP_NUM_THREADS=1
image=/cvmfs/unpacked.cern.ch/gitlab-registry.cern.ch/bendavid/cmswmassdocker/wmassdevrolling:latest
exec singularity exec "$image" python -u "$q/setup_upsilon_masked_rabbit.py" build "$out"
