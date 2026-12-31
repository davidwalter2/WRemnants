#!/usr/bin/env bash
set -euo pipefail
cd /work/submit/david_w/WRemnants
export APPTAINER_BIND=/tmp,/run,/home/submit,/work/submit,/scratch/submit,/ceph/submit,/cvmfs
export APPTAINERENV_PYTHONPATH="$PWD/rabbit:$PWD/wums:$PWD/narf:$PWD"
export APPTAINERENV_CUDA_VISIBLE_DEVICES=""
export APPTAINERENV_PYTHONDONTWRITEBYTECODE=1
export APPTAINERENV_OPENBLAS_NUM_THREADS=2 APPTAINERENV_OMP_NUM_THREADS=2 APPTAINERENV_MKL_NUM_THREADS=2
export APPTAINERENV_TF_NUM_INTRAOP_THREADS=2 APPTAINERENV_TF_NUM_INTEROP_THREADS=1
image=/cvmfs/unpacked.cern.ch/gitlab-registry.cern.ch/bendavid/cmswmassdocker/wmassdevrolling:latest
out=.upsilon_barrel/joint_unfolding
nice -n 10 singularity exec "$image" bash scripts/studies/quarkonia/project_upsilon_coefficients.sh .upsilon_barrel/highpt_125 "$out" > "$out/projection.log" 2>&1
