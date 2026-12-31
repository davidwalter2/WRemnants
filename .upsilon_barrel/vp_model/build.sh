#!/usr/bin/env bash
set -euo pipefail
cd /work/submit/david_w/WRemnants
src=.upsilon_barrel/vp_dy
out=.upsilon_barrel/vp_model
q=scripts/studies/quarkonia
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 MKL_NUM_THREADS=1
export PYTHONDONTWRITEBYTECODE=1 PYTHONPATH=.:wums
py=/home/submit/david_w/.claude/skills/cms-plots/.venv/bin/python
norm_fill() {
    "$py" -u scripts/histmakers/upsilon_dy.py normalize "$1" "$src" --manifest "$src/manifest.json" --dyVacuumPolarization
    "$py" -u "$q/build_upsilon_barrel.py" fill "$src" "$out" --refined --photon-complements --sample "$1"
}
norm_fill dy2to10 > "$out/logs/dy2to10.log" 2>&1 &
a=$!
norm_fill dy10to50 > "$out/logs/dy10to50.log" 2>&1 &
b=$!
wait "$a"
wait "$b"
"$py" -u "$q/build_upsilon_barrel.py" combine "$src" "$out" --refined --photon-complements --baseline-response .upsilon_barrel/highpt_125/barrel_response.hdf5
export APPTAINER_BIND=/tmp,/run,/home/submit,/work/submit,/scratch/submit,/ceph/submit,/cvmfs
export APPTAINERENV_PYTHONPATH="$PWD/rabbit:$PWD/wums:$PWD/narf:$PWD"
export APPTAINERENV_CUDA_VISIBLE_DEVICES='' APPTAINERENV_PYTHONDONTWRITEBYTECODE=1
export APPTAINERENV_OPENBLAS_NUM_THREADS=1 APPTAINERENV_OMP_NUM_THREADS=1 APPTAINERENV_MKL_NUM_THREADS=1
export APPTAINERENV_TF_NUM_INTRAOP_THREADS=2 APPTAINERENV_TF_NUM_INTEROP_THREADS=1
image=/cvmfs/unpacked.cern.ch/gitlab-registry.cern.ch/bendavid/cmswmassdocker/wmassdevrolling:latest
exec singularity exec "$image" python -u "$q/setup_upsilon_masked_rabbit.py" build "$out"
