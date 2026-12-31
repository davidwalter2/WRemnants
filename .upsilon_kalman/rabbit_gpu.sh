#!/bin/bash
set -eo pipefail
cd /work/submit/david_w/WRemnants
export APPTAINER_BIND=/tmp,/run,/home/submit,/work/submit,/scratch/submit,/ceph/submit,/cvmfs
export APPTAINERENV_OPENBLAS_NUM_THREADS=4 APPTAINERENV_OMP_NUM_THREADS=4 APPTAINERENV_MKL_NUM_THREADS=4
export APPTAINERENV_TF_NUM_INTRAOP_THREADS=4 APPTAINERENV_TF_NUM_INTEROP_THREADS=1
export APPTAINERENV_TF_FORCE_GPU_ALLOW_GROWTH=true
export APPTAINERENV_PYTHONDONTWRITEBYTECODE=1
export APPTAINERENV_PYTHONPATH=/work/submit/david_w/WRemnants/rabbit:/work/submit/david_w/WRemnants/wums:/work/submit/david_w/WRemnants/narf
image=/cvmfs/unpacked.cern.ch/gitlab-registry.cern.ch/bendavid/cmswmassdocker/wmassdevrolling:latest
run(){ nice -n 10 singularity exec "$image" "$@"; }
date -Is
hostname
case "$1" in
report) run python -u scripts/studies/quarkonia/setup_upsilon_rabbit.py observed .upsilon_kalman;;
build) run python -u scripts/studies/quarkonia/setup_upsilon_rabbit.py build .upsilon_kalman;;
fit|observed)
gpu=0
if [[ $(nvidia-smi --id=$gpu --query-gpu=memory.used --format=csv,noheader,nounits) -gt 200 ]]; then
    echo "GPU in use"
    exit 1
fi
export APPTAINERENV_CUDA_VISIBLE_DEVICES=$gpu
args=(--postfix upsilon_observed)
if [[ "$1" == fit ]]; then args=(--pseudoData nominalAsimov injectedAsimov --postfix upsilon_asimov); fi
nice -n 10 singularity exec --nv "$image" python -u rabbit/bin/rabbit_fit.py .upsilon_kalman/upsilon_rabbit.hdf5 -o .upsilon_kalman -t 0 "${args[@]}" --unblind --minimizerMethod trust-exact --precondition --preconditionBlocks none --covMode fisher --hvpBatch 16 -v 3
if [[ "$1" == fit ]]; then run python -u scripts/studies/quarkonia/setup_upsilon_rabbit.py check .upsilon_kalman; fi;;
esac
date -Is
