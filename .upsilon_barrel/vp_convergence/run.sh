#!/usr/bin/env bash
set -euo pipefail
cd /work/submit/david_w/WRemnants
fitdir=.upsilon_barrel/vp_convergence
gpu=0
hvp_batch=8
if (( $(nvidia-smi --id="$gpu" --query-gpu=memory.used --format=csv,noheader,nounits) > 200 )); then
    echo "GPU $gpu is in use" >&2
    exit 1
fi
export APPTAINER_BIND=/tmp,/run,/home/submit,/work/submit,/scratch/submit,/ceph/submit,/cvmfs
export APPTAINERENV_OPENBLAS_NUM_THREADS=3 APPTAINERENV_OMP_NUM_THREADS=3 APPTAINERENV_MKL_NUM_THREADS=3
export APPTAINERENV_TF_NUM_INTRAOP_THREADS=3 APPTAINERENV_TF_NUM_INTEROP_THREADS=1
export APPTAINERENV_TF_FORCE_GPU_ALLOW_GROWTH=true APPTAINERENV_PYTHONDONTWRITEBYTECODE=1
export APPTAINERENV_PYTHONPATH="$PWD/rabbit:$PWD/wums:$PWD/narf:$PWD"
export APPTAINERENV_CUDA_VISIBLE_DEVICES="$gpu"
image=/cvmfs/unpacked.cern.ch/gitlab-registry.cern.ch/bendavid/cmswmassdocker/wmassdevrolling:latest
nice -n 10 singularity exec --nv "$image" python -u rabbit/bin/rabbit_fit.py \
    ".upsilon_barrel/vp_model/upsilon_masked.hdf5" -o "$fitdir" -t 0 --postfix observed --unblind \
    --precondition --preconditionBlocks none --minimizerMethod trust-exact --minimizerGtol 1e-5 --covMode fisher \
    --hvpBatch "$hvp_batch" --saveHists --noChi2 --computeHistErrors --computeHistCov \
    --compositeMapping -m Select Y1S_masked -m Select Y2S_masked -m Select Y3S_masked -v 3
