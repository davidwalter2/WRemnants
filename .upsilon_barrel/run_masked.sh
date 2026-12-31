#!/bin/bash
set -euo pipefail
cd /work/submit/david_w/WRemnants
export APPTAINER_BIND=/tmp,/run,/home/submit,/work/submit,/scratch/submit,/ceph/submit,/cvmfs
export APPTAINERENV_OPENBLAS_NUM_THREADS=3 APPTAINERENV_OMP_NUM_THREADS=3 APPTAINERENV_MKL_NUM_THREADS=3
export APPTAINERENV_TF_NUM_INTRAOP_THREADS=3 APPTAINERENV_TF_NUM_INTEROP_THREADS=1
export APPTAINERENV_TF_FORCE_GPU_ALLOW_GROWTH=true APPTAINERENV_PYTHONDONTWRITEBYTECODE=1
export APPTAINERENV_PYTHONPATH="$PWD/rabbit:$PWD/wums:$PWD/narf:$PWD"
img=/cvmfs/unpacked.cern.ch/gitlab-registry.cern.ch/bendavid/cmswmassdocker/wmassdevrolling:latest
wd=${2:-.upsilon_barrel}
driver=(python -u scripts/studies/quarkonia/setup_upsilon_masked_rabbit.py)
run(){ nice -n 10 singularity exec "$img" "$@"; }
case "$1" in
format) run black scripts/studies/quarkonia/setup_upsilon_masked_rabbit.py rabbit/tests/test_masked_signed_observable.py ;;
test) run python -m pytest -q rabbit/tests/test_masked_signed_observable.py ;;
build) run "${driver[@]}" build "$wd";;
report) run "${driver[@]}" check "$wd"; run "${driver[@]}" check "$wd" --observed;;
all)
gpu=${3:-0}
if [ "$(nvidia-smi --id=$gpu --query-gpu=memory.used --format=csv,noheader,nounits)" -gt 200 ]; then echo "GPU $gpu busy"; exit 1; fi
export APPTAINERENV_CUDA_VISIBLE_DEVICES=$gpu
run "${driver[@]}" build "$wd"
args=(--unblind --precondition --preconditionBlocks none --minimizerMethod trust-exact
      --covMode fisher --hvpBatch 16 --saveHists --noChi2 --computeHistErrors --computeHistCov
      --compositeMapping -m Select Y1S_masked -m Select Y2S_masked -m Select Y3S_masked)
for target in asimov observed; do
    dopt=(); ropt=()
    if [ "$target" = asimov ]; then dopt=(--pseudoData nominalAsimov injectedAsimov); else ropt=(--observed); fi
    nice -n 10 singularity exec --nv "$img" python -u rabbit/bin/rabbit_fit.py "$wd/upsilon_masked.hdf5" -o "$wd" -t 0 "${args[@]}" "${dopt[@]}" --postfix "$target" -v 3
    run "${driver[@]}" check "$wd" "${ropt[@]}"
done;;
esac
