#!/usr/bin/env bash
# Fit both observed detector categories and validate their common masked generator outputs.
set -euo pipefail
cd "$(dirname "$0")/../../.."
fitdir=${1:?Provide the directory containing upsilon_masked.hdf5}
gpu=${2:-0}
hvp_batch=${3:-16}
stage=${5:-observed}
minimizer_options=()
if [[ -n "${4:-}" ]]; then minimizer_options+=(--minimizerGtol "$4"); fi
case "$stage" in
    observed) fit_options=(); check_options=(--observed);;
    asimov) fit_options=(--pseudoData nominalAsimov injectedAsimov); check_options=();;
    *) echo "Expected observed or asimov" >&2; exit 1;;
esac
if [[ -e "$fitdir/fitresults_$stage.hdf5" ]]; then
    echo "$stage fit already exists in $fitdir" >&2
    exit 1
fi
accelerator=()
threads=3
if [[ "$gpu" = cpu ]]; then
    threads=${RABBIT_CPU_THREADS:-3}
    export APPTAINERENV_CUDA_VISIBLE_DEVICES=""
else
    if (( $(nvidia-smi --id="$gpu" --query-gpu=memory.used --format=csv,noheader,nounits) > 200 )); then
        echo "GPU $gpu is in use" >&2
        exit 1
    fi
    accelerator=(--nv)
    export APPTAINERENV_CUDA_VISIBLE_DEVICES="$gpu"
fi
export APPTAINER_BIND=/tmp,/run,/home/submit,/work/submit,/scratch/submit,/ceph/submit,/cvmfs
export APPTAINERENV_OPENBLAS_NUM_THREADS=$threads APPTAINERENV_OMP_NUM_THREADS=$threads APPTAINERENV_MKL_NUM_THREADS=$threads
export APPTAINERENV_TF_NUM_INTRAOP_THREADS=$threads APPTAINERENV_TF_NUM_INTEROP_THREADS=1
export APPTAINERENV_TF_FORCE_GPU_ALLOW_GROWTH=true APPTAINERENV_PYTHONDONTWRITEBYTECODE=1
export APPTAINERENV_PYTHONPATH="$PWD/rabbit:$PWD/wums:$PWD/narf:$PWD"
image=/cvmfs/unpacked.cern.ch/gitlab-registry.cern.ch/bendavid/cmswmassdocker/wmassdevrolling:latest
states=$(singularity exec "$image" python -c 'import sys,h5py; f=h5py.File(sys.argv[1]); print(" ".join(f["upsilon/states"].asstr()[:]) if "upsilon/states" in f else "Y1S Y2S Y3S")' "$fitdir/upsilon_masked.hdf5")
read -ra state_list <<< "$states"
mappings=()
for state in "${state_list[@]}"; do mappings+=(-m Select "${state}_masked"); done
nice -n 10 singularity exec "${accelerator[@]}" "$image" python -u rabbit/bin/rabbit_fit.py \
    "$fitdir/upsilon_masked.hdf5" -o "$fitdir" -t 0 --postfix "$stage" "${fit_options[@]}" --unblind \
    --precondition --preconditionBlocks none --minimizerMethod trust-exact --covMode fisher \
    --hvpBatch "$hvp_batch" "${minimizer_options[@]}" --saveHists --noChi2 --computeHistErrors --computeHistCov \
    --compositeMapping "${mappings[@]}" -v 3
nice -n 10 singularity exec "$image" python -u scripts/studies/quarkonia/setup_upsilon_masked_rabbit.py \
    check "$fitdir" "${check_options[@]}"
