#!/usr/bin/env bash
# Fit the detector categories and check their common masked generator outputs.
# Use WMASS_IMAGE=native to run in a configured environment outside a container.
set -euo pipefail
if (( $# < 1 || $# > 5 )); then
    echo "Usage: $0 FITDIR [GPU|cpu] [hvp_batch] [minimizer_gtol] [observed|asimov]" >&2
    exit 2
fi
fitdir=$(cd -- "$1" && pwd -P)
src=$(cd -- "$(dirname -- "$0")" && pwd -P)
repo=$(cd -- "$src/../../.." && pwd -P)
card="$fitdir/upsilon_masked.hdf5"
gpu=${2:-0}
hvp_batch=${3:-16}
stage=${5:-observed}
case "$stage" in
    observed) fit_options=(); check_options=(--observed);;
    asimov) fit_options=(--pseudoData nominalAsimov injectedAsimov); check_options=();;
    *) echo "Expected observed or asimov" >&2; exit 2;;
esac
if [[ -n "${4:-}" ]]; then fit_options+=(--minimizerGtol "$4"); fi
[[ -s "$card" ]] || { echo "Missing card $card" >&2; exit 1; }
outputs=("$fitdir/fitresults_$stage.hdf5" "$fitdir/masked_$stage.json")
if [[ "$stage" == observed ]]; then outputs+=("$fitdir/barrel_observed.hdf5"); fi
for output in "${outputs[@]}"; do
    if [[ -e "$output" || -L "$output" ]]; then
        echo "Refusing to overwrite $output" >&2
        exit 1
    fi
done

image=${WMASS_IMAGE:-/cvmfs/unpacked.cern.ch/gitlab-registry.cern.ch/bendavid/cmswmassdocker/wmassdevrolling:latest}
if [[ -z ${SINGULARITY_CONTAINER:-}${APPTAINER_CONTAINER:-} && "$image" != native ]]; then
    accelerator=()
    if [[ "$gpu" != cpu ]]; then accelerator=(--nv); fi
    export APPTAINER_BIND=${APPTAINER_BIND:-/tmp,/run,/home/submit,/work/submit,/scratch/submit,/ceph/submit,/cvmfs}
    exec singularity exec "${accelerator[@]}" "$image" bash "$src/fit_upsilon_observed.sh" \
        "$fitdir" "$gpu" "$hvp_batch" "${4:-}" "$stage"
fi
set +u
source "$repo/setup.sh"
set -u
if [[ "$gpu" == cpu ]]; then
    export CUDA_VISIBLE_DEVICES=""
    threads=${RABBIT_CPU_THREADS:-3}
else
    used=$(nvidia-smi --id="$gpu" --query-gpu=memory.used --format=csv,noheader,nounits)
    if [[ ! "$used" =~ ^[0-9]+$ ]] || (( used > 200 )); then
        echo "GPU $gpu is unavailable or in use" >&2
        exit 1
    fi
    export CUDA_VISIBLE_DEVICES="$gpu"
    threads=3
fi
export OPENBLAS_NUM_THREADS=$threads OMP_NUM_THREADS=$threads MKL_NUM_THREADS=$threads
export TF_NUM_INTRAOP_THREADS=$threads TF_NUM_INTEROP_THREADS=1
export TF_FORCE_GPU_ALLOW_GROWTH=true PYTHONDONTWRITEBYTECODE=1

states=$(python3 - "$card" <<'PY'
import sys
import h5py

with h5py.File(sys.argv[1]) as f:
    labels = f["upsilon/states"].asstr()[:] if "upsilon/states" in f else ("Y1S", "Y2S", "Y3S")
    if not len(labels) or any(not s or s.split() != [s] for s in labels) or len(set(labels)) != len(labels):
        raise ValueError(f"Invalid state names {labels}")
    print(" ".join(labels))
PY
)
read -ra state_list <<< "$states"
mappings=()
for state in "${state_list[@]}"; do mappings+=(-m Select "${state}_masked"); done
nice -n 10 python3 -u "$repo/rabbit/bin/rabbit_fit.py" \
    "$card" -o "$fitdir" -t 0 --postfix "$stage" "${fit_options[@]}" --unblind \
    --precondition --preconditionBlocks none --minimizerMethod trust-exact --covMode fisher \
    --hvpBatch "$hvp_batch" --saveHists --noChi2 --computeHistErrors --computeHistCov \
    --compositeMapping "${mappings[@]}" -v 3
nice -n 10 python3 -u "$src/setup_upsilon_masked_rabbit.py" check "$fitdir" "${check_options[@]}"
