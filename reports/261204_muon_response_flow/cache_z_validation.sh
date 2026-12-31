#!/usr/bin/env bash
# Process separate Nano files on the GPU visible to this process; run disjoint
# odd/even file ranges in parallel. Inputs appear atomically after extraction.
set -eo pipefail
out=${1:?pilot output directory}
first=${2:?first validation file}
last=${3:?last validation file}
stride=${4:-1}
source setup.sh >/dev/null
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 MKL_NUM_THREADS=1
shopt -s nullglob
mkdir -p "$out/extended/cache"
for ((i=first; i<=last; i+=stride)); do
    deadline=$((SECONDS + 900))
    while true; do
        input=("$out"/inputs/NanoV9MCPostVFP_"${i}"_*.npz)
        if (( ${#input[@]} == 1 )); then break; fi
        if (( ${#input[@]} > 1 || SECONDS >= deadline )); then
            echo "File $i has ${#input[@]} matching inputs" >&2
            exit 1
        fi
        sleep 5
    done
    stem=$(basename "${input[0]}" .npz)
    cache="$out/extended/cache/$stem.root"
    if [[ -f "$cache" ]]; then
        echo "Cache exists: $cache" >&2
        exit 1
    fi
    echo "Processing $stem"
    python -u scripts/studies/muon_flow_cache.py cache "${input[0]}" "$cache" \
        --checkpoint "$out/train/model/flow.pt" --device cuda --kernel-device cuda --order 24
done
