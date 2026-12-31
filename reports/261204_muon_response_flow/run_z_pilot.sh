#!/usr/bin/env bash
# Run inside the WRemnants v72 container on a GPU worker after producing inputs.
# File 4 is never used by the trainer; its two muons stay in the same held-out sample.
set -eo pipefail
out=${1:?pass the pilot output directory}
source setup.sh >/dev/null
export OMP_NUM_THREADS=2 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1
mkdir -p "$out/train" "$out/cache"
shopt -s nullglob
for i in 1 2 3 4; do
    files=("$out"/inputs/NanoV9MCPostVFP_"${i}"_*.npz)
    if (( ${#files[@]} != 1 )); then
        echo "Expected exactly one input with file number $i" >&2
        exit 1
    fi
    if (( i == 4 )); then
        holdout=${files[0]}
    else
        python scripts/studies/muon_flow_cache.py training-shard "${files[0]}" "$out/train/z$i.arrow"
    fi
done
python -u scripts/corrections/muon_calibration/train_muon_response_flow.py \
    --input-files "$out/train/z1.arrow" "$out/train/z2.arrow" "$out/train/z3.arrow" \
    --output "$out/train/model" --shard-split all --no-head --device cuda --num-gpus 1 \
    --epochs 35 --batch-size 2048 --hidden-features 64 --n-hidden-layers 2 \
    --checkpoint-every 0 --seed 42
python -u scripts/studies/muon_flow_cache.py cache "$holdout" "$out/cache/z4.root" \
    --checkpoint "$out/train/model/flow.pt" --device cuda --order 12 --full-boundaries
