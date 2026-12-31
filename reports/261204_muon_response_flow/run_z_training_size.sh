#!/usr/bin/env bash
# Run inside the v72 WRemnants container on one designated GPU.
set -eo pipefail
area=${1:?follow-up area}
pilot="$(dirname "$area")/261204_flowPilot"
out="$area/training"
source setup.sh >/dev/null
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=2 MKL_NUM_THREADS=1 PYTHONDONTWRITEBYTECODE=1
mkdir -p "$out/inputs" "$out/train"
nano=/scratch/submit/cms/wmass/NanoAOD/DYJetsToMuMu_H2ErratumFix_PDFExt_TuneCP5_13TeV-powhegMiNNLO-pythia8-photos/NanoV9MCPostVFP_TrackFitV722_NanoProdv6/240509_041233/0000
inputs=()
for i in {100..112}; do
    inputs+=(--input "$nano/NanoV9MCPostVFP_${i}.root")
done
python -u scripts/studies/muon_flow_resolution_inputs.py "${inputs[@]}" --output-dir "$out/inputs" -j 4
python -u scripts/studies/muon_flow_training_size.py shards --study "$area"
shards=("$pilot/train/z1.arrow" "$pilot/train/z2.arrow" "$pilot/train/z3.arrow")
for i in {100..112}; do
    shards+=("$out/train/z$i.arrow")
done
python -u scripts/corrections/muon_calibration/train_muon_response_flow.py \
    --input-files "${shards[@]}" --output "$out/train/model" --shard-split all \
    --no-head --device cuda --num-gpus 1 --epochs 35 --batch-size 2048 \
    --hidden-features 64 --n-hidden-layers 2 --checkpoint-every 0 --seed 42
