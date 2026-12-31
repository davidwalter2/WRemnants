#!/usr/bin/env bash
# In the v72 analysis container with a checked, explicitly selected GPU.
# Usage: bash reports/261204_muon_response_flow/run_w_folds.sh OUT plus 4
set -eo pipefail
out=${1:?output area}
charge=${2:?plus or minus}
count=${3:-4}
case "$charge" in
    plus) stamp=240509_052746 ;;
    minus) stamp=240509_052629 ;;
    *) exit 2 ;;
esac
study=/ceph/submit/data/user/d/david_w/WMassAnalysis/histmaker_results
nano=/scratch/submit/cms/wmass/NanoAOD
dataset="W${charge}munu_2016PostVFP"
files="$nano/W${charge}JetsToMuNu_H2ErratumFix_PDFExt_TuneCP5_13TeV-powhegMiNNLO-pythia8-photos/NanoV9MCPostVFP_TrackFitV722_NanoProdv6/$stamp/0000"
source setup.sh >/dev/null
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 MKL_NUM_THREADS=1 PYTHONDONTWRITEBYTECODE=1
dest="$out/w/$charge"
mkdir -p "$dest/inputs" "$dest/onnx" "$dest/cache"
ins=()
for ((i=1;i<=count;i++)); do
    ins+=(--input "$files/NanoV9MCPostVFP_${i}.root")
done
python -u scripts/studies/muon_flow_resolution_inputs.py "${ins[@]}" --dataset "$dataset" \
    --output-dir "$dest/inputs" --onnx-dir "$dest/onnx" -j 4
for ((i=1;i<=count;i++)); do
    shards=("$dest"/inputs/NanoV9MCPostVFP_"${i}"_*.npz)
    if (( ${#shards[@]} != 1 )); then exit 1; fi
    stem=$(basename "${shards[0]}" .npz)
    python -u scripts/studies/muon_flow_cache.py cache "${shards[0]}" "$dest/cache/$stem.root" \
        --checkpoint "$study/261204_flowPilot/train/model/flow.pt" --device cuda --kernel-device cuda --order 24
done
