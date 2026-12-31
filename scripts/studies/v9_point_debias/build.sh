#!/bin/bash
# Launch from the main WRemnants checkout. Inputs and completed results are reused.
set -euo pipefail
S=$PWD/scripts/studies/v9_point_debias
O=/ceph/submit/data/user/d/david_w/WMassAnalysis/rabbit_results/261221_v9PointDebias
mkdir -p "$O"
case "${1:-inputs}" in
inputs)
    sbatch -p submit,tier3 -c 3 --mem=6G -t 00:15:00 --array=0-7,11-15%4 -o "$O/prepare_%a.log" "$S/prepare.sh"
    sbatch -p submit-gpu-express -C Tesla_v100 --gres=gpu:1 -c 5 --mem=15G -t 00:22:00 --array=0,1 -o "$O/z_chain_%a_%j.log" "$S/z_chain.sh"
    ;;
fits)
    sbatch -p submit-gpu-express -C Tesla_v100 --gres=gpu:1 -c 5 --mem=30G -t 00:45:00 --array=0-3,11-12,14-18,22-41%2 -o "$O/gpu_%a_%j.log" "$S/gpu_array.sh"
    sbatch -p submit-gpu-express -C Tesla_v100 --gres=gpu:1 -c 5 --mem=55G -t 00:45:00 --array=8,13,19,42%1 -o "$O/gpu_%a_%j.log" "$S/gpu_array.sh"
    ;;
audit)
    for job in validate probe extract;do
        sbatch -p submit,tier3 -c 3 --mem=6G -t 00:12:00 -o "$O/${job}_%j.log" "$S/${job}.sh"
    done
    ;;
*) echo "Usage: $0 inputs|fits|audit"; exit 1;;
esac
