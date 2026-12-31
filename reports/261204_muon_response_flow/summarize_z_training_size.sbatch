#!/usr/bin/env bash
#SBATCH --partition=submit
#SBATCH --cpus-per-task=6
#SBATCH --mem=14G
#SBATCH --time=00:40:00
set -euo pipefail
out=${1:?follow-up area}
pilot="$(dirname "$out")/261204_flowPilot"
repo=/work/submit/david_w/WRemnants
historical=/work/submit/david_w/WRemnants_wt/261110_pixelMultiplicityResponse
deadline=$((SECONDS+1200))
until [[ -f "$out/training/parts/file_35.npz" ]]; do
    if (( SECONDS >= deadline )); then exit 1; fi
    sleep 5
done
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 PYTHONDONTWRITEBYTECODE=1
export CUDA_VISIBLE_DEVICES="" TF_NUM_INTRAOP_THREADS=6 TF_NUM_INTEROP_THREADS=1
container=(singularity exec --bind /tmp,/home/submit,/work/submit,/scratch/submit,/ceph/submit,/cvmfs
    /cvmfs/unpacked.cern.ch/gitlab-registry.cern.ch/bendavid/cmswmassdocker/wmassdevrolling:v72)
cd "$repo"
"${container[@]}" bash -c 'source setup.sh >/dev/null && python -u scripts/studies/muon_flow_hybrid_closure.py --summarize-only --study "$1" --out "$2/training" && python -u scripts/studies/muon_flow_training_size.py compare --study "$2"' bash "$pilot" "$out"
cd "$historical"
"${container[@]}" bash -c 'source setup.sh >/dev/null && python -u "$1/scripts/studies/muon_flow_hybrid_mass.py" --study "$2" --out "$3/training" && python -u "$1/scripts/studies/muon_flow_training_size.py" compare-fits --study "$3"' bash "$repo" "$pilot" "$out"
