#!/bin/bash
#SBATCH --partition=submit
#SBATCH --cpus-per-task=4
#SBATCH --mem=6G
#SBATCH --time=00:15:00
#SBATCH --output=.upsilon_combined_spectra/combine_%j.log
set -eu
cd /work/submit/david_w/WRemnants
d=.upsilon_combined_spectra
s=.upsilon_singlemu_pt200
exec bash "$d/evaluate.sh" combine --muonia "$d/muonia_influence.hdf5" --singlemu "$d/singlemu_influence.hdf5" --overlap "$s/muonia_overlap.hdf5" --mc-overlap "$s/muonia_mc_overlap.hdf5" --reference-model "$d/common_model.hdf5" --output "$d/observable_covariance.hdf5" --summary "$d/summary.json"
