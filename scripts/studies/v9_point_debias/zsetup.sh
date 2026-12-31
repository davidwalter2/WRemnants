#!/bin/bash
set -eo pipefail
A=/ceph/submit/data/user/d/david_w/WMassAnalysis
O=$A/rabbit_results/261221_v9PointDebias
style=point
flags=()
if [[ $SLURM_ARRAY_TASK_ID == 1 ]]; then style=folded; flags+=(--muonResponseFolded);fi
cd /work/submit/david_w/WRemnants_wt/261204_cfFolding
img=/cvmfs/unpacked.cern.ch/gitlab-registry.cern.ch/bendavid/cmswmassdocker/wmassdevrolling:v72
exec singularity exec --bind /home/submit,/ceph/submit,/work/submit,/cvmfs,/scratch/submit "$img" bash -c 'source setup.sh >/dev/null; export PYTHONDONTWRITEBYTECODE=1 OPENBLAS_NUM_THREADS=1 TF_NUM_INTRAOP_THREADS=3 TF_NUM_INTEROP_THREADS=1 OMP_NUM_THREADS=3; exec "$@"' _ python3 scripts/rabbit/setupRabbit.py -i "$A"/histmaker_results/261213_genFoldingProd/mz_dilepton_*_maxFiles_m1_z_genFolded.hdf5 -o "$O" --fitvar etaAbsEta-mll --realData --mcStatFolds 2 --postfix "z_$style" "${flags[@]}"
