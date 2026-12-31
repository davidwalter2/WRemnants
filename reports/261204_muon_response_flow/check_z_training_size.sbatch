#!/usr/bin/env bash
#SBATCH --partition=submit-gpu-express
#SBATCH --gres=gpu:1
#SBATCH --cpus-per-task=3
#SBATCH --mem=12G
#SBATCH --time=00:50:00
set -e
cd /work/submit/david_w/WRemnants
singularity exec --nv --bind /tmp,/home/submit,/work/submit,/scratch/submit,/ceph/submit,/cvmfs \
    /cvmfs/unpacked.cern.ch/gitlab-registry.cern.ch/bendavid/cmswmassdocker/wmassdevrolling:v72 \
    bash reports/261204_muon_response_flow/check_z_training_size.sh "$@"
