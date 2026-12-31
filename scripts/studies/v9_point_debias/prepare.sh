#!/bin/bash
set -eo pipefail
S=$PWD/scripts/studies/v9_point_debias
tags=(post clean_point clean_folded gen_point gen_folded post-shared post-common pre post-iso z_point z_folded post-response post-other post-reslow post-res0low post-cell)
img=/cvmfs/unpacked.cern.ch/gitlab-registry.cern.ch/bendavid/cmswmassdocker/wmassdevrolling:v72
exec singularity exec --bind /home/submit,/ceph/submit,/work/submit,/cvmfs "$img" env PYTHONDONTWRITEBYTECODE=1 OPENBLAS_NUM_THREADS=1 BLOSC_NTHREADS=2 python3 -u "$S/prepare.py" "${tags[$SLURM_ARRAY_TASK_ID]}"
