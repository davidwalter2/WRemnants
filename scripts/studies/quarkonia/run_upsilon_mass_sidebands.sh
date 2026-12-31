#!/usr/bin/env bash
# The 28 original compact signal shards use this fixed sample and file partition.
set -euo pipefail
source_dir=${1:?Original compact signal directory}
outdir=${2:?Directory for the sideband shards}
task=${SLURM_ARRAY_TASK_ID:-${3:?Provide a shard task (0..27)}}
if (( task < 0 || task >= 28 )); then exit 2; fi
if (( task < 20 )); then sample=pt13toInf; i=$task; n=20
elif (( task < 26 )); then sample=pt8to13; i=$((task-20)); n=6
else sample=pt0to8; i=$((task-26)); n=2
fi
printf -v filename '%s_%03dof%03d.root' "$sample" "$i" "$n"
if [[ -s "$outdir/$filename" ]]; then exit 0; fi
export APPTAINER_BIND=/tmp,/run,/home/submit,/work/submit,/scratch/submit,/ceph/submit,/cvmfs
export APPTAINERENV_PYTHONPATH="$PWD:$PWD/wums:$PWD/narf"
export APPTAINERENV_OPENBLAS_NUM_THREADS=1 APPTAINERENV_OMP_NUM_THREADS=1 APPTAINERENV_MKL_NUM_THREADS=1 APPTAINERENV_CUDA_VISIBLE_DEVICES='' APPTAINERENV_PYTHONDONTWRITEBYTECODE=1
image=/cvmfs/unpacked.cern.ch/gitlab-registry.cern.ch/bendavid/cmswmassdocker/wmassdevrolling:latest
singularity exec "$image" python3 -u scripts/histmakers/upsilon_unfolding.py "$sample" "$outdir" --shard "$i" --shards "$n" --threads "${SLURM_CPUS_PER_TASK:-1}" --muon-prefiring-map --mass-sidebands-of "$source_dir"
