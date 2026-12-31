#!/bin/bash
#SBATCH --job-name=mz_companion
#SBATCH --partition=submit,submit-gpu-express
#SBATCH --time=00:55:00
#SBATCH --cpus-per-task=10
#SBATCH --mem=32G
#SBATCH --output=/ceph/submit/data/user/d/david_w/WMassAnalysis/histmaker_results/261209_Z_KF_companion_veto/logs/%A_%a.log
set -euo pipefail
cd /work/submit/david_w/WRemnants
out=${Z_COMPANION_OUTDIR:-/ceph/submit/data/user/d/david_w/WMassAnalysis/histmaker_results/261209_Z_KF_companion_veto}
number=$(printf '%03d' "${SLURM_ARRAY_TASK_ID}")
manifest=$out/manifests/$number.json
if [[ -n ${Z_COMPANION_OUTDIR:-} ]]; then
    exec 8>"$out/logs/shard_$number.lock"
    flock -x 8
    if [[ -e "$out/logs/shard_$number.done" ]]; then
        echo "Shard $number already complete"
        exit 0
    fi
fi
mapfile -t datasets < <(python -c 'import json,sys; print("\n".join(json.load(open(sys.argv[1]))))' "$manifest")
(( ${#datasets[@]} > 0 ))
export APPTAINER_BIND=/tmp,/run,/home/submit,/work/submit,/scratch/submit,/ceph/submit,/cvmfs,/etc/grid-security
export APPTAINERENV_PYTHONDONTWRITEBYTECODE=1 APPTAINERENV_CUDA_VISIBLE_DEVICES=
export APPTAINERENV_OPENBLAS_NUM_THREADS=1 APPTAINERENV_OMP_NUM_THREADS=1 APPTAINERENV_MKL_NUM_THREADS=1
export APPTAINERENV_TF_NUM_INTRAOP_THREADS=1 APPTAINERENV_TF_NUM_INTEROP_THREADS=1
img=/cvmfs/unpacked.cern.ch/gitlab-registry.cern.ch/bendavid/cmswmassdocker/wmassdevrolling:v72
echo "Starting $(date -Is) on $(hostname) [$number]"
singularity exec "$img" bash -c 'source setup.sh >/dev/null; exec python -u "$@"' _ \
    scripts/studies/lowmass_dy_fits/run_z_companion.py --files-json "$manifest" -- \
    --filterProcs "${datasets[@]}" --excludeProcs --aggregateGroups --noScaleToData --onlyMainHistograms \
    --noAuxiliaryHistograms --maxFiles 1 --dataPath /scratch/submit/cms/wmass/NanoAOD \
    --pixelMultiplicityFile /ceph/submit/data/user/d/david_w/WMassAnalysis/histmaker_results/261110_pixelMultiplicityResponse/pixelcorr.pkl.lz4 --pixelMultiplicityWeights both \
    -j "${SLURM_CPUS_PER_TASK}" -o "$out" --postfix "shard_$number" "$@"
if [[ -n ${Z_COMPANION_OUTDIR:-} ]]; then
    touch "$out/logs/shard_$number.done"
fi
