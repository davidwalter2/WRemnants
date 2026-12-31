#!/usr/bin/env bash
# Launch as a Slurm array after "upsilon_dy.py plan OUTPUT"; see upsilon_barrel.md.
set -euo pipefail
stage=${1:?provide the scan or normalization stage}
dir=$(realpath "${2:?pass the output directory}")
repo=$(cd "$(dirname "$0")/../../.." && pwd)
cd "$repo"
# Slurm copies batch scripts to its spool. Use the submission working directory
# for this invocation if the script was launched directly as the batch script.
if [[ ! -f scripts/histmakers/upsilon_dy.py ]]; then
    cd "${SLURM_SUBMIT_DIR:?submit from the WRemnants checkout}"
fi
index=${SLURM_ARRAY_TASK_ID:?submit as a Slurm array}
read -r sample shard n < <(sed -n "$((index + 1))p" "$dir/shards.tsv")
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 PYTHONDONTWRITEBYTECODE=1
case "$stage" in
    scan|scan-photon|scan-map)
        image=/cvmfs/unpacked.cern.ch/gitlab-registry.cern.ch/bendavid/cmswmassdocker/wmassdevrolling:v53
        bind=/tmp,/work/submit,/scratch/submit,/home/submit,/ceph/submit,/cvmfs
        flags=()
        if [[ "$stage" == scan-photon ]]; then flags+=(--photon-stitch); fi
        if [[ "$stage" == scan-map ]]; then flags+=(--mapped-prefiring --all-stitched); fi
        exec singularity exec --bind "$bind" "$image" env PYTHONPATH="$PWD:$PWD/wums:$PWD/narf" \
            python3 -u scripts/histmakers/upsilon_dy.py scan "$sample" "$dir" \
            --manifest "$dir/manifest.json" --shard "$shard" --shards "$n" --threads "${SLURM_CPUS_PER_TASK:-1}" "${flags[@]}"
        ;;
    normalize|normalize-vp|normalize-map)
        export PYTHONPATH="$PWD:$PWD/wums"
        flags=()
        if [[ "$stage" == normalize-vp || ( "$stage" == normalize-map && "$sample" == dy* ) ]]; then
            flags+=(--dyVacuumPolarization)
            if [[ -n "${3:-}" ]]; then flags+=("$3"); fi
        fi
        exec "${UPROOT_PYTHON:-$HOME/.claude/skills/cms-plots/.venv/bin/python}" -u \
            scripts/histmakers/upsilon_dy.py normalize "$sample" "$dir" --manifest "$dir/manifest.json" "${flags[@]}"
        ;;
    *) echo "Unknown stage $stage" >&2; exit 2 ;;
esac
