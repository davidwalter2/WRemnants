#!/usr/bin/env bash
# Run one job inside the analysis container, with the worktree and its
# submodules (including the corrections data) available at their usual paths.
# Use the same script, container, input files and CPU allocation for both runs.
#
#   bench="$candidate/scripts/tests/benchmark_tensor_speed.sh"
#   export FILES=8 THREADS=8
#   bash "$bench" w "$out/main" "$main"
#   bash "$bench" w "$out/candidate" "$candidate"
#   bash "$bench" z "$out/main" "$main"
#   bash "$bench" z "$out/candidate" "$candidate"
#
# From the candidate worktree, after source setup.sh, compare the pairs.
#   for name in mw_with_mu_eta_pt mz_dilepton; do
#       python3 scripts/tests/check_histmaker_tensors.py \
#           "$out/main/$name.hdf5" "$out/candidate/$name.hdf5" || exit 1
#   done
set -eo pipefail

usage() {
    echo "Usage: bash $0 {w|z} OUTPUT_DIR [WORKTREE]" >&2
    exit 2
}
[[ $# -ge 2 && $# -le 3 ]] || usage
case "$1" in
    w)
        maker=mw_with_mu_eta_pt
        opts=(--filterProcs Wplusmunu_2016PostVFP --unfoldingBins 0 16
              --pt 32 26 58 --unfoldingInclusive --noMtGenCut --recoilUnc)
        ;;
    z)
        maker=mz_dilepton
        opts=(--filterProcs Zmumu_2016PostVFP --axes ptll yll)
        ;;
    *) usage ;;
esac

threads=${THREADS:-${SLURM_CPUS_PER_TASK:-8}}
files=${FILES:-8}
if [[ ! $threads =~ ^[1-9][0-9]*$ || ! $files =~ ^[1-9][0-9]*$ ]]; then
    echo "THREADS and FILES must be positive integers" >&2
    exit 2
fi
mkdir -p -- "$2"
out=$(cd -- "$2" && pwd -P)
result="$out/$maker.hdf5"
log="$out/$maker.log"
if [[ -e $result ]]; then
    echo "Choose another output directory to preserve $result" >&2
    exit 1
fi
cd -- "${3:-.}"
source ./setup.sh
export OPENBLAS_NUM_THREADS=1
set -u

cmd=(python3 -u "scripts/histmakers/$maker.py" "${opts[@]}"
     --nanoVersion v9 --maxFiles "$files" -j "$threads"
     --unfolding --poiAsNoi --mcStatFolds 2
     --muonScaleVariation smearingWeightsSplines --reweightPixelMultiplicity
     --noScaleToData --forceDefaultName -o "$out")
{
    printf 'Worktree %s\n' "$PWD"
    for repo in . narf rabbit wums wremnants-data; do
        if [[ -e $repo/.git ]]; then
            printf '%s %s\n' "$repo" "$(git -C "$repo" rev-parse HEAD)"
        fi
    done
    printf '%q ' "${cmd[@]}"
    printf '\n'
} > "$log"

echo "Running $maker in $PWD, logging to $log"
SECONDS=0
if ! "${cmd[@]}" >> "$log" 2>&1 || [[ ! -s $result ]]; then
    tail -n 25 "$log" >&2
    echo "Failed to produce $result" >&2
    exit 1
fi
printf 'Total wall time %s s\n' "$SECONDS" >> "$log"
awk '/narf (build graphs|lumi loop|event loop|build results)|Total wall time/' "$log"
echo "$result"
