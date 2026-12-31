#!/usr/bin/env bash
# Run from a WRemnants environment. Set SKIP_SETUP=1 to reuse a card,
# SKIP_ASIMOV=1 for an observed-only fit, and PLOT_OUTDIR for figures.
set -eo pipefail
if (( $# < 1 || $# > 4 )); then
    echo "Usage: $0 FITDIR [cell_axes] [slope_axes] [postfix]" >&2
    exit 2
fi
fitdir=$(cd -- "$1" && pwd -P)
cell_axes=${2:-pt,absy}
slope_axes=${3:-pt,absy}
tag=${4:-}
if [[ "$tag" == */* ]]; then
    echo "The fit postfix must not contain a slash" >&2
    exit 2
fi
src=$(cd -- "$(dirname -- "$0")" && pwd -P)
repo=$(cd -- "$src/../../.." && pwd -P)
source "$repo/setup.sh"
set -u

card="$fitdir/jpsi_masked.hdf5"
asimov="asimov${tag:+_$tag}"
observed="observed${tag:+_$tag}"
outputs=("$fitdir/fitresults_$observed.hdf5")
checks=("--postfix=$tag")
if [[ ${SKIP_ASIMOV:-0} == 1 ]]; then
    checks+=(--skip-asimov)
else
    outputs+=("$fitdir/fitresults_$asimov.hdf5")
fi
if [[ ${SKIP_SETUP:-0} == 1 ]]; then
    [[ -s "$card" ]] || { echo "Missing card $card" >&2; exit 1; }
elif [[ -e "$card" || -L "$card" ]]; then
    echo "Card already exists. Use SKIP_SETUP=1 to reuse it or build in a fresh directory." >&2
    exit 1
fi
for output in "${outputs[@]}"; do
    if [[ -e "$output" || -L "$output" ]]; then
        echo "Refusing to overwrite $output. Choose a different postfix." >&2
        exit 1
    fi
done

if [[ ${SKIP_SETUP:-0} != 1 ]]; then
    python3 -u "$src/setup_jpsi_rabbit.py" "$fitdir" --cell-axes "$cell_axes" --slope-axes "$slope_axes"
fi

common=(
    "$card" -o "$fitdir"
    --paramModel AxisExpModel jpsi HFBackground mass "$cell_axes" "$slope_axes"
    --unblind --precondition --preconditionBlocks none
    --minimizerMethod trust-exact --hvpBatch 16 -t 0
    --saveHists --saveHistsPerProcess --noChi2 --computeHistErrors --computeHistCov
    -m Select JPsi_masked
    -m Project jpsi mass
    -m Project jpsi absy mass
    -m Project jpsi pt
    -m Project jpsi angle
    -v 3
)
if [[ ${SKIP_ASIMOV:-0} != 1 ]]; then
    python3 -u "$repo/rabbit/bin/rabbit_fit.py" "${common[@]}" \
        --pseudoData nominalAsimov injectedAsimov --postfix "$asimov"
fi
python3 -u "$repo/rabbit/bin/rabbit_fit.py" "${common[@]}" --postfix "$observed"
python3 "$src/check_jpsi_rabbit.py" "$fitdir" "${checks[@]}"

if [[ -n "${PLOT_OUTDIR:-}" ]]; then
    python3 -u "$src/plot_jpsi_unfolding.py" "$fitdir" \
        --fitresult "$fitdir/fitresults_$observed.hdf5" --outdir "$PLOT_OUTDIR"
fi
