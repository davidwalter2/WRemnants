#!/usr/bin/env bash
# Project a masked observed fit into cross sections and angular coefficients.
set -eo pipefail
if (( $# != 2 )); then
    echo "Usage: $0 FITDIR OUTDIR" >&2
    exit 2
fi
fitdir=$(cd -- "$1" && pwd -P)
outdir=$2
src=$(cd -- "$(dirname -- "$0")" && pwd -P)
repo=$(cd -- "$src/../../.." && pwd -P)
source "$repo/setup.sh"
set -u
card="$fitdir/upsilon_masked.hdf5"
observed="$fitdir/fitresults_observed.hdf5"
coefficients="$outdir/fitresults_coefficients.hdf5"
covariance="$outdir/observable_covariance.hdf5"
for output in "$coefficients" "$covariance"; do
    if [[ -e "$output" || -L "$output" ]]; then
        echo "Refusing to overwrite $output" >&2
        exit 1
    fi
done

states=$(python3 - "$card" "$observed" <<'PY'
import sys
import h5py

with h5py.File(sys.argv[1]) as f, h5py.File(sys.argv[2]) as observed:
    if "results" not in observed:
        raise ValueError("An observed fit is required to project coefficients")
    labels = f["upsilon/states"].asstr()[:] if "upsilon/states" in f else ("Y1S", "Y2S", "Y3S")
    if not len(labels) or any(not s or s.split() != [s] for s in labels) or len(set(labels)) != len(labels):
        raise ValueError(f"Invalid state names {labels}")
    print(" ".join(labels))
PY
)
read -ra state_list <<< "$states"
maps=()
for state in "${state_list[@]}"; do
    maps+=(-m Select "${state}_masked" helicitySig:0 -m AngularCoefficients "${state}_masked")
done
python3 "$repo/rabbit/bin/rabbit_fit.py" "$card" \
    --externalPostfit "$observed" --noFit --unblind -t 0 \
    --covMode fisher --saveHists --computeHistErrors --computeHistCov --noChi2 \
    --compositeMapping "${maps[@]}" -o "$outdir" --postfix coefficients
python3 "$src/export_upsilon_covariance.py" "$observed" "$coefficients" "$covariance"
