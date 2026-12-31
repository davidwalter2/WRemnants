#!/usr/bin/env bash
# Run in the WRemnants environment with the same Rabbit checkout as the fit.
# Arguments are the masked-fit directory and the output directory.
set -euo pipefail
fitdir=${1:?supply the masked-fit directory}
outdir=${2:?supply the output directory}
repo=$(cd "$(dirname "$0")/../../.." && pwd)
maps=()
states=$(python -c 'import sys,h5py; f=h5py.File(sys.argv[1]); print(" ".join(f["upsilon/states"].asstr()[:]) if "upsilon/states" in f else "Y1S Y2S Y3S")' "$fitdir/upsilon_masked.hdf5")
read -ra state_list <<< "$states"
for state in "${state_list[@]}"; do
    maps+=(-m Select "${state}_masked" helicitySig:0 -m AngularCoefficients "${state}_masked")
done
python "$repo/rabbit/bin/rabbit_fit.py" "$fitdir/upsilon_masked.hdf5" \
    --externalPostfit "$fitdir/fitresults_observed.hdf5" --noFit --unblind -t 0 \
    --covMode fisher --saveHists --computeHistErrors --computeHistCov --noChi2 \
    --compositeMapping "${maps[@]}" -o "$outdir" --postfix coefficients
python "$repo/scripts/studies/quarkonia/export_upsilon_covariance.py" \
    "$fitdir/fitresults_observed.hdf5" "$outdir/fitresults_coefficients.hdf5" \
    "$outdir/observable_covariance.hdf5"
