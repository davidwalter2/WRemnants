#!/usr/bin/env bash
set -euo pipefail
cd /work/submit/david_w/WRemnants
directory=.upsilon_barrel/y48_${1}
gpu=$2
for ((attempt=0; attempt<240; attempt++)); do
    if [[ -s "$directory/barrel_response.json" && -s "$directory/barrel_response.hdf5" ]]; then
        bash .upsilon_barrel/phi_split_scan/run_asimov.sh all "$directory" "$gpu" > "$directory/asimov_fit.log" 2>&1
        exit
    fi
    sleep 10
done
exit 1
