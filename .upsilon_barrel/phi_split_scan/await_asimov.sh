#!/usr/bin/env bash
set -euo pipefail
cd /work/submit/david_w/WRemnants
ncos=$1
gpu=$2
wd=.upsilon_barrel/phi_split_c${ncos}
for ((i=0;i<240;i++)); do
    if [[ -s "$wd/barrel_response.hdf5" && -s "$wd/barrel_response.json" ]]; then
        exec bash .upsilon_barrel/phi_split_scan/run_asimov.sh all "$wd" "$gpu" > "$wd/asimov_fit.log" 2>&1
    fi
    sleep 15
done
exit 1
