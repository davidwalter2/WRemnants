#!/usr/bin/env bash
set -euo pipefail
cd /work/submit/david_w/WRemnants
src=.upsilon_barrel/refined_photon
for ((i=0; i<120; i++)); do
    if [[ $(find "$src" -maxdepth 1 -name '*_normalization.json' | wc -l) -eq 6 ]]; then
        exec nice -n 10 bash .upsilon_barrel/refined_full/build.sh
    fi
    sleep 10
done
exit 75
