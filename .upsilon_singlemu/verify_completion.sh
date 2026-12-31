#!/bin/bash
set -euo pipefail
cd /work/submit/david_w/WRemnants
for ((check=0; check<120; check++)); do
    if test -s .upsilon_singlemu/inventory.json; then
        exec .upsilon_singlemu/run_compute.sh closure
    fi
    sleep 5
done
exit 2
