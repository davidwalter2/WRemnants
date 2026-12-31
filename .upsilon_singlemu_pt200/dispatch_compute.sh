#!/bin/bash
set -euo pipefail
cd /work/submit/david_w/WRemnants
date -u
hostname
uptime
free -g
ps -eo pcpu,pmem,comm --sort=-pcpu | head -10 || true
awk '/MemAvailable/ {exit ($2 < 320*1024*1024)}' /proc/meminfo
awk '{exit ($1 >= 400)}' /proc/loadavg
jobs=(32 33 34 35 36 37 3 4 0 1 2 5 64 65 66 74 75 76 83 84 85 92 93 94)
for ((j=167; j>=0; --j)); do
    case " ${jobs[*]} " in *" $j "*) ;; *) jobs+=("$j");; esac
done
exec .upsilon_singlemu/run_compute.sh run --directory .upsilon_singlemu_pt200 --workers 4 --threads 12 --jobs "${jobs[@]}"
