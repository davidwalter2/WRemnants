#!/bin/bash
set -euo pipefail
cd /work/submit/david_w/WRemnants
hostname
uptime
free -g
ps -eo user,pcpu,comm --sort=-pcpu | head -9 || true
awk '/MemAvailable/ {exit ($2 < 300*1024*1024)}' /proc/meminfo
awk '{exit ($1 >= 350)}' /proc/loadavg
# Six input types have passed. Prioritize complete signal and broad uniform DY/data
# subsets first. The Slurm lock handles any overlaps in the shared queue.
jobs=(32 33 34 35 36 37 64 65 66 74 75 76 83 84 85 92 93 94)
for ((i=167; i>=6; --i)); do
    case " ${jobs[*]} " in *" $i "*) ;; *) jobs+=("$i");; esac
done
exec .upsilon_singlemu/run_compute.sh run --workers 8 --threads 14 --jobs "${jobs[@]}"
