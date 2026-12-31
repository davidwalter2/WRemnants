#!/bin/bash
# Run a single six-thread limited scan. Argument: six measured idle submit82 CPUs.
set -euo pipefail
[[ $(hostname -s) == submit82 ]] || exit 1
cd /work/submit/david_w/WRemnants
study=scripts/studies/lowmass_dy_fits
base=/ceph/submit/data/user/d/david_w/WMassAnalysis/histmaker_results
out=$base/261209_Z_KF_companion_dz
if [[ ${2:-} == --prepared-manifest ]]; then
    test -s "$out/manifests/000.json"
else
    python3 "$study/prepare_z_companion_dz.py" "$base/261209_Z_KF_companion_mt/manifests" "$out/manifests/000.json"
fi
mkdir -p "$out/logs"
export SLURM_ARRAY_TASK_ID=0 SLURM_CPUS_PER_TASK=6 Z_COMPANION_OUTDIR="$out"
free -h
ps -eo user,pcpu,pmem,comm --sort=-pcpu | sed -n '1,5p'
nohup nice -n 10 taskset -c "$1" bash "$study/z_companion.sbatch" --zCompanionDz > "$out/logs/run.log" 2>&1 </dev/null &
echo "Started Z dz study pid $!"
