#!/bin/bash
set -e
dir=$(pwd)
out=/ceph/submit/data/user/d/david_w/WMassAnalysis/261220_tnp_audit/mini_timed
src=/work/submit/david_w/ZMass/rntuple_pr/clonetest/CMSSW_16_0_11/src
if test -z "${CACHED:-}"; then
    for key in SingleMuon DY; do
        file=$(awk -F "\t" -v key="$key" '$1=="mini" && index($2, key){print $6;exit}' bytag.tsv | tr -d "\r")
        python3 cached_run.py "$file" bash "$0" "$key"
    done
    exit
fi
source /cvmfs/cms.cern.ch/cmsset_default.sh
export SCRAM_ARCH=el9_amd64_gcc13 OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 PYTHONDONTWRITEBYTECODE=1
cd "$src"
eval "$(scram runtime -sh)"
for key in "$1"; do
    mkdir -p "$out/$key"
    cd "$out/$key"
    export MINIFILE=$CACHED
    test -f "$MINIFILE"
    log=$(mktemp /tmp/tnp_timing.XXXXXXXX)
    status=0
    timeout 240 nice -n 10 cmsRun -j report.xml "$dir/mini_cfg.py" > "$log" 2>&1 || status=$?
    mv "$log" run.log
    if test "$status" -ne 0; then tail -15 run.log; exit "$status"; fi
    grep 'TotalLoopCPU' report.xml
done
