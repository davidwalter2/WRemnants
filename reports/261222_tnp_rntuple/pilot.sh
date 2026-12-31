#!/bin/bash
# Submit from the report directory. One allocation per sample, four CPUs and 14 GB.
set -e
hostname
base=/work/submit/david_w/ZMass/tnp_261222
dev=$base/CMSSW_16_0_11/src
runtime=/work/submit/david_w/ZMass/rntuple_pr/clonetest/CMSSW_16_0_11/src
out=/ceph/submit/data/user/d/david_w/WMassAnalysis/261222_tnp_rntuple
stage=$out/../261220_tnp_audit/staged
kind=Data
case "$1" in
    DY) kind=MC ;;
    SingleMuon|MuOnia) ;;
    *) exit 2 ;;
esac
if [ -z "${CACHED:-}" ]; then
    exec python3 ../261220_tnp_audit/cached_run.py "$stage/$1.root" bash "$0" "$1"
fi

source /cvmfs/cms.cern.ch/cmsset_default.sh
export SCRAM_ARCH=el9_amd64_gcc13 X509_USER_PROXY=$HOME/x509up_u125124
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 PYTHONDONTWRITEBYTECODE=1
cd "$runtime"
eval "$(scramv1 runtime -sh)"
# Validate the new Python and the standalone Slurm build of the IP plugin
# over the tagged build. Set FULL_BUILD=1 for a full build of the new checkout.
if [ "${FULL_BUILD:-0}" = 1 ]; then
    cd "$dev"
    eval "$(scramv1 runtime -sh)"
else
    export LD_LIBRARY_PATH=$base/test/CMSSW_16_0_11/lib/$SCRAM_ARCH:$LD_LIBRARY_PATH
    overlay=$(mktemp -d)
    mkdir -p "$overlay/PhysicsTools/NanoAOD"
    echo "__path__.extend(['$CMSSW_BASE/python/PhysicsTools', '$CMSSW_RELEASE_BASE/python/PhysicsTools'])" > "$overlay/PhysicsTools/__init__.py"
    echo "__path__.extend(['$dev/PhysicsTools/NanoAOD/python', '$CMSSW_BASE/cfipython/$SCRAM_ARCH/PhysicsTools/NanoAOD'])" > "$overlay/PhysicsTools/NanoAOD/__init__.py"
    export PYTHONPATH=$overlay:$PYTHONPATH
fi
python3 -c "import PhysicsTools.NanoAOD.nanoTP_cff as t; print(t.__file__); assert hasattr(t,'customizeLowPtTnP')"
for pt in ${MODES:-1 2 all}; do
    dir=$out/$1/$pt
    if [ -n "${TRIGGER_TEST:-}" ]; then
        test "$1" = MuOnia && test "$pt" = 1 || exit 2
        dir=$out/$1/trigger_test
    fi
    mkdir -p "$dir/configs"
    cd "$dir"
    if grep -q 'TrigReport Events total = 1000' run.log 2>/dev/null && test -s report.xml; then continue; fi
    bash "$dev/Configuration/WMassNanoProduction/scripts/makeNanoV15${kind}TagAndProbe.sh" "file:$CACHED" probe 4 2016postVFP --rntuple --lowPtTnP > gen.log 2>&1 || { tail -25 gen.log; exit 1; }
    cp configs/probe_cfg.py run_cfg.py
    cat >> run_cfg.py <<PY

process.maxEvents.input = 1000
process.MessageLogger.cerr.FwkReport.reportEvery = 1000
assert process.selectedPatMuons.cut.value() == process.linkedMuons.cut.value() == process.finalMuons.cut.value() == ""
assert process.generalTrackTable.cut.value() == "pt > 1"
assert process.muonTable.src.getModuleLabel() == "linkedMuons"
assert process.standaloneMuonTable.cut.value() == process.standaloneMuonUpdatedAtVtxTable.cut.value() == process.mergedStandaloneMuonTable.cut.value() == ""
from PhysicsTools.NanoAOD.nanoTP_cff import setTnPTrackThreshold
if "$pt" != "1":
    setTnPTrackThreshold(process, ${pt/all/None})
PY
    if [ -n "${TRIGGER_TEST:-}" ]; then
        cat "$TRIGGER_TEST" >>run_cfg.py
    fi
    log=$(mktemp /tmp/tnp_time.XXXXXXXX)
    status=0
    timeout 580 cmsRun -j report.xml run_cfg.py >"$log" 2>&1 || status=$?
    mv "$log" run.log
    if test "$status" -ne 0; then tail -35 run.log; exit "$status"; fi
    grep -E 'Events total|TotalLoopCPU|TotalJobCPU' run.log report.xml
    ls -l probe.root
done
