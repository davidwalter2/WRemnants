#!/bin/bash
# Run on a compute node after checking resources. Four threads for one sample at a time per invocation.
set -e
src=/work/submit/david_w/ZMass/rntuple_pr/clonetest/CMSSW_16_0_11/src
base=/ceph/submit/data/user/d/david_w/WMassAnalysis/261220_tnp_audit
stage=$base/staged
out=$base/paired
kind=Data
case "$1" in
  SingleMuon) lfn=/store/data/Run2016H/SingleMuon/AOD/21Feb2020_UL2016_WMass-v3/2430000/A3CEE52A-F0A9-0743-BDEB-7A9C9700B888.root ;;
  MuOnia) lfn=/store/data/Run2016F/MuOnia/AOD/21Feb2020_UL2016-v1/40000/5ED92456-FBF7-8642-B63C-A9D13146124B.root ;;
  DY) kind=MC; lfn=/store/mc/RunIISummer20UL16RECO/DYJetsToMuMu_H2ErratumFix_PDFExt_TuneCP5_13TeV-powhegMiNNLO-pythia8-photos/AODSIM/106X_mcRun2_asymptotic_v13-v3/2520000/D09EBFFB-50DE-3F4A-9ABA-5684EF83E47B.root ;;
  *) exit 2 ;;
esac
export X509_USER_PROXY=$HOME/x509up_u125124
mkdir -p "$out" "$stage"
if ! test -s "$stage/$1.root"; then
    timeout 360 xrdcp --nopbar --streams 4 --cksum adler32 "root://cms-xrd-global.cern.ch/$lfn" "$stage/$1.part"
    mv "$stage/$1.part" "$stage/$1.root"
fi
if test -z "${CACHED:-}"; then exec python3 cached_run.py "$stage/$1.root" bash "$0" "$1"; fi
INPUT="file:$CACHED"
source /cvmfs/cms.cern.ch/cmsset_default.sh
export SCRAM_ARCH=el9_amd64_gcc13 X509_USER_PROXY=$HOME/x509up_u125124
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 PYTHONDONTWRITEBYTECODE=1
cd "$src"
eval "$(scram runtime -sh)"
for pt in 2 15; do
    dir=$out/$1/$pt
    mkdir -p "$dir/configs"
    cd "$dir"
    if grep -q 'TrigReport Events total = 1000' run.log 2>/dev/null && test -s report.xml; then continue; fi
    bash "$src/Configuration/WMassNanoProduction/scripts/makeNanoV15${kind}TagAndProbe.sh" "${INPUT:-root://cms-xrd-global.cern.ch/$lfn}" probe 4 2016postVFP --ttree > gen.log 2>&1 || { tail gen.log; exit 1; }
    cp configs/probe_cfg.py run_cfg.py
    cat >> run_cfg.py <<PY

process.maxEvents.input = 1000
process.MessageLogger.cerr.FwkReport.reportEvery = 1000
process.generalTrackTable.cut = "pt > $pt"
process.generalTrackTable.doc = "General tracks with pt > $pt GeV"
PY
    log=$(mktemp /tmp/tnp_timing.XXXXXXXX)
    status=0
    timeout 380 nice -n 10 cmsRun -j report.xml run_cfg.py > "$log" 2>&1 || status=$?
    mv "$log" run.log
    if test "$status" -ne 0; then tail -15 run.log; exit "$status"; fi
    grep -E 'Events total|TotalLoopCPU|TotalJobCPU' run.log report.xml
    ls -l probe.root
done
