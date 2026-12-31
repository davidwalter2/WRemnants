#!/bin/bash
set -e
base=/work/submit/david_w/WRemnants/reports/261222_tnp_rntuple
cd "$base"
if [ -z "${CACHED:-}" ]; then
   file="/ceph/submit/data/user/d/david_w/WMassAnalysis/261220_tnp_audit/staged/$1.root"
   if [ "$1" = DoubleMuon ]; then file="/ceph/submit/data/user/d/david_w/WMassAnalysis/261222_tnp_rntuple/iso/DoubleMuon-82A17E01.root"; fi
   if [ "$1" = MuOniaMini ]; then file="/ceph/submit/data/user/d/david_w/WMassAnalysis/261222_tnp_rntuple/iso/MuOnia-1FC398E3.root"; fi
   exec python3 ../261220_tnp_audit/cached_run.py "$file" bash "$0" "$1"
fi
source /cvmfs/cms.cern.ch/cmsset_default.sh
export SCRAM_ARCH=el9_amd64_gcc13 OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 PYTHONDONTWRITEBYTECODE=1
cd /work/submit/david_w/ZMass/tnp_261222/CMSSW_16_0_11/src
eval "$(scramv1 runtime -sh)"
cd "$base"
python3 -Bu check_iso_stages.py "$1" "$base/iso-${1}-${SLURM_JOB_ID}.json"
