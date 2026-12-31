#!/bin/bash
# Use on submit82 after checking resources. No automatic transfers or event scans.
set -euo pipefail
study_dir=$(cd "$(dirname "$0")" && pwd)
probe_cwd=$PWD
if ! grep -q 'release 7' /etc/redhat-release 2>/dev/null; then
    exec /cvmfs/cms.cern.ch/common/cmssw-el7 \
        -B /work/submit,/ceph/submit,/home/submit,/scratch/submit \
        --command-to-run bash "$study_dir/run_mini_event_probe.sh" "$@"
fi
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1
export X509_USER_PROXY=${X509_USER_PROXY:-/home/submit/david_w/x509up_u125124}
export SCRAM_ARCH=slc7_amd64_gcc700
# CMSSW setup scripts reference unset variables internally.
set +u
source /cvmfs/cms.cern.ch/cmsset_default.sh
cd /work/submit/david_w/261009_lowmassDYMM_production/mini_merge/CMSSW_10_6_25/src
eval "$(scramv1 runtime -sh)"
set -u
cd "$probe_cwd"
if [[ ${1:-} == --check-runtime ]]; then
    python -c 'import sys, ROOT; from DataFormats.FWLite import Events, Handle; print("FWLite available; Python " + sys.version.split()[0] + "; ROOT " + ROOT.gROOT.GetVersion())'
else
    exec python "$study_dir/probe_mini_events.py" "$@"
fi
