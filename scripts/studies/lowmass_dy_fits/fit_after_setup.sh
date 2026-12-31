#!/usr/bin/env bash
set -euo pipefail
mode=$1
stat=$2
device=${3:-cpu}
logs=/ceph/submit/data/user/d/david_w/WMassAnalysis/logs/261115_RecoilCalibrationDileptonWide_Zmumu2to10
status=$logs/setup_${mode}_${stat}.status
while [[ ! -f $status ]]; do sleep 15; done
if [[ $(cat "$status") != 0 ]]; then
  echo "Setup failed: $status"
  exit 1
fi
exec bash /work/submit/david_w/WRemnants/scripts/studies/lowmass_dy_fits/run_job.sh fit "$mode" "$stat" "$device"
