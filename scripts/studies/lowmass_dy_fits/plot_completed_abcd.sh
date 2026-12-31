#!/usr/bin/env bash
# Publish the completed nominal simultaneous comparison without waiting for k-fold.
set -euo pipefail
logs=/ceph/submit/data/user/d/david_w/WMassAnalysis/logs/261115_RecoilCalibrationDileptonWide_Zmumu2to10
trap 'rc=$?; echo "$rc" > "$logs/plot_abcd_x1p26.status"; date -Is; exit "$rc"' EXIT
cd /work/submit/david_w/WRemnants
date -Is
bash scripts/studies/lowmass_dy_fits/run_plots.sh --keys abcd_x1p26
