#!/bin/bash
# Runs inside the container in the integration worktree (setup.sh sourced).
OUT=/tmp/261221_devIntegration_smoke
LOG=/work/submit/david_w/WRemnants_wt/261221_devIntegration_scratch
mkdir -p $OUT
common="-j 32 --maxFiles 1 --forceDefaultName"
python scripts/histmakers/mz_dilepton.py -o $OUT $common --axes mll ptll --postfix smoke > $LOG/smoke_mz_dilepton.log 2>&1 &
p1=$!
python scripts/histmakers/mw_with_mu_eta_pt.py -o $OUT $common --postfix smoke > $LOG/smoke_mw.log 2>&1 &
p2=$!
python scripts/histmakers/mw_with_mu_eta_pt.py -o $OUT $common --invertLowMassDimuonVeto --postfix smokeInv > $LOG/smoke_mw_inv.log 2>&1 &
p3=$!
python scripts/histmakers/mz_wlike_with_mu_eta_pt.py -o $OUT $common --postfix smoke > $LOG/smoke_mz_wlike.log 2>&1 &
p4=$!
for p in $p1 $p2 $p3 $p4; do wait $p; echo "pid $p exit $?"; done
ls -la $OUT
