#!/bin/bash
OUT=/tmp/261221_devBaseline_smoke
mkdir -p $OUT
python scripts/histmakers/mz_dilepton.py -o $OUT -j 32 --maxFiles 1 --forceDefaultName --axes mll ptll --postfix smoke2 --excludeProcs QCD Ztautau10to50_2016PostVFP > /work/submit/david_w/WRemnants_wt/261221_devIntegration_scratch/smoke_baseline_mz_dilepton2.log 2>&1
echo "baseline mz2 exit $?"
ls -la $OUT
