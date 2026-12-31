#!/bin/bash
# production.sh setup-ss / setup-mass on the smoke outputs; run inside the container
# usage: smoke709_setup.sh <W input file>
export GIT_CONFIG_COUNT=1 GIT_CONFIG_KEY_0=diff.ignoreSubmodules GIT_CONFIG_VALUE_0=all
S=/work/submit/david_w/WRemnants_wt/261221_devIntegration_scratch
OUT=/tmp/261221_devMerge709_smoke
h=/ceph/submit/data/user/d/david_w/WMassAnalysis/histmaker_results
eff=$h/260721_inSituEfficiencies
zeff=$eff/insitu_effMC_Zmumu.pkl.lz4
weff=$h/260818_inSituEfficiencies/insitu_effMC_Wmunu.pkl.lz4
sf=/work/submit/david_w/engaging_stage/sf/insitu_effSF_iter2.pkl.lz4
z=$OUT/mz_dilepton_OS_SS.hdf5
w=${1:-$OUT/mw_with_mu_eta_pt_W.hdf5}
for method in ${2:-ss mass}; do
    if [[ $method == ss ]]; then extra=(--insituSSFile "$z"); mass=; else extra=(--insituMassFit); mass=-mll; fi
    python3 -u scripts/rabbit/setupRabbit.py -i "$z" "$z" "$z" "$z" "$w" \
        --baseName nominal failIso failHLT failID nominal \
        --fitvar ptll-yll-cosThetaStarll_quantile-phiStarll_quantile \
            "eta-pt-recoUT_quantile$mass" "eta-pt-recoUT_quantile-charge$mass" \
            "eta-pt-charge$mass" eta-pt-charge-relIso-mt \
        --muonInsituEfficiency --fakeEstimation none --insituEffMCFile "$zeff" "$weff" \
        --insituSFFile "$sf" --decorrelateMuonCalibration --massConstraintModeZ constrained \
        --realData "${extra[@]}" -o "$OUT/cards/$method" > $S/smoke709_setup_$method.log 2>&1
    echo "setup $method exit $?"
done
find $OUT/cards -name "*.hdf5" -exec ls -la {} \;
