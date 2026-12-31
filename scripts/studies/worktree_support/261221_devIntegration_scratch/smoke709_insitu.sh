#!/bin/bash
# in-situ Z (production.sh hist stage, maxFiles 1) and in-situ W; run inside the container
export GIT_CONFIG_COUNT=1 GIT_CONFIG_KEY_0=diff.ignoreSubmodules GIT_CONFIG_VALUE_0=all
S=/work/submit/david_w/WRemnants_wt/261221_devIntegration_scratch
OUT=/tmp/261221_devMerge709_smoke
mkdir -p $OUT
h=/ceph/submit/data/user/d/david_w/WMassAnalysis/histmaker_results
eff=$h/260721_inSituEfficiencies
weff=$h/260818_inSituEfficiencies/insitu_effMC_Wmunu.pkl.lz4
sf=/work/submit/david_w/engaging_stage/sf/insitu_effSF_iter2.pkl.lz4
python3 -u scripts/histmakers/mz_dilepton.py -o $OUT -p OS_SS --forceDefaultName --maxFiles 1 -j 32 \
    --nanoVersion v9 --pt 39 26 65 --axes ptll yll --csVarsHist --muonScaleVariation onnxReweight \
    --insituEffMCFile $eff/insitu_effMC_Zmumu.pkl.lz4 --utQuantileFile $eff/mz_dilepton_maxFiles_m1_effMC.hdf5 \
    --insituSFFile $sf --insituMassBins --sequentialEventLoops \
    --noAuxiliaryHistograms --excludeProcs DYlowMass QCD Quarkonia > $S/smoke709_insitu_z.log 2>&1 &
pz=$!
python3 -u scripts/histmakers/mw_with_mu_eta_pt.py -o $OUT -p W --forceDefaultName --maxFiles 1 -j 32 \
    --nanoVersion v9 --noAuxiliaryHistograms --insituSFFile $sf --mcStatFolds 2 --insituEffMCFile $weff \
    --pt 30 26 56 --noLowMassDimuonVeto --muonScaleVariation smearingWeightsSplines --pixelMultiplicityWeights flag \
    --excludeProcs Quarkonia Zmumu0p2to2_2016PostVFP Zmumu2to10_2016PostVFP Ztautau10to50_2016PostVFP QCD > $S/smoke709_insitu_w.log 2>&1 &
pw=$!
wait $pz; echo "insitu Z exit $?"
wait $pw; echo "insitu W exit $?"
ls -la $OUT
