#!/usr/bin/env bash
# Refill the 261214 eight-channel model with event-level folds. Run on a CPU worker.
set -eo pipefail
cd /work/submit/david_w/WRemnants
base=/ceph/submit/data/user/d/david_w/WMassAnalysis
out=/ceph/submit/data/user/d/david_w/WMassAnalysis/261221_rabbitVerusJax/wz8
hist=$base/histmaker_results
zeff=$hist/260721_inSituEfficiencies
weff=$hist/260818_inSituEfficiencies/insitu_effMC_Wmunu.pkl.lz4
sf=/work/submit/david_w/engaging_stage/sf/insitu_effSF_iter2.pkl.lz4
if [[ $1 == inputs ]]; then
    mkdir -p "$out/nano"
    for p in /scratch/submit/cms/wmass/NanoAOD/*; do
        n=${p##*/}
        if [[ $n == DYJetsToMuMu_M-2to10_* ]]; then
            p=$base/261221_insitu_mass/dy_snapshot/$n
            test -d "$p"
        fi
        if [[ -d $p && ! -e $out/nano/$n ]]; then
            ln -s "$p" "$out/nano/$n"
        fi
    done
    exit 0
fi
if [[ $1 != inside ]]; then
    mkdir -p "$out"/{logs,hist}
    export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 MKL_NUM_THREADS=1 NUMEXPR_NUM_THREADS=1 PYTHONDONTWRITEBYTECODE=1
    ulimit -c 0
    exec singularity exec --bind /tmp,/work/submit,/home/submit,/ceph/submit,/scratch/submit,/cvmfs \
        /cvmfs/unpacked.cern.ch/gitlab-registry.cern.ch/bendavid/cmswmassdocker/wmassdevrolling:v72 \
        bash "$(realpath "$0")" inside "$@" > "$out/logs/$1.log" 2>&1
fi
shift
source setup.sh
ulimit -c 0
set -x
date
uname -n
common=(-o "$out/hist" -p "$1" --forceDefaultName --maxFiles -1 -j "${2:-64}"
    --nanoVersion v9 --noAuxiliaryHistograms --insituSFFile "$sf" --mcStatFolds 2)
case "$1" in
    W)
        time python3 -u scripts/histmakers/mw_with_mu_eta_pt.py "${common[@]}" \
            --dataPath "$out/nano" --insituEffMCFile "$weff" \
            --pt 30 26 56 --noLowMassDimuonVeto --muonScaleVariation smearingWeightsSplines \
            --muonResponseSplines legacy --pixelMultiplicityWeights flag \
            --excludeProcs Quarkonia Zmumu0p2to2_2016PostVFP Zmumu2to10_2016PostVFP Ztautau10to50_2016PostVFP QCD ;;
    OS|SS)
        extra=(--excludeProcs DYlowMass QCD Quarkonia)
        if [[ $1 == SS ]]; then
            extra+=(Zmumu Ztautau Wmunu Wtaunu --dileptonSameSign both)
        fi
        time python3 -u scripts/histmakers/mz_dilepton.py "${common[@]}" \
            --dataPath "$out/nano" --insituEffMCFile "$zeff/insitu_effMC_Zmumu.pkl.lz4" \
            --utQuantileFile "$zeff/mz_dilepton_maxFiles_m1_effMC.hdf5" --pt 39 26 65 \
            --axes ptll yll --csVarsHist --insituPromptOnlyFails --muonScaleVariation onnxReweight "${extra[@]}" ;;
    setup)
        z=$out/hist/mz_dilepton_OS_complete.hdf5
        time python3 -u scripts/rabbit/setupRabbit.py -i "$z" "$z" "$z" "$z" "$out/hist/mw_with_mu_eta_pt_W_complete.hdf5" \
            --baseName nominal failIso failHLT failID nominal \
            --fitvar ptll-yll-cosThetaStarll_quantile-phiStarll_quantile eta-pt-recoUT_quantile eta-pt-recoUT_quantile-charge eta-pt-charge eta-pt-charge-relIso-mt \
            --muonInsituEfficiency --fakeEstimation none --insituEffMCFile "$zeff/insitu_effMC_Zmumu.pkl.lz4" "$weff" \
            --insituSFFile "$sf" --insituSSFile "$out/hist/mz_dilepton_SS.hdf5" --decorrelateMuonCalibration \
            -o "$out/cards" --realData --mcStatFolds 2 --binByBinStatScaleForMW 1.0 ;;
    *) exit 2 ;;
esac
date
