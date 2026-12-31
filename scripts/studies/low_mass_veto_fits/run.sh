#!/bin/bash
# Start from the clean dev checkout (or set DEV). Arguments: hist, setup INDEX, fit INDEX GPU, ...
set -eo pipefail
D=${DEV:-/work/submit/david_w/WRemnants_wt/261216_lowMassVetoFits}
C=/ceph/submit/data/user/d/david_w/WMassAnalysis
B=$C/261216_lowMassVetoFits
S=/work/submit/david_w/WRemnants/scripts/studies/low_mass_veto_fits
if [[ $1 == gamma-array ]]; then
    set -- fit "${SLURM_ARRAY_TASK_ID:?Expected a Slurm array index}" auto bbgamma
fi
cd "$D"
if [[ $1 != inside ]]; then
    export APPTAINER_BIND=/tmp,/run,/home/submit,/work/submit,/scratch/submit,/ceph/submit,/cvmfs
    opts=()
    if [[ $1 == fit ]]; then opts+=(--nv); fi
    exec singularity exec "${opts[@]}" /cvmfs/unpacked.cern.ch/gitlab-registry.cern.ch/bendavid/cmswmassdocker/wmassdevrolling:v72 bash "$S/run.sh" inside "$@"
fi
shift
source setup.sh >/dev/null
set -u
export PYTHONDONTWRITEBYTECODE=1 PYTHONUNBUFFERED=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1
export OMP_NUM_THREADS=${SLURM_CPUS_PER_TASK:-8} TF_NUM_INTRAOP_THREADS=${SLURM_CPUS_PER_TASK:-8} TF_NUM_INTEROP_THREADS=2
date; uname -n; git rev-parse HEAD
for repo in rabbit wums narf wremnants-data/data; do git -C "$repo" rev-parse HEAD; done
test "$(git rev-parse HEAD)" = 464905d6fa4a0d3acc63c04a23703389d51a9b33
for repo in rabbit wums narf; do
    test "$(git -C "$repo" rev-parse HEAD)" = "$(git rev-parse HEAD:$repo)"
done
test "$(git -C wremnants-data/data rev-parse HEAD)" = "$(git rev-parse HEAD:wremnants-data)"
checks=$B/checks
bbstudy=$C/261217_lowMassVetoBBFull
prept=$C/261217_preVetoMuonPt
case "$1" in
    pre-pt-low-check|post-pt-low-check)
        sample=${1%%-*}
        exec python3 "$S/pre_pt.py" "$sample-low" "$B" "$C/261217_${sample}VetoMuonPt" ;;
    post-pt-check)
        exec python3 "$S/pre_pt.py" post "$B" "$C/261217_postVetoMuonPt" ;;
    pre-pt-prepare|pre-pt-check)
        exec python3 "$S/pre_pt.py" "${1#pre-pt-}" "$B" "$prept" ;;
    pre-pt-plot|pre-pt-mass|post-pt-plot|post-pt-mass|pre-pt-low|post-pt-low)
        export MPLBACKEND=Agg
        ptinput="$prept/hist/pre.hdf5"; ptout=$prept; tag=preVetoSR; selection=Pre-veto
        if [[ $1 == post-* ]]; then
            ptinput="$B/hist/post.hdf5"; ptout="$C/261217_postVetoMuonPt"
            tag=postVetoSR; selection=Post-veto
        fi
        axes=(--rlabel 'Ratio to full' --yscale 1.55)
        if [[ $1 == *-low ]]; then
            axes=(--rlabel 'Ratio to stack' --yscale 1 --ylim 0 1100000 --rrange 0.89 1.055)
        fi
        common=("$ptinput" --hists pt --channel all --fakeEstimation extended1D
            --overlayExcludeProcs ZmumuLowMass Quarkonia
            --overlayLabel 'No DY below 10 GeV or $\Upsilon$'
            --extraText "$selection"' SR, $\mu^\pm$' --extraTextLoc 0.04 0.95
            --cmsDecor 'Work in progress' --logoPos 0 "${axes[@]}"
            --customFigureWidth 1.35 --legSize 17 --noLowerLeg
            -o "$ptout" -f plots)
        plotter="$S/../../plotting/makeDataMCStackPlot.py"
        if [[ $1 == *-low ]]; then
            exec python3 "$plotter" "${common[@]}" --noData --noRatioErr \
                --hideProcs W Rare Zmumu_2016PostVFP Ztautau_2016PostVFP \
                --extraText 'DY below 50 GeV' \
                -p "${tag}_predictions_lowMass"
        fi
        if [[ $1 == *-mass ]]; then
            mass=(variation --varName massWeightW massWeightW --selectAxis massShift
                --selectEntries massShiftW10MeVUp massShiftW10MeVDown
                --varLabel '$m_W + 10$ MeV' '$m_W - 10$ MeV'
                --colors '#c43610' '#007b60' --linestyle dashed dashdot)
            opts=(--yscale 1.75 --legSize 16 --customFigureWidth 1.42)
            python3 "$plotter" "${common[@]}" "${opts[@]}" --noData --noRatioErr --rrange 0.994 1.006 -p "${tag}_predictions" "${mass[@]}"
            python3 "$plotter" "${common[@]}" "${opts[@]}" --rrange 0.97 1.01 -p "$tag" "${mass[@]}"
            if [[ $1 == post-pt-mass ]]; then exit; fi
            exec python3 "$S/pre_pt.py" mass "$B" "$prept"
        fi
        python3 "$plotter" "${common[@]}" --rrange 0.97 1.01 -p "$tag"
        python3 "$plotter" "${common[@]}" --noData --noRatioErr --rrange 0.994 1.006 -p "${tag}_predictions"
        if [[ $1 == post-pt-plot ]]; then exit; fi
        exec python3 "$S/pre_pt.py" check "$B" "$prept" ;;
    controls) exec python3 "$S/dy_controls.py" "$B" "$2" ;;
    replay) exec python3 "$S/replay_fake.py" "$B" ;;
    tensor) exec python3 "$S/dy_tensor.py" --outdir "$checks/tensor" ;;
    probe) shift; exec python3 "$S/fold_probe.py" "$B" "$@" ;;
    diagnostics) exec python3 "$S/diagnostics.py" "$B" ;;
    check-report) exec python3 "$S/check_report.py" "$B" ;;
    bb-report) shift; exec python3 "$S/bbfull_report.py" "$B" "$bbstudy" "$@" ;;
    bb-profile) shift; exec python3 "$S/bbfull_profile.py" "$B" "$bbstudy" "$@" ;;
    bb-endpoints) shift; exec python3 "$S/bbfull_endpoints.py" "$B" "$bbstudy" "$@" ;;
    bb-plot)
        kind=$2
        pair=$3
        variant=$4
        [[ $kind == inflated || $kind == debiased ]]
        [[ $variant == bbfull || $variant == bbgamma ]]
        fit_tag=post_abcd_$kind
        suffix='Work in Progress   '
        if [[ $kind == inflated && $pair != premodel ]]; then suffix='Diagnostic   '; fi
        case "$pair" in
            selection)
                ref=$bbstudy/$variant/pre_abcd_$kind
                label='Veto + low-mass DY + Υ'
                refname='Pre-veto' ;;
            model|premodel)
                if [[ $pair == premodel ]]; then fit_tag=pre_abcd_$kind; fi
                ref=$bbstudy/bblite/$fit_tag
                if [[ $kind == inflated ]]; then ref=$B/fits/$fit_tag; fi
                label='BB-full, Gaussian'
                if [[ $variant == bbgamma ]]; then label='BB-full, gamma'; fi
                refname='BB-lite' ;;
            *) exit 2 ;;
        esac
        pullrange=4.5
        plotter=rabbit/bin/rabbit_plot_pulls_and_impacts.py
        if [[ $suffix == Diagnostic* ]]; then
            pullrange=14.5
            # Local Rabbit plotter handles wide pull axes. Keep the libraries
            # and fitting code in the original pinned checkout.
            plotter=/work/submit/david_w/WRemnants/rabbit/bin/rabbit_plot_pulls_and_impacts.py
        fi
        fitdir=$bbstudy/$variant/$fit_tag
        if [[ -s $fitdir/postfit/fitresults.hdf5 ]]; then fitdir=$fitdir/postfit; fi
        if [[ -s $ref/postfit/fitresults.hdf5 ]]; then ref=$ref/postfit; fi
        settings=("$fitdir/fitresults.hdf5" -r "$ref/fitresults.hdf5"
            --name "$label" --refName "$refname" --poi massShiftW100MeV
            --otherExtensions pdf png --oneSidedImpacts --config "$S/impact_styles.py" --pullrange "$pullrange"
            --scaleImpacts 100 --showNumbers --impactType global --impactTitle 'Impacts [MeV]'
            --title CMS --subtitle "$suffix" -s absimpact_both
            -o "$bbstudy/plots/${variant}_${kind}_$pair")
        set -x
        python3 "$plotter" "${settings[@]}" --grouping max -n 35
        if [[ $pair == model ]]; then
            python3 "$plotter" "${settings[@]}" --mode ungrouped \
                --filters '^(CMS_Upsilon|upsilonUnfolded_|upsilonIsoSF_|QCDscaleZmumuLowMass)' -n 20 --postfix lowMass
        fi
        exit ;;
    dyplot)
        treatment=${2:-inflated}
        postfix=
        if [[ $treatment == debiased ]]; then postfix=_debiased; fi
        reference=$B/fits/post_sr_$treatment/fitresults.hdf5
        for variant in noFake noZ weakMask; do
            case "$variant" in
                noFake) label="Direct DY only" ;;
                noZ) label="Nonprompt response only" ;;
                weakMask) label="Stricter sideband mask" ;;
            esac
            python3 rabbit/bin/rabbit_plot_pulls_and_impacts.py "$checks/fits/$variant/post_sr_$treatment/fitresults.hdf5" \
                -r "$reference" --name "$label" --refName 'Full SR' --poi massShiftW100MeV --otherExtensions pdf png \
                -n 18 --mode ungrouped --filters '^QCDscaleZmumuLowMass' --oneSidedImpacts --scaleImpacts 100 \
                --config "$S/impact_styles.py" --pullrange 3.9 --showNumbers --impactType global -s absimpact_both \
                --impactTitle 'Impacts [MeV]' --title CMS --subtitle 'Work in Progress   ' \
                --postfix "$variant$postfix" -o "$checks/plots"
        done
        exit ;;
esac
file=mw_with_mu_eta_pt_scetlib_dyturbo_CT18Z_N3p0LL_N2LO_Corr_maxFiles_m1.hdf5
pre=$C/histmaker_results/261209_mwQuantileSplines/$file
veto=$C/histmaker_results/261213_genFoldingProd/$file
if [[ $1 == hist || $1 == smoke || $1 == pre-pt-hist ]]; then
    limit=-1; out="$B/hist"
    extra=()
    if [[ $1 == pre-pt-hist ]]; then
        out="$prept/hist"
        extra=(--noLowMassDimuonVeto --onlyMainHistograms)
    fi
    if [[ $1 == smoke ]]; then limit=1; out="$B/smoke"; fi
    n=${SLURM_CPUS_PER_TASK:-32}
    export OMP_NUM_THREADS=1 TF_NUM_INTRAOP_THREADS=1
    set -x
    time python3 scripts/histmakers/mw_with_mu_eta_pt.py -o "$out" \
        --unfolding --poiAsNoi --maxFiles "$limit" --unfoldingBins 0 16 --pt 32 26 58 \
        --unfoldingInclusive --noMtGenCut --mcStatFolds 2 --muonScaleVariation smearingWeightsSplines \
        --upsilonCorr upsilonUnfoldedHelicity --upsilonIsoSF default --pixelMultiplicityWeights both -j "$n" --recoilUnc \
        "${extra[@]}" --filterProcs Zmumu0p2to2_2016PostVFP Zmumu2to10_2016PostVFP \
        Upsilon1SToMuMu_2016PostVFP Upsilon2SToMuMu_2016PostVFP Upsilon3SToMuMu_2016PostVFP
    date
    exit
fi
i=${2:-${SLURM_ARRAY_TASK_ID:-0}}
region=sr; axes=eta-pt-charge
if (( i%4 >= 2 )); then region=abcd; axes=eta-pt-charge-relIso-mt; fi
treatment=inflated; stat=(--binByBinStatScaleForMW 1.26)
if (( i%2 )); then treatment=debiased; stat=(--mcStatFolds 2 --binByBinStatScaleForMW 1.0); fi
sample=pre; input=$pre; select=(--excludeProcGroups QCD ZmumuLowMass Quarkonia)
if (( i >= 4 )); then sample=post; input=$B/hist/post.hdf5; select=(--excludeProcGroups QCD); fi
tag=${sample}_${region}_${treatment}
dir=$B/inputs/WMass_${axes//-/_}_$tag
if [[ $1 == setup ]]; then
    set -x
    time python3 scripts/rabbit/setupRabbit.py -i "$input" -o "$B/inputs" --realData \
        --fitvar "$axes" --postfix "$tag" "${stat[@]}" "${select[@]}"
    test -s "$dir/WMass.hdf5"
    date
    exit
fi
if [[ $1 == overlay || $1 == smoke-overlay ]]; then
    out=$B/hist; flags=()
    if [[ $1 == smoke-overlay ]]; then out=$B/smoke; file=${file/m1/1}; flags+=(--smoke); fi
    python3 "$S/overlay.py" "$pre" "$veto" "$out/$file" "$out/post.hdf5" "${flags[@]}"
    exit
fi
if [[ $1 == audit ]]; then
    python3 "$S/audit.py" "$B/inputs" "$sample" "$region" > "$B/inputs/${sample}_${region}.json"
    exit
fi
if [[ $1 == fit ]]; then
    gpu=${3:?provide a free GPU index}
    if [[ $gpu == auto ]]; then
        : "${SLURM_JOB_ID:?Expected GPU allocation from Slurm}" "${CUDA_VISIBLE_DEVICES:?No GPU allocated}"
        echo "Slurm devices $CUDA_VISIBLE_DEVICES"
        [[ $CUDA_VISIBLE_DEVICES != *,* ]]
    else
        export CUDA_DEVICE_ORDER=PCI_BUS_ID CUDA_VISIBLE_DEVICES="$gpu"
        if ! nvidia-smi -i "$gpu" --query-gpu=memory.used,utilization.gpu --format=csv,noheader,nounits | awk -F, 'NF==2 && ($1+0)<100 && ($2+0)==0 {free=1} END {exit !free}'; then
            echo "GPU $gpu is busy or unavailable"; exit 1
        fi
    fi
    variant=${4:-baseline}
    out=$B/fits/$tag
    snapshot=0.1
    if [[ "$variant" != baseline ]]; then
        out=$checks/fits/$variant/$tag
        snapshot=0.01
    fi
    if [[ "$variant" == bbfull || "$variant" == bblite || "$variant" == bbgamma || "$variant" == bbwarm ]]; then
        [[ "$region" == abcd ]]
        out=$bbstudy/$variant/$tag
        snapshot=0.05
    fi
    if [[ $variant == bbgammacov ]]; then
        [[ $region == abcd && $treatment == debiased ]]
        out=$bbstudy/bbgamma/$tag/postfit
        test -s "$bbstudy/bbgamma/$tag/fitresults_snapshot.hdf5"
        test ! -e "$out/fitresults.hdf5"
    fi
    if [[ $variant == noFake || $variant == noZ || $variant == weakMask ]]; then
        dir=$checks/inputs/$variant/$tag
    fi
    mkdir -p "$out"
    test -s "$dir/WMass.hdf5"
    model=(--covMode fisher --hvpBatch 256)
    protect=(--mcStatFoldMinKstat 3)
    if [[ $region == abcd ]]; then
        model=(--paramModel SmoothExtendedABCDIsoMT Fake ch0 --covMode observed --hvpBatch 128)
        protect=(--mcStatFoldMinKstat 30 --mcStatFoldBound 0.5 --mcStatFoldMaxDeviation 0.1)
    fi
    debiascov=curvature
    case "$variant" in
        baseline|noFake|noZ|weakMask) ;;
        bbfull)
            model+=(--binByBinStatMode full --binByBinStatType normal-multiplicative)
            debiascov=sandwich ;;
        bbgamma|bbwarm)
            # Use the fitted BB-lite coordinates as a starting point only.
            export OPENBLAS_NUM_THREADS=${SLURM_CPUS_PER_TASK:-4} MKL_NUM_THREADS=${SLURM_CPUS_PER_TASK:-4}
            constraint=gamma
            if [[ $variant == bbwarm ]]; then constraint=normal-multiplicative; fi
            hvp=64
            # The split-score sandwich needs more temporary memory for
            # gamma BB-full. Leave room for the extra post-veto processes.
            if [[ $variant == bbgamma && $treatment == debiased ]]; then hvp=8; fi
            model=(--paramModel SmoothExtendedABCDIsoMT Fake ch0 --covMode observed --hvpBatch "$hvp"
                   --binByBinStatMode full --binByBinStatType "$constraint"
                   --externalPostfit "$B/fits/$tag/fitresults_snapshot.hdf5"
                   --precondition)
            # The first gamma job used a dense transform. The condition-number
            # calculation is expensive. Use Rabbit's free-parameter blocks for
            # subsequent jobs, leaving the physical likelihood unchanged.
            if [[ $variant == bbgamma && $i == 2 ]]; then
                model+=(--preconditionParams '.*' --preconditionBlocks none)
            fi
            debiascov=sandwich ;;
        bbgammacov)
            # A minimization with a saved final snapshot can be followed by
            # a separate, smaller-batch covariance pass after a GPU OOM.
            model=(--paramModel SmoothExtendedABCDIsoMT Fake ch0 --covMode observed --hvpBatch 8
                   --binByBinStatMode full --binByBinStatType gamma
                   --externalPostfit "$bbstudy/bbgamma/$tag/fitresults_snapshot.hdf5" --noFit)
            debiascov=sandwich ;;
        bblite)
            [[ $treatment == debiased ]]
            model+=(--binByBinStatMode lite --binByBinStatType gamma
                    --externalPostfit "$B/fits/$tag/fitresults_snapshot.hdf5" --noFit)
            debiascov=sandwich ;;
        off|min3|min30|bound|deviation)
            [[ $treatment == debiased ]]
            minimum=0; bound=0; deviation=0
            case "$variant" in
                min3) minimum=3 ;;
                min30) minimum=30 ;;
                bound) bound=0.5 ;;
                deviation) deviation=0.1 ;;
            esac
            protect=(--mcStatFoldMinKstat "$minimum" --mcStatFoldBound "$bound" --mcStatFoldMaxDeviation "$deviation")
            model+=(--minimizerMaxiter 150)
            ;;
        *) echo "Unknown variant $variant"; exit 2 ;;
    esac
    if [[ $treatment == debiased ]]; then
        model+=(--mcStatDebias kfold --mcStatDebiasCov "$debiascov" "${protect[@]}")
    fi
    set -x
    time rabbit_fit.py "$dir/WMass.hdf5" -o "$out" -t 0 --unblind -v 4 --doImpacts --globalImpacts \
        --snapshotInterval "$snapshot" "${model[@]}"
    test -s "$out/fitresults.hdf5"
    date
    exit
fi
if [[ $1 == plot ]]; then
    pair=${region}_${treatment}
    out=$B/plots/$pair
    mkdir -p "$out"
    common=("$B/fits/post_$pair/fitresults.hdf5"
        --name 'Veto + low-mass DY + Υ' --poi massShiftW100MeV
        --otherExtensions pdf png -n 50 --oneSidedImpacts --config "$S/impact_styles.py" --pullrange 3.9
        --scaleImpacts 100 --showNumbers --impactType global --impactTitle 'Impacts [MeV]'
        --title CMS --subtitle 'Work in Progress   ' -o "$out")
    compare=("${common[@]}" -r "$B/fits/pre_$pair/fitresults.hdf5" --refName 'Pre-veto')
    set -x
    python3 rabbit/bin/rabbit_plot_pulls_and_impacts.py "${compare[@]}" --grouping max -s absimpact_both
    python3 rabbit/bin/rabbit_plot_pulls_and_impacts.py "${common[@]}" --mode ungrouped \
        --filters '^(CMS_Upsilon|upsilonUnfolded_|upsilonIsoSF_|QCDscaleZmumuLowMass)' --postfix lowMass
    python3 rabbit/bin/rabbit_plot_pulls_and_impacts.py "${compare[@]}" --mode group \
        --filters '^(CMS_background|CMS_Quarkonia|QCDscaleZmumuLowMassMiNNLO|upsilon_iso_sf|upsilon_unfolded|Fake|muon_eff_stat)$' --postfix backgrounds
    date
    exit
fi
if [[ $1 == report ]]; then
    python3 "$S/report.py" --fits-dir "$B/fits" --outdir "$B/plots"
    exit
fi
echo "Unrecognized command $1"; exit 2
