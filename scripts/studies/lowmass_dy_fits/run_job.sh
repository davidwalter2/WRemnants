#!/usr/bin/env bash
# Reproduce the four low-mass DY fits; submit this script on a compute host.
set -euo pipefail
phase=$1
mode=$2
stat=$3
device=${4:-cpu}
repo=/work/submit/david_w/WRemnants
rabbit=/work/submit/david_w/rabbit_wt/261110_fakeFolds
base=/ceph/submit/data/user/d/david_w/WMassAnalysis
out=$base/rabbit_results/261115_RecoilCalibrationDileptonWide_Zmumu2to10
logs=$base/logs/261115_RecoilCalibrationDileptonWide_Zmumu2to10
input=$base/histmaker_results/261112_RecoilCalibrationDileptonWide/mw_with_mu_eta_pt_scetlib_dyturbo_CT18Z_N3p0LL_N2LO_Corr_maxFiles_m1_with_Zmumu2to10.hdf5
image=/cvmfs/unpacked.cern.ch/gitlab-registry.cern.ch/bendavid/cmswmassdocker/wmassdevrolling:latest
case $mode in
  sr) axes=eta_pt_charge; fitvar=eta-pt-charge;;
  abcd) axes=eta_pt_charge_relIso_mt; fitvar=eta-pt-charge-relIso-mt;;
  *) exit 2;;
esac
case $stat in x1p26|kfold) ;; *) exit 2;; esac
postfix=lowMassDY_$stat
tensor_dir=$out/WMass_${axes}_${postfix}
mkdir -p "$logs" "$out"
status=$logs/${phase}_${mode}_${stat}.status
trap 'rc=$?; echo "$rc" > "$status"; date -Is; exit "$rc"' EXIT
date -Is
hostname
export APPTAINER_BIND=/tmp,/run,/home/submit,/work/submit,/scratch/submit,/ceph/submit,/cvmfs
export APPTAINERENV_OPENBLAS_NUM_THREADS=16 APPTAINERENV_OMP_NUM_THREADS=16
export APPTAINERENV_MKL_NUM_THREADS=16 APPTAINERENV_NUMEXPR_NUM_THREADS=16
export APPTAINERENV_TF_NUM_INTRAOP_THREADS=16 APPTAINERENV_TF_NUM_INTEROP_THREADS=2
if [[ $phase == setup ]]; then
  extra=(--binByBinStatScaleForMW 1.26)
  if [[ $stat == kfold ]]; then extra=(--mcStatFolds 2 --binByBinStatScaleForMW 1.0); fi
  cmd=(python scripts/rabbit/setupRabbit.py -i "$input" -o "$out" --realData --fitvar "$fitvar" "${extra[@]}" --postfix "$postfix")
  printf '%q ' "${cmd[@]}"; echo
  export APPTAINERENV_CUDA_VISIBLE_DEVICES=
  nice -n 10 singularity exec "$image" bash -c 'cd /work/submit/david_w/WRemnants; source setup.sh >/dev/null; exec "$@"' bash "${cmd[@]}"
elif [[ $phase == fit ]]; then
  extra=(--covMode fisher --hvpBatch 256)
  if [[ $mode == abcd ]]; then
    extra=(--covMode observed --hvpBatch 128 --paramModel SmoothExtendedABCDIsoMT Fake ch0 --snapshotInterval 1)
  fi
  if [[ $stat == kfold ]]; then
    extra+=(--mcStatDebias kfold)
    if [[ $mode == abcd ]]; then extra+=(--mcStatFoldBound 0.5 --mcStatFoldMaxDeviation 0.1); fi
  fi
  # Use the corresponding converged reference solely as the starting point.
  ref=$base/rabbit_results/261112_RecoilCalibrationDileptonWide
  case ${mode}_${stat} in
    sr_x1p26) ref+=/WMass_eta_pt_charge_recoilWide_x1p26/fitresults_bbLite_x1p26_fisher.hdf5;;
    sr_kfold) ref+=/WMass_eta_pt_charge_recoilWide/fitresults_bbLite_kfold_fisher.hdf5;;
    abcd_x1p26) ref+=/WMass_eta_pt_charge_relIso_mt_recoilWide/fitresults_bbLite_x1p26.hdf5;;
    abcd_kfold) ref+=/WMass_eta_pt_charge_relIso_mt_recoilWide_mcStatFolds2/fitresults_bbLite_kfold_bound0p5_maxDev0p1.hdf5;;
  esac
  cmd=(python "$rabbit/bin/rabbit_fit.py" "$tensor_dir/WMass.hdf5" -o "$tensor_dir" -t 0 --unblind -v 4 "${extra[@]}" --externalPostfit "$ref" --postfix "$stat" --doImpacts --globalImpacts)
  export APPTAINERENV_PYTHONPATH=$rabbit:$repo/wums
  nv=()
  if [[ $device == cpu ]]; then
    export APPTAINERENV_CUDA_VISIBLE_DEVICES=
  else
    used=$(nvidia-smi --id="$device" --query-gpu=memory.used --format=csv,noheader,nounits)
    if (( used > 100 )); then
      echo "GPU $device is occupied ($used MiB); refusing to displace another workload."
      exit 71
    fi
    nv=(--nv)
    export APPTAINERENV_CUDA_VISIBLE_DEVICES=$device
  fi
  printf '%q ' "${cmd[@]}"; echo
  cd "$rabbit"
  nice -n 10 singularity exec "${nv[@]}" "$image" "${cmd[@]}"
else
  exit 2
fi
