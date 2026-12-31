#!/usr/bin/env bash
# Export shapes at an existing fit result, without refitting or replacing it.
set -euo pipefail
sample=$1
device=$2
repo=/work/submit/david_w/WRemnants
rabbit=/work/submit/david_w/rabbit_wt/261110_fakeFolds
base=/ceph/submit/data/user/d/david_w/WMassAnalysis/rabbit_results
logs=/ceph/submit/data/user/d/david_w/WMassAnalysis/logs/261115_RecoilCalibrationDileptonWide_Zmumu2to10
case $sample in
  withDY2to10)
    directory=$base/261115_RecoilCalibrationDileptonWide_Zmumu2to10/WMass_eta_pt_charge_relIso_mt_lowMassDY_x1p26
    result=$directory/fitresults_x1p26.hdf5
    postfix=x1p26_shapes;;
  withoutDY2to10)
    directory=$base/261112_RecoilCalibrationDileptonWide/WMass_eta_pt_charge_relIso_mt_recoilWide
    result=$directory/fitresults_bbLite_x1p26.hdf5
    postfix=bbLite_x1p26_shapes;;
  *) exit 2;;
esac
trap 'rc=$?; echo "$rc" > "$logs/shapes_${sample}.status"; date -Is; exit "$rc"' EXIT
date -Is
hostname
used=$(nvidia-smi --id="$device" --query-gpu=memory.used --format=csv,noheader,nounits)
if (( used > 100 )); then echo "GPU $device occupied: $used MiB"; exit 71; fi
export APPTAINER_BIND=/tmp,/run,/home/submit,/work/submit,/scratch/submit,/ceph/submit,/cvmfs
export APPTAINERENV_PYTHONPATH=$rabbit:$repo/wums
export APPTAINERENV_CUDA_VISIBLE_DEVICES=$device
export APPTAINERENV_OPENBLAS_NUM_THREADS=4 APPTAINERENV_OMP_NUM_THREADS=4
export APPTAINERENV_MKL_NUM_THREADS=4 APPTAINERENV_NUMEXPR_NUM_THREADS=4
export APPTAINERENV_TF_NUM_INTRAOP_THREADS=4 APPTAINERENV_TF_NUM_INTEROP_THREADS=1
cmd=(python "$rabbit/bin/rabbit_fit.py" "$directory/WMass.hdf5" -o "$directory"
  -t 0 --unblind -v 4 --covMode observed --hvpBatch 128
  --paramModel SmoothExtendedABCDIsoMT Fake ch0
  --externalPostfit "$result" --noFit --saveHists --saveHistsPerProcess
  --computeHistErrors --noChi2 --postfix "$postfix")
for iso in 0 1; do
  for mt in 0 1 2; do
    cmd+=(-m Select ch0 "relIso:$iso,mt:$mt,eta:sum,charge:sum")
    cmd+=(-m Select ch0 "relIso:$iso,mt:$mt,eta:sum")
  done
done
printf '%q ' "${cmd[@]}"; echo
cd "$rabbit"
nice -n 10 singularity exec --nv /cvmfs/unpacked.cern.ch/gitlab-registry.cern.ch/bendavid/cmswmassdocker/wmassdevrolling:latest "${cmd[@]}"
