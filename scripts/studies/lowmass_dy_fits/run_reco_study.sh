#!/usr/bin/env bash
set -euo pipefail
kind=$1
repo=/work/submit/david_w/WRemnants
base=/ceph/submit/data/user/d/david_w/WMassAnalysis
out=$base/rabbit_results/261115_RecoilCalibrationDileptonWide_Zmumu2to10/reconstruction
logs=$base/logs/261115_RecoilCalibrationDileptonWide_Zmumu2to10
case $kind in
  pilot1) files=1; threads=8; snapshot=(--snapshot);;
  full) files=-1; threads=96; snapshot=();;
  full_final) files=-1; threads=96; snapshot=();;
  full_detail)
    files=-1; threads=96
    snapshot=(--snapshot --snapshot-filter 'lmdy_partnerGenIndex >= 0 && ((lmdy_partnerPt > 15. && std::abs(lmdy_partnerEta) < 2.4 && lmdy_directCount == 0) || lmdy_pairDR < 0.05)');;
  *) exit 2;;
esac
trap 'rc=$?; echo "$rc" > "$logs/reco_${kind}.status"; date -Is; exit "$rc"' EXIT
date -Is
hostname
export APPTAINER_BIND=/tmp,/run,/home/submit,/work/submit,/scratch/submit,/ceph/submit,/cvmfs
export APPTAINERENV_CUDA_VISIBLE_DEVICES=
export APPTAINERENV_OPENBLAS_NUM_THREADS=1 APPTAINERENV_OMP_NUM_THREADS=1
export APPTAINERENV_MKL_NUM_THREADS=1 APPTAINERENV_NUMEXPR_NUM_THREADS=1
export APPTAINERENV_TF_NUM_INTRAOP_THREADS=1 APPTAINERENV_TF_NUM_INTEROP_THREADS=1
cd "$repo"
/usr/bin/time -v nice -n 10 singularity exec /cvmfs/unpacked.cern.ch/gitlab-registry.cern.ch/bendavid/cmswmassdocker/wmassdevrolling:latest \
  bash -c 'source setup.sh >/dev/null; exec python scripts/studies/lowmass_dy_fits/run_reco_diagnostics.py "$@"' bash \
  --inputs "$out/source_inputs.json" --outdir "$out/$kind" --threads "$threads" \
  --files "$files" --postfix "$kind" "${snapshot[@]}"
