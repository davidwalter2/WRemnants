#!/usr/bin/env bash
set -euo pipefail
repo=/work/submit/david_w/WRemnants
logs=/ceph/submit/data/user/d/david_w/WMassAnalysis/logs/261115_RecoilCalibrationDileptonWide_Zmumu2to10
out=/home/submit/david_w/public_html/WMass/261115_mw_lowMassDY
trap 'rc=$?; echo "$rc" > "$logs/finalize.status"; date -Is; exit "$rc"' EXIT
for fit in sr_x1p26 sr_kfold abcd_x1p26 abcd_kfold; do
  while [[ ! -f $logs/fit_${fit}.status ]]; do sleep 15; done
  if [[ $(cat "$logs/fit_${fit}.status") != 0 ]]; then
    echo "Fit failed: $fit"
    exit 1
  fi
done
cd "$repo"
bash scripts/studies/lowmass_dy_fits/run_plots.sh --keys abcd_x1p26 abcd_kfold
export APPTAINER_BIND=/tmp,/run,/home/submit,/work/submit,/scratch/submit,/ceph/submit,/cvmfs
export APPTAINERENV_OPENBLAS_NUM_THREADS=2 APPTAINERENV_OMP_NUM_THREADS=2
export APPTAINERENV_MPLCONFIGDIR=/tmp/lowmass_dy_mpl
export APPTAINERENV_CUDA_VISIBLE_DEVICES=
singularity exec /cvmfs/unpacked.cern.ch/gitlab-registry.cern.ch/bendavid/cmswmassdocker/wmassdevrolling:latest \
  bash -c 'source setup.sh >/dev/null; exec python scripts/studies/lowmass_dy_fits/compare_fits.py --manifest scripts/studies/lowmass_dy_fits/comparison_manifest.json --outdir "$1"' bash "$out"
