#!/usr/bin/env bash
set -euo pipefail
logs=/ceph/submit/data/user/d/david_w/WMassAnalysis/logs/261115_RecoilCalibrationDileptonWide_Zmumu2to10
trap 'rc=$?; echo "$rc" > "$logs/plot_shapes.status"; date -Is; exit "$rc"' EXIT
for sample in withDY2to10 withoutDY2to10; do
  while [[ ! -f $logs/shapes_${sample}.status ]]; do sleep 15; done
  if [[ $(cat "$logs/shapes_${sample}.status") != 0 ]]; then
    echo "Shape export failed: $sample"
    exit 1
  fi
done
cd /work/submit/david_w/WRemnants
export APPTAINER_BIND=/tmp,/run,/home/submit,/work/submit,/scratch/submit,/ceph/submit,/cvmfs
export APPTAINERENV_OPENBLAS_NUM_THREADS=2 APPTAINERENV_OMP_NUM_THREADS=2
export APPTAINERENV_MPLCONFIGDIR=/tmp/lowmass_dy_mpl
export APPTAINERENV_CUDA_VISIBLE_DEVICES=
singularity exec /cvmfs/unpacked.cern.ch/gitlab-registry.cern.ch/bendavid/cmswmassdocker/wmassdevrolling:latest \
  bash -c 'source setup.sh >/dev/null; exec python scripts/studies/lowmass_dy_fits/plot_region_shapes.py'
