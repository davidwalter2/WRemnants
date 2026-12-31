#!/bin/bash
set -eo pipefail
study=$(cd "$(dirname "$0")" && pwd)
base=/ceph/submit/data/user/d/david_w/WMassAnalysis/261217_companionSurvival
mode=${1:-production}
cd /work/submit/david_w/WRemnants_wt/261216_lowMassVetoFits
test "$(git rev-parse HEAD)" = 464905d6fa4a0d3acc63c04a23703389d51a9b33
export APPTAINER_BIND=/tmp,/run,/home/submit,/work/submit,/ceph/submit,/cvmfs
samples=(Zmumu0p2to2 Zmumu2to10 Upsilon1SToMuMu Upsilon2SToMuMu Upsilon3SToMuMu)
data=/ceph/submit/data/group/cms/store/wmass/NanoAOD
case "$mode" in
  production) export APPTAINER_BIND=$APPTAINER_BIND,/scratch/submit; data=/scratch/submit/cms/wmass/NanoAOD;;
  ceph) export SURVIVAL_CEPH=1; samples=(Zmumu0p2to2 Upsilon1SToMuMu Upsilon2SToMuMu Upsilon3SToMuMu);;
  ceph2) export SURVIVAL_CEPH=1; samples=(Zmumu2to10);;
  *) exit 1;;
esac
out=$base/${mode}_pteta_cpu
mkdir -p "$out"
exec >"$out/run.log" 2>&1
date; hostname; git rev-parse HEAD
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 MKL_NUM_THREADS=1 TF_NUM_INTRAOP_THREADS=1 TF_NUM_INTEROP_THREADS=1 PYTHONDONTWRITEBYTECODE=1 CUDA_VISIBLE_DEVICES=
exec singularity exec /cvmfs/unpacked.cern.ch/gitlab-registry.cern.ch/bendavid/cmswmassdocker/wmassdevrolling:v72 bash -ec 'cpu_path=$LD_LIBRARY_PATH; source setup.sh >/dev/null; export LD_LIBRARY_PATH=$cpu_path; exec python3 -u "$@"' bash \
  "$study/run_companion_survival.py" -- -o "$out" --dataPath "$data" --unfolding --poiAsNoi --maxFiles -1 \
  --unfoldingBins 0 16 --pt 32 26 58 --unfoldingInclusive --noMtGenCut --muonScaleVariation smearingWeightsSplines \
  --upsilonCorr upsilonUnfoldedHelicity --upsilonIsoSF default --pixelMultiplicityWeights both -j "${SLURM_CPUS_PER_TASK:-12}" \
  --recoilUnc --noLowMassDimuonVeto --onlyMainHistograms --noScaleToData --filterProcs "${samples[@]/%/_2016PostVFP}"
