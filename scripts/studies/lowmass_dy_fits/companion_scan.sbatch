#!/bin/bash
#SBATCH --job-name=mw_companion
#SBATCH --partition=submit,submit-gpu-express
#SBATCH --time=00:55:00
#SBATCH --cpus-per-task=4
#SBATCH --mem=72G
#SBATCH --array=0-4
#SBATCH --output=/ceph/submit/data/user/d/david_w/WMassAnalysis/histmaker_results/261209_KF_companion_veto/logs/%A_%a.log
set -eu
study=/work/submit/david_w/WRemnants/scripts/studies/lowmass_dy_fits
wt=/work/submit/david_w/WRemnants_wt/261207_lowMassDY_VPmass
base=/ceph/submit/data/user/d/david_w/WMassAnalysis/histmaker_results
out=${MW_COMPANION_OUTDIR:-$base/261209_KF_companion_veto}
case "$SLURM_ARRAY_TASK_ID" in
  0) samples=(Zmumu0p2to2 Zmumu2to10 Zmumu10to50);;
  1) samples=(Upsilon1SToMuMu Upsilon2SToMuMu Upsilon3SToMuMu);;
  2) samples=(JPsiToMuMu Psi2SToMuMu Ztautau10to50);;
  3) samples=(Wplusmunu Wminusmunu Zmumu);;
  4) samples=(Wplustaunu Wminustaunu Ztautau);;
esac
cd "$wt"
img=/cvmfs/unpacked.cern.ch/gitlab-registry.cern.ch/bendavid/cmswmassdocker/wmassdevrolling:v72
export APPTAINER_BIND=/tmp,/run,/home/submit,/work/submit,/scratch/submit,/ceph/submit,/cvmfs,/etc/grid-security
export APPTAINERENV_PYTHONDONTWRITEBYTECODE=1 APPTAINERENV_CUDA_VISIBLE_DEVICES=
export APPTAINERENV_OPENBLAS_NUM_THREADS=1 APPTAINERENV_OMP_NUM_THREADS=1 APPTAINERENV_MKL_NUM_THREADS=1
export APPTAINERENV_TF_NUM_INTRAOP_THREADS=1 APPTAINERENV_TF_NUM_INTEROP_THREADS=1
echo "Started $(date -Is) on $(hostname)"
git rev-parse HEAD
singularity exec "$img" bash -c 'source setup.sh >/dev/null; exec python -u "$@"' bash \
    "$study/${MW_COMPANION_RUNNER:-run_companion_scan.py}" -- --filterProcs "${samples[@]/%/_2016PostVFP}" \
    --maxFiles "${SCAN_FILES:-4}" -j "$SLURM_CPUS_PER_TASK" --dataPath /scratch/submit/cms/wmass/NanoAOD \
    --recoilModel /work/submit/david_w/RecoilCalibration/data/highPU_DeepMETPVRobust_v4_dilepton_wide/model_mc_data.tflite \
    --recoilQtMax 200 --dyVacuumPolarization \
    --pixelMultiplicityFile "$base/261110_pixelMultiplicityResponse/pixelcorr.pkl.lz4" --pixelMultiplicityWeights both \
    --onlyMainHistograms --noAuxiliaryHistograms --noScaleToData -o "$out" --postfix "companion_${SLURM_ARRAY_TASK_ID}"
