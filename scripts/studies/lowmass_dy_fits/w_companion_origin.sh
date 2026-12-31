#!/bin/bash
#SBATCH --partition=submit
#SBATCH --time=00:45:00
#SBATCH --cpus-per-task=32
#SBATCH --mem=72G
#SBATCH --job-name=wcomp
set -eo pipefail
base=/ceph/submit/data/user/d/david_w/WMassAnalysis/261218_WcompanionOrigin
study=/work/submit/david_w/WRemnants/scripts/studies/lowmass_dy_fits
cd /work/submit/david_w/WRemnants_wt/261216_lowMassVetoFits
test "$(git rev-parse HEAD)" = 464905d6fa4a0d3acc63c04a23703389d51a9b33
case "$1" in
 W) samples=(Wplusmunu Wminusmunu); n=160;;
 tau) samples=(Wplustaunu Wminustaunu); n=40;;
 DY) samples=(Zmumu0p2to2 Zmumu2to10); n=100;;
 high) samples=(Zmumu10to50); n=320;;
 Y) samples=(Upsilon1SToMuMu Upsilon2SToMuMu Upsilon3SToMuMu); n=-1;;
 *) exit 2;;
esac
out=$base/$1
mkdir -p "$out"
export APPTAINER_BIND=/tmp,/run,/home/submit,/work/submit,/ceph/submit,/scratch/submit,/cvmfs
export APPTAINERENV_WCOMP_OUT="$out" APPTAINERENV_PYTHONDONTWRITEBYTECODE=1 APPTAINERENV_CUDA_VISIBLE_DEVICES=
export APPTAINERENV_OPENBLAS_NUM_THREADS=1 APPTAINERENV_OMP_NUM_THREADS=1 APPTAINERENV_MKL_NUM_THREADS=1
export APPTAINERENV_TF_NUM_INTRAOP_THREADS=1 APPTAINERENV_TF_NUM_INTEROP_THREADS=1
img=/cvmfs/unpacked.cern.ch/gitlab-registry.cern.ch/bendavid/cmswmassdocker/wmassdevrolling:v72
date; hostname; git rev-parse HEAD
nice -n 10 singularity exec "$img" bash -c 'source setup.sh >/dev/null; unset LD_LIBRARY_PATH; exec python3 -u "$@"' bash "$study/run_w_companion_origin.py" \
 --filterProcs "${samples[@]/%/_2016PostVFP}" --nanoVersion v9 --dataPath /scratch/submit/cms/wmass/NanoAOD \
 --maxFiles "$n" -j "${SLURM_CPUS_PER_TASK:-24}" --pt 32 26 58 \
 --upsilonCorr upsilonUnfoldedHelicity --upsilonIsoSF default --pixelMultiplicityWeights both \
 --onlyMainHistograms --noAuxiliaryHistograms --noScaleToData -o "$out"
