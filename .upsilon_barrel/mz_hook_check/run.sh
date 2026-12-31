#!/bin/bash
set -e
repo=/work/submit/david_w/WRemnants
cd "$repo"
out="$repo/.upsilon_barrel/mz_hook_check"
export APPTAINERENV_PYTHONPATH="$repo:$repo/narf:$repo/wums:$repo/rabbit:/opt/lhapdf/lib/python3.13/site-packages"
export APPTAINERENV_OPENBLAS_NUM_THREADS=1 APPTAINERENV_OMP_NUM_THREADS=1 APPTAINERENV_MKL_NUM_THREADS=1
export APPTAINERENV_TF_NUM_INTRAOP_THREADS=1 APPTAINERENV_TF_NUM_INTEROP_THREADS=1 APPTAINERENV_CUDA_VISIBLE_DEVICES=""
export APPTAINER_BIND=/tmp,/work/submit,/home/submit,/ceph/submit,/scratch/submit,/cvmfs
image=/cvmfs/unpacked.cern.ch/gitlab-registry.cern.ch/bendavid/cmswmassdocker/wmassdevrolling:v53
exec nice -n 12 singularity exec "$image" bash -c 'source setup.sh >/dev/null && exec python -u scripts/histmakers/mz_dilepton.py "$@"' mz --mll 2 20 --nonTrigMuonPt 3 --nonTrigMuonId loose --muonCorrData none --muonCorrMC none --noSmearing --cvhBadModules none --onlyMainHistograms --auxiliaryProcs Quarkonia --filterProcs Upsilon1SToMuMu_2016PostVFP Upsilon2SToMuMu_2016PostVFP Upsilon3SToMuMu_2016PostVFP Zmumu2to10_2016PostVFP Zmumu10to50_2016PostVFP --maxFiles 1 -j 4 -o "$out" --mllRegions 2 2.95 3.25 3.55 3.8 9.2 9.7 9.85 10.15 10.2 10.5 20 --postfix smoke --upsilonUnfolded "$1" --mllRegionsCorrectionControl --dyVacuumPolarization --theoryCorr --ewTheoryCorr --pdfs --largePtScales --noScaleToData
