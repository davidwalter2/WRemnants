#!/bin/bash
# Run on a compute node. For the December 17 comparison use 24 CPUs.
set -e
cd /work/submit/david_w/WRemnants_wt/261216_lowMassVetoFits
out=/ceph/submit/data/user/d/david_w/WMassAnalysis/261217_WcompanionCuts
study=/work/submit/david_w/WRemnants/scripts/studies/lowmass_dy_fits
export APPTAINER_BIND=/tmp,/run,/home/submit,/work/submit,/ceph/submit,/cvmfs
export APPTAINERENV_PYTHONDONTWRITEBYTECODE=1 APPTAINERENV_CUDA_VISIBLE_DEVICES=
export APPTAINERENV_OPENBLAS_NUM_THREADS=1 APPTAINERENV_OMP_NUM_THREADS=1 APPTAINERENV_MKL_NUM_THREADS=1
export APPTAINERENV_TF_NUM_INTRAOP_THREADS=1 APPTAINERENV_TF_NUM_INTEROP_THREADS=1
img=/cvmfs/unpacked.cern.ch/gitlab-registry.cern.ch/bendavid/cmswmassdocker/wmassdevrolling:v72
mkdir -p "$out"
date; git rev-parse HEAD
nice -n 10 singularity exec "$img" bash -c 'source setup.sh >/dev/null; unset LD_LIBRARY_PATH; exec python3 -u "$@"' bash "$study/run_companion_cuts.py" -- \
    --filterProcs Wplusmunu_2016PostVFP Wminusmunu_2016PostVFP Wplustaunu_2016PostVFP Wminustaunu_2016PostVFP \
    --nanoVersion v15 --dataPath /ceph/submit/data/group/cms/store/group/zmass/NanoAOD \
    --maxFiles 32 -j "${SLURM_CPUS_PER_TASK:-24}" --pt 32 26 58 \
    --onlyMainHistograms --noAuxiliaryHistograms --noScaleToData -o "$out" --postfix cuts_cpu_v15 > "$out/cpu.log" 2>&1
tail "$out/cpu.log"
nice -n 10 singularity exec "$img" bash -c 'source setup.sh >/dev/null; unset LD_LIBRARY_PATH; exec python3 -u "$@"' bash "$study/summarize_companion_cuts.py" "$out"/*_cuts_cpu_v15.hdf5
python3 "$study/report_companion_cuts.py" "$out"
