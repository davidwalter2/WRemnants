#!/usr/bin/env bash
set -eo pipefail
cd /work/submit/david_w/WRemnants
if [[ $1 != inside ]]; then
    export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 MKL_NUM_THREADS=1 NUMEXPR_NUM_THREADS=1 PYTHONDONTWRITEBYTECODE=1
    ulimit -c 0
    exec singularity exec --bind /tmp,/work/submit,/home/submit,/ceph/submit,/scratch/submit,/cvmfs \
        /cvmfs/unpacked.cern.ch/gitlab-registry.cern.ch/bendavid/cmswmassdocker/wmassdevrolling:v72 \
        bash "$(realpath "$0")" inside "$@" > /ceph/submit/data/user/d/david_w/WMassAnalysis/261221_rabbitVerusJax/wz8/logs/"$2.log" 2>&1
fi
shift
source setup.sh
exec python3 -u /work/submit/david_w/WRemnants/scripts/studies/low_mass_veto_fits/wz_refill.py "$@"
