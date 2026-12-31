#!/usr/bin/env bash
# bash jax_dec31_unfold.sh GPU tnp|insitu params|hist [output_label]
set -eo pipefail
here=$(dirname "$(realpath "$0")")
if [[ $1 != inside ]]; then
    export CUDA_VISIBLE_DEVICES=$1
    test "$(nvidia-smi -i "$1" --query-gpu=memory.used --format=csv,noheader,nounits)" -lt 50 || exit 4
    export APPTAINER_BIND=/tmp,/run,/home/submit,/work/submit,/ceph/submit,/cvmfs
    shift
    exec singularity exec --nv /cvmfs/unpacked.cern.ch/gitlab-registry.cern.ch/bendavid/cmswmassdocker/wmassdevrolling:v72 bash "$here/jax_dec31_unfold.sh" inside "$@"
fi
shift
source_dir=/ceph/submit/data/user/d/david_w/Unfolding/rabbit_results/261229_insitu_unfolding
base=/ceph/submit/data/user/d/david_w/WMassAnalysis/261231_rabbitVerusJax
label=${3:-jax_${1}_${2}}
out=$base/$label
card=$source_dir/test/Combination_ZMassDileptonWMass_$1/Combination.hdf5
cd /work/submit/david_w/rabbit-verus-jax
test "$(git rev-parse HEAD)" = b8d23b9749a9b0bc65108e902507e44cf5c13103
export PYTHONPATH="/work/submit/david_w/WRemnants/wums:$PYTHONPATH"
source setup.sh
export JAX_PLATFORMS=cuda JAX_COMPILATION_CACHE_DIR=$base/cache/$label
export PYTHONDONTWRITEBYTECODE=1 PYTHONUNBUFFERED=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 OMP_NUM_THREADS=8
ulimit -c 0
mkdir "$out"
exec >"$out/run.log" 2>&1
git rev-parse HEAD
g=eta:abs:0:1.2:2.4
case $1 in
    tnp) model=(--paramModel SmoothExtendedABCDIsoMT Fake ch1) ;;
    insitu) model=(--paramModel SmoothExtendedABCDIsoMT Fake ch4
        --paramModel AxisExpPolyModel ss_failIso,ch1 Fake@failIso pt,recoUT_quantile eta 1,2:2 none
        --paramModel AxisExpPolyModel ss_failHLT,ch2 Fake@failHLT pt,recoUT_quantile eta 3,4 "$g" "$g" "$g" "$g" "$g" none
        --paramModel AxisExpPolyModel ss_failID,ch3 Fake@failID pt eta 1 none) ;;
    *) exit 2 ;;
esac
case $2 in
    params) opts=(--minimizerMethod trust-exact --globalImpacts --noChi2) ;;
    hist)
        source "$source_dir/mappings.sh" 0 14
        read -ra mappings <<< "$MAPS"
        opts=(--hvpBatch 128 --minimizerMethod tf-trust-exact --saveHists --computeHistErrors --computeHistImpacts --noChi2 "${mappings[@]}") ;;
    *) exit 2 ;;
esac
exec python3 "$here/wz_monitor.py" "$out" rabbit_fit.py "$card" -o "$out" -t -1 -v 4 \
    --setConstraintMinimum massShiftW10MeV -2.6 "${model[@]}" "${opts[@]}"
