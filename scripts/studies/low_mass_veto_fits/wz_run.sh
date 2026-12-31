#!/usr/bin/env bash
# bash wz_run.sh GPU_LIST tf|jax|adapter|jax229|jax231 LABEL [card] [plain|fold|abcd|sr] [batch] [method]
set -eo pipefail
here=$(dirname "$(realpath "$0")")
if [[ $1 != inside ]]; then
    export CUDA_VISIBLE_DEVICES=$1
    IFS=, read -ra gpus <<< "$1"
    for device in "${gpus[@]}"; do
        test "$(nvidia-smi -i "$device" --query-gpu=memory.used --format=csv,noheader,nounits)" -lt 50 || exit 4
    done
    export APPTAINER_BIND=/tmp,/run,/home/submit,/work/submit,/ceph/submit,/cvmfs
    shift
    exec singularity exec --nv /cvmfs/unpacked.cern.ch/gitlab-registry.cern.ch/bendavid/cmswmassdocker/wmassdevrolling:v72 bash "$here/wz_run.sh" inside "$@"
fi
shift
orig=/ceph/submit/data/user/d/david_w/WMassAnalysis/rabbit_results/261214_inSitu_topTheorySysts_WZ/Combination_ZMassDileptonWMass
base=/ceph/submit/data/user/d/david_w/WMassAnalysis/261221_rabbitVerusJax/wz8
repo=/work/submit/david_w/WRemnants
jax=/work/submit/david_w/rabbit-verus-jax-261221
revision=cabefbe685f5eb8e0a72ace16ef49a683c3ee715
if [[ $1 == jax229 || $1 == jax231 ]]; then
    jax=/work/submit/david_w/rabbit-verus-jax
    revision=5a608a4844d11e121f1aca563cd55f6664141676
    base=/ceph/submit/data/user/d/david_w/WMassAnalysis/261229_rabbitVerusJax
    if [[ $1 == jax231 ]]; then
        revision=b8d23b9749a9b0bc65108e902507e44cf5c13103
        base=/ceph/submit/data/user/d/david_w/WMassAnalysis/261231_rabbitVerusJax
    fi
fi
if [[ -n $WZ_ENGAGING ]]; then
    base=$WZ_ENGAGING
    orig=$base/inputs
    repo=$base/rabbit
    jax=$base/jax
    export PYTHONPATH="$base/wums:$PYTHONPATH"
fi
out=$base/$2
card=${3:-$orig/Combination.hdf5}
mode=${4:-plain}
batch=${5:-128}
method=${6:-tf-trust-exact}
seed=$orig/fitresults_topSysts_noTopNorm_exact.hdf5
if [[ $mode == abcd && -n $WZ_ENGAGING ]]; then
    repo=$base/tf_w
fi
# The original GPU path produced the wrong split-response mask on this card.
# Use a separately patched copy for the H200 run, leaving the checkout alone.
if [[ -n $WZ_ENGAGING && $mode == fold && $1 == tf && $2 == tf_fold_h200* ]]; then
    repo=$base/tf_chunks
    test -f "$base/masks.json"
    test -f "$repo/rabbit/fitter.py"
fi
IFS=, read -ra gpus <<< "$CUDA_VISIBLE_DEVICES"
run=(rabbit_fit.py)
case $1 in
    tf) cd "$repo" ;;
    jax|adapter|jax229|jax231)
        cd "$jax"
        if [[ -z $WZ_ENGAGING ]]; then
            test "$(git rev-parse HEAD)" = "$revision"
            if [[ ( $1 != jax229 && $1 != jax231 ) || ( $mode != abcd && $mode != sr ) ]]; then
                export PYTHONPATH="$repo/wums:$PYTHONPATH"
            fi
        elif [[ $1 == jax229 || $1 == jax231 ]]; then
            test "$(cat REVISION)" = "$revision"
        fi
        export JAX_PLATFORMS=cuda JAX_COMPILATION_CACHE_DIR=$base/cache/$mode
        if [[ $1 == jax229 || $1 == jax231 || $2 == jax_plain_* || $2 == jax_fold_* ]]; then
            export JAX_COMPILATION_CACHE_DIR=$base/cache/$2
        fi
        if [[ $1 == adapter ]]; then
            run=(bash "$here/wz_adapter/rabbit_fit_wz.sh")
        fi ;;
    *) exit 2 ;;
esac
source setup.sh
export PYTHONDONTWRITEBYTECODE=1 PYTHONUNBUFFERED=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 OMP_NUM_THREADS=8 TF_NUM_INTRAOP_THREADS=8 TF_NUM_INTEROP_THREADS=2
ulimit -c 0
mkdir "$out"
exec >"$out/run.log" 2>&1
if [[ $1 == jax229 || $1 == jax231 ]]; then
    echo "rabbit-verus-jax $revision (upstream, no adapter)"
    python3 -c 'import importlib.metadata as m; print("JAX", m.version("jax"), "jaxlib", m.version("jaxlib"))'
fi
if [[ $mode == plain && -n $WZ_ENGAGING && $card == "$orig/ordinary.hdf5" ]]; then
    # Create a physical copy of the control on the worker before starting the timer.
    # The same HDF5 copy as wz_pair.py avoids sending all nominal arrays twice.
    python3 - "$orig/folded.hdf5" "$out/ordinary.hdf5" <<'PY'
import sys, h5py
with h5py.File(sys.argv[1]) as f, h5py.File(sys.argv[2], 'x') as out:
    for key in f.attrs:
        if key != 'mcstat_fold_k':
            out.attrs[key] = f.attrs[key]
    for key in f:
        if key not in ('hnorm_folds','hsumw2_folds','hlogk_folds'):
            f.copy(key,out)
PY
    card=$out/ordinary.hdf5
fi
extra=()
if [[ $mode == fold || $mode == abcd ]]; then
    python3 -c 'import sys,h5py; f=h5py.File(sys.argv[1]); print(list(f)); assert "hnorm_folds" in f and "hlogk_folds" in f' "$card"
    extra=(--mcStatDebias kfold --mcStatDebiasCov curvature --mcStatFoldMinKstat 30 --mcStatFoldBound 0.5 --mcStatFoldMaxDeviation 0.1)
fi
if [[ $mode == sr ]]; then
    if [[ $card == *_sr_debiased/WMass.hdf5 ]]; then
        extra=(--mcStatDebias kfold --mcStatDebiasCov curvature --mcStatFoldMinKstat 3)
    else
        [[ $card == *_sr_inflated/WMass.hdf5 ]]
    fi
    exec python3 "$here/wz_monitor.py" "$out" "${run[@]}" "$card" -o "$out" \
        -t 0 --unblind -v 4 --doImpacts --globalImpacts --snapshotInterval 0.1 \
        --covMode fisher --hvpBatch "$batch" "${extra[@]}"
fi
if [[ $mode == abcd ]]; then
    exec python3 "$here/wz_monitor.py" "$out" "${run[@]}" "$card" -o "$out" \
        -t 0 --unblind -v 4 --doImpacts --globalImpacts --snapshotInterval 0.1 \
        --paramModel SmoothExtendedABCDIsoMT Fake ch0 --covMode observed --hvpBatch "$batch" "${extra[@]}"
fi
group=eta:abs:0:1.2:2.4
exec python3 "$here/wz_monitor.py" "$out" "${run[@]}" "$card" -o "$out" \
    --externalPostfit "$seed" -t 0 -v 4 --nDevices "${#gpus[@]}" --hvpBatch "$batch" --minimizerMethod "$method" \
    --paramModel SmoothExtendedABCDIsoMT Fake ch4 \
    --paramModel AxisExpPolyModel ss_failIso,ch1 Fake@failIso pt,recoUT_quantile eta 1,2:2 none \
    --paramModel AxisExpPolyModel ss_failHLT,ch2 Fake@failHLT pt,recoUT_quantile eta 3,4 "$group" "$group" "$group" "$group" "$group" none \
    --paramModel AxisExpPolyModel ss_failID,ch3 Fake@failID pt eta 1 none \
    --unblind massShiftW100MeV "${extra[@]}"
