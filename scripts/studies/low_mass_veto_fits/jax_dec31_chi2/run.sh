#!/usr/bin/env bash
# Repeat the Dec 29 data fit on its original tensor. Reference in jax_report/cmp2.sh.
set -eo pipefail
out=/ceph/submit/data/user/d/david_w/WMassAnalysis/261231_rabbitVerusJax/chi2
ref=/ceph/submit/data/user/d/david_w/Unfolding/rabbit_results/261229_insitu_unfolding/jax_report
here=$(dirname "$(realpath "$0")")
if [[ ${1:-} != inside ]]; then
    mkdir -p "$out"
    [[ ! -d "$out/jax" && ! -d "$out/tf" ]]
    image=/cvmfs/unpacked.cern.ch/gitlab-registry.cern.ch/bendavid/cmswmassdocker/wmassdevrolling:v72
    srun --partition=submit --nodes=1 --ntasks=1 --cpus-per-task=4 --mem=12G --time=00:15:00 --job-name=jax-chi2 \
        singularity exec --bind /tmp,/work/submit,/ceph/submit,/home/submit,/cvmfs "$image" \
        bash "$here/run.sh" inside 2>&1 | tee -a "$out/runner.log"
    exit
fi
if [[ ${2:-} == retry ]]; then
    out="$out/submit82"
fi
ulimit -c 0
cd "$out"
date
uname -n
echo "Job ${SLURM_JOB_ID:-interactive}"
export PYTHONDONTWRITEBYTECODE=1 PYTHONUNBUFFERED=1 CUDA_VISIBLE_DEVICES="" JAX_PLATFORMS=cpu
export OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 OMP_NUM_THREADS=1 TF_NUM_INTRAOP_THREADS=1 TF_NUM_INTEROP_THREADS=1
export JAX_COMPILATION_CACHE_DIR="$out/cache"
tf=/work/submit/david_w/WRemnants_wt/261227_insituDelta/rabbit
jax=/work/submit/david_w/rabbit-verus-jax
export PYTHONPATH="$tf/../wums"
maps=(--saveHists --computeHistErrors -m Project ch1 a -m Select ch1)
fit_case() {
    local name=$1
    shift
    local result="$out/$engine/$name" rc=0
    mkdir -p "$result"
    local cmd=(python3 "$RABBIT_BASE/bin/rabbit_fit.py" "$ref/test_tensor.hdf5" -t 0 --unblind -v 4 "$@" -o "$result")
    printf '%q ' "${cmd[@]}" > "$result/run.log"
    printf '\n' >> "$result/run.log"
    "${cmd[@]}" >> "$result/run.log" 2>&1 || rc=$?
    echo "$rc" > "$result/exit"
    echo "$engine $name exit=$rc"
}
suite() (
    engine=$1
    source "$2/setup.sh"
    git -C "$RABBIT_BASE" rev-parse HEAD
    git -C "$RABBIT_BASE" diff --stat
    if [[ $engine == jax ]]; then
        fit_case full --saveHists --saveHistsPerProcess --computeHistErrors --computeHistCov --computeHistImpacts \
            --computeVariations --doImpacts --globalImpacts --gaussianGlobalImpacts -m Project ch1 a -m Select ch1
    fi
    fit_case no_hessian "${maps[@]}" --noChi2 --noHessian
    fit_case no_bb "${maps[@]}" --noBinByBinStat
    fit_case no_folds --mcStatDebias kfold
)
suite jax "$jax" &
jpid=$!
if [[ ${2:-} != retry ]]; then
    suite tf "$tf" &
    tpid=$!
fi
wait "$jpid"
if [[ ${2:-} != retry ]]; then
    wait "$tpid"
fi
source "$tf/setup.sh"
python3 "$here/compare.py" "$ref" "$out" | tee "$out/comparison.log"
