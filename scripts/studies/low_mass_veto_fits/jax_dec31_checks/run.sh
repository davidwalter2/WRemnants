#!/usr/bin/env bash
# Launch with bash run.sh [new-output-directory] from a SubMIT login node.
# The Dec 31 comparison ran on submit82 with CPU_SET=180-183, WMass v72.
# For an interactive repeat, inspect free CPUs first and set CPU_SET on submit82.
set -eo pipefail
base=/work/submit/david_w/WRemnants_wt/261216_lowMassVetoFits
self=$(realpath "$0")
out=${1:-/ceph/submit/data/user/d/david_w/WMassAnalysis/261231_rabbitVerusJax/cpucheck/run_$(date +%y%m%d_%H%M%S)}
if [[ ${2:-} != inside ]]; then
    if [[ -n ${CPU_SET:-} ]]; then
        [[ $(hostname -s) == submit82 ]] || { echo "Use CPU_SET on submit82 only." >&2; exit 2; }
        launch=(taskset -c "$CPU_SET" nice -n 10)
    else
        launch=(srun --partition=submit --nodes=1 --ntasks=1 --cpus-per-task=4 --mem=12G --time=00:18:00 --job-name=jax-cpu-check)
    fi
    mkdir -p "$(dirname "$out")"
    mkdir "$out"
    image=/cvmfs/unpacked.cern.ch/gitlab-registry.cern.ch/bendavid/cmswmassdocker/wmassdevrolling:v72
    "${launch[@]}" singularity exec --bind /tmp,/work/submit,/ceph/submit,/home/submit,/cvmfs "$image" \
        bash "$self" "$out" inside 2>&1 | tee "$out/runner.log"
    exit
fi
export PYTHONDONTWRITEBYTECODE=1 PYTHONUNBUFFERED=1 CUDA_VISIBLE_DEVICES="" JAX_PLATFORMS=cpu
export OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 OMP_NUM_THREADS=1 TF_NUM_INTRAOP_THREADS=1 TF_NUM_INTEROP_THREADS=1
export JAX_COMPILATION_CACHE_DIR="$out/cache"
ulimit -c 0
date
uname -n
if [[ -n ${SLURM_JOB_ID:-} ]]; then echo "Slurm job $SLURM_JOB_ID"; fi
cd "$out"
export PYTHONPATH="$base/wums"
test "$(git -C "$base/rabbit" rev-parse --short=8 HEAD)" = c4a2b2e8
(
    source "$base/rabbit/setup.sh"
    python3 "$base/rabbit/tests/make_tensor.py" -o "$out" > make_tensor.log 2>&1
)

run_case() {
    local name=$1
    shift
    local d="$out/$engine/$name" rc=0
    mkdir -p "$d"
    local cmd=(python3 "$RABBIT_BASE/bin/rabbit_fit.py" "$out/test_tensor.hdf5" --unblind -o "$d" "$@")
    printf '%q ' "${cmd[@]}" > "$d/run.log"
    printf '\n' >> "$d/run.log"
    "${cmd[@]}" >> "$d/run.log" 2>&1 || rc=$?
    echo "$rc" > "$d/exit"
    echo "$engine $name exit=$rc"
}

run_suite() (
    local engine=$1
    source "$2/setup.sh"
    git -C "$RABBIT_BASE" rev-parse HEAD
    run_case asimov -t -1 --setConstraintMinimum slope_background 1.5
    run_case reference -t 0
    run_case svd -t 0 -r SVD Select ch0 --regularizationStrength 3.0
    run_case svd2d -t 0 -r SVD Select ch1 --regularizationStrength 3.0
    run_case invalid_reg -t 0 --regularization bogus.Regularizer x
    run_case invalid_mapping -t 0 -m no.such.Mapping ch1
)
run_suite tf "$base/rabbit" &
tf_pid=$!
run_suite jax /work/submit/david_w/rabbit-verus-jax &
jax_pid=$!
wait "$tf_pid"
wait "$jax_pid"
source "$base/rabbit/setup.sh"
python3 "$(dirname "$self")/compare.py" "$out" | tee "$out/comparison.log"
