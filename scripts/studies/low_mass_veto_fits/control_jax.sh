#!/bin/bash
# Same GPU, pre-veto inflated Gaussian. Keep traditional impacts.
set -eo pipefail
if [[ $1 != inside ]]; then
    export CUDA_VISIBLE_DEVICES=$1
    export APPTAINER_BIND=/tmp,/run,/home/submit,/work/submit,/ceph/submit,/cvmfs
    exec singularity exec --nv /cvmfs/unpacked.cern.ch/gitlab-registry.cern.ch/bendavid/cmswmassdocker/wmassdevrolling:v72 bash "$(realpath "$0")" inside "$2"
fi
base=/ceph/submit/data/user/d/david_w/WMassAnalysis
export OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 OMP_NUM_THREADS=8 TF_NUM_INTRAOP_THREADS=8 TF_NUM_INTEROP_THREADS=2
export PYTHONDONTWRITEBYTECODE=1 PYTHONUNBUFFERED=1
ulimit -c 0
for engine in jax tf; do (
    if [[ $engine == jax ]]; then
        cd /work/submit/david_w/rabbit-verus-jax
        export JAX_PLATFORMS=cuda JAX_USE_SIMPLIFIED_JAXPR_CONSTANTS=1 XLA_PYTHON_CLIENT_ALLOCATOR=platform XLA_FLAGS=--xla_gpu_autotune_level=0
    else
        cd /work/submit/david_w/WRemnants_wt/261216_lowMassVetoFits
        test "$(git -C rabbit rev-parse --short=8 HEAD)" = c4a2b2e8
    fi
    source setup.sh
    out=$base/261218_rabbitVerusJax/$2/$engine
    mkdir -p "$(dirname "$out")"
    mkdir "$out"
    python3 - "$base" "$out" > "$out/run.log" 2>&1 <<'PY'
import datetime, pathlib, shlex, subprocess, sys, time
base, out = sys.argv[1:]
log, = (pathlib.Path(base)/'261217_lowMassVetoBBFull/logs').glob('bbfull_2*.log')
cmd, = [shlex.split(line[2:]) for line in log.read_text().splitlines() if line.startswith('+ rabbit_fit.py ')]
cmd[cmd.index('-o')+1] = out
cmd.remove('--globalImpacts')
print(datetime.datetime.now(), log, shlex.join(cmd))
start = time.monotonic()
p = subprocess.run(['timeout','-k','30','55m',*cmd])
print('exit',p.returncode,'wall_seconds',round(time.monotonic()-start,3))
PY
    tail -4 "$out/run.log"
); done
