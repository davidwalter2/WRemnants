#!/bin/bash
# Run on a checked idle V100. Usage: bash replay_jax.sh GPU RUN_NAME bbfull_7 ...
set -eo pipefail
script=$(realpath "$0")
cd /work/submit/david_w/rabbit-verus-jax
test "$(git rev-parse HEAD)" = d3542da8933b90e666c404fa5c55a02267a66ce2
base=/ceph/submit/data/user/d/david_w/WMassAnalysis
if [[ $1 != inside ]]; then
    export APPTAINER_BIND=/tmp,/run,/home/submit,/work/submit,/ceph/submit,/cvmfs
    export CUDA_VISIBLE_DEVICES=$1
    shift
    exec singularity exec --nv /cvmfs/unpacked.cern.ch/gitlab-registry.cern.ch/bendavid/cmswmassdocker/wmassdevrolling:v72 bash "$script" inside "$@"
fi
shift
source setup.sh
export PYTHONDONTWRITEBYTECODE=1 PYTHONUNBUFFERED=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 OMP_NUM_THREADS=8 JAX_PLATFORMS=cuda
out=$base/261218_rabbitVerusJax/$1
shift
mkdir -p "$out"
uname -n
git rev-parse HEAD
python3 -c 'import jax;print(jax.__version__,jax.devices())'
ulimit -c 0
for key in "$@"; do
    mkdir "$out/$key"
    python3 - "$base" "$out" "$key" > "$out/$key/run.log" 2>&1 <<'PY'
import sys, pathlib, shlex, subprocess, time, datetime
base,out,key=sys.argv[1:]
log, = (pathlib.Path(base)/'261217_lowMassVetoBBFull/logs').glob(key+'*.log')
cmd, = [shlex.split(line[2:]) for line in log.read_text().splitlines() if line.startswith('+ rabbit_fit.py ')]
cmd[cmd.index('-o')+1]=out+'/'+key
print(datetime.datetime.now(),log,shlex.join(cmd))
start=time.monotonic()
result=subprocess.run(['timeout','-k','30','55m',*cmd])
print('exit',result.returncode,'wall_seconds',round(time.monotonic()-start,3))
PY
    tail -4 "$out/$key/run.log"
    grep -q '^exit 0 ' "$out/$key/run.log" || failed=1
done
exit "${failed:-0}"
