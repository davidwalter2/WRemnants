#!/bin/bash
# bash replay_sr.sh GPU jax|tf RUN_NAME 0 1 4 5
set -eo pipefail
if [[ $1 != inside ]]; then
    export CUDA_VISIBLE_DEVICES=$1
    export APPTAINER_BIND=/tmp,/run,/home/submit,/work/submit,/ceph/submit,/cvmfs
    shift
    exec singularity exec --nv /cvmfs/unpacked.cern.ch/gitlab-registry.cern.ch/bendavid/cmswmassdocker/wmassdevrolling:v72 bash "$(realpath "$0")" inside "$@"
fi
shift
base=/ceph/submit/data/user/d/david_w/WMassAnalysis
out=$base/261218_rabbitVerusJax/sr/$2/$1
case "$1" in
    jax)
        cd /work/submit/david_w/rabbit-verus-jax
        test "$(git rev-parse HEAD)" = d3542da8933b90e666c404fa5c55a02267a66ce2
        export JAX_PLATFORMS=cuda
        ;;
    tf)
        cd /work/submit/david_w/WRemnants_wt/261216_lowMassVetoFits
        test "$(git -C rabbit rev-parse --short=8 HEAD)" = c4a2b2e8
        ;;
    *) exit 2 ;;
esac
shift 2
source setup.sh
export PYTHONDONTWRITEBYTECODE=1 PYTHONUNBUFFERED=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 OMP_NUM_THREADS=8 TF_NUM_INTRAOP_THREADS=8 TF_NUM_INTEROP_THREADS=2
ulimit -c 0
mkdir -p "$out"
for i in "$@"; do
    [[ $i =~ ^[0145]$ ]]
    mkdir "$out/$i"
    python3 - "$base" "$out/$i" "$i" > "$out/$i/run.log" 2>&1 <<'PY'
import datetime, os, pathlib, shlex, subprocess, sys, time
base, out, i = sys.argv[1:]
log = pathlib.Path(base)/'261216_lowMassVetoFits/logs'/f'fit_{i}.log'
cmd, = [shlex.split(line[2:]) for line in log.read_text().splitlines() if line.startswith('+ rabbit_fit.py ')]
assert '_sr_' in cmd[1]
cmd[cmd.index('-o')+1] = out
print(datetime.datetime.now(), os.uname().nodename, os.getcwd(), log)
print({k:v for k,v in os.environ.items() if k.startswith(('XLA_', 'JAX_', 'CUDA_VISIBLE_DEVICES'))})
print(shlex.join(cmd))
buffered = pathlib.Path(out).parents[1].name in ('buffered', 'simplified')
options = dict(stdout=subprocess.PIPE, stderr=subprocess.STDOUT) if buffered else {}
start = time.monotonic()
p = subprocess.run(['timeout','-k','30','30m',*cmd], **options)
if buffered:
    sys.stdout.buffer.write(p.stdout)
print('exit',p.returncode,'wall_seconds',round(time.monotonic()-start,3))
PY
    echo "$i $(tail -1 "$out/$i/run.log")"
    grep -q '^exit 0 ' "$out/$i/run.log" || failed=1
done
exit "${failed:-0}"
