#!/bin/bash
# Recompute observed covariance at the TensorFlow SR minima, without refitting.
set -eo pipefail
if [[ $1 != inside ]]; then
    export CUDA_VISIBLE_DEVICES=$1
    export APPTAINER_BIND=/tmp,/run,/home/submit,/work/submit,/ceph/submit,/cvmfs
    shift
    exec singularity exec --nv /cvmfs/unpacked.cern.ch/gitlab-registry.cern.ch/bendavid/cmswmassdocker/wmassdevrolling:v72 bash "$(realpath "$0")" inside "$@"
fi
shift
cd /work/submit/david_w/WRemnants_wt/261216_lowMassVetoFits
test "$(git -C rabbit rev-parse --short=8 HEAD)" = c4a2b2e8
source setup.sh
export PYTHONDONTWRITEBYTECODE=1 PYTHONUNBUFFERED=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 OMP_NUM_THREADS=8 TF_NUM_INTRAOP_THREADS=8 TF_NUM_INTEROP_THREADS=2
base=/ceph/submit/data/user/d/david_w/WMassAnalysis/261218_rabbitVerusJax/sr
mkdir -p "$base/observed"
for i in "$@"; do
    [[ $i =~ ^[0145]$ ]]
    out=$base/observed/$i
    mkdir "$out"
    python3 - "$base/stock/tf/$i" "$out" > "$out/run.log" 2>&1 <<'PY'
import pathlib, shlex, subprocess, sys
src, out = map(pathlib.Path, sys.argv[1:])
cmd, = [shlex.split(l) for l in (src/'run.log').read_text().splitlines() if l.startswith('rabbit_fit.py ')]
cmd[cmd.index('-o')+1] = str(out)
cmd[cmd.index('--covMode')+1] = 'observed'
cmd.remove('--globalImpacts')
cmd.extend(['--externalPostfit',str(src/'fitresults_snapshot.hdf5'),'--noFit'])
print(shlex.join(cmd))
subprocess.run(cmd,check=True)
PY
    tail -2 "$out/run.log"
done
