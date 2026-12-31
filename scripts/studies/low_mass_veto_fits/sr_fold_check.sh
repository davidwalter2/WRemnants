#!/bin/bash
# Test only the missing shared logk argument on an isolated source copy.
set -eo pipefail
if [[ $1 != inside ]]; then
    export CUDA_VISIBLE_DEVICES=$1
    export APPTAINER_BIND=/tmp,/run,/home/submit,/work/submit,/ceph/submit,/cvmfs
    exec singularity exec --nv /cvmfs/unpacked.cern.ch/gitlab-registry.cern.ch/bendavid/cmswmassdocker/wmassdevrolling:v72 bash "$(realpath "$0")" inside "$2" "${3:-5}"
fi
cd /work/submit/david_w/rabbit-verus-jax
test "$(git rev-parse HEAD)" = d3542da8933b90e666c404fa5c55a02267a66ce2
export JAX_PLATFORMS=cuda JAX_USE_SIMPLIFIED_JAXPR_CONSTANTS=1
export PYTHONDONTWRITEBYTECODE=1 PYTHONUNBUFFERED=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 OMP_NUM_THREADS=8 TF_NUM_INTRAOP_THREADS=8 TF_NUM_INTEROP_THREADS=2
out=/ceph/submit/data/user/d/david_w/WMassAnalysis/261218_rabbitVerusJax/sr/$2
mkdir "$out"
ulimit -c 0
python3 - "$out" "$3" <<'PY'
import pathlib, shlex, shutil, subprocess, sys, tempfile, time, os
out = pathlib.Path(sys.argv[1])
src = out.parent/"stock/jax"/sys.argv[2]/"run.log"
cmd, = [shlex.split(l) for l in src.read_text().splitlines() if l.startswith('rabbit_fit.py ')]
cmd[cmd.index('-o')+1] = str(out)
with tempfile.TemporaryDirectory() as tmp:
    for name in ('rabbit','rabbit_jax','bin'):
        shutil.copytree(name, pathlib.Path(tmp)/name)
    f = pathlib.Path(tmp)/'rabbit_jax/fitter.py'
    text = f.read_text()
    assert text.count('logk=None,') == 1
    f.write_text(text.replace('logk=None,','logk=np.asarray(indata.logk)[: self.nbins],'))
    if out.name.startswith("variance_"):
        needle = "                logk_folds=lk_f,"
        assert f.read_text().count(needle) == 1
        f.write_text(f.read_text().replace(needle, needle + """
                dref=jnp.sum(self._norm_dense_j[: self.nbins], axis=-1),
                vref=jnp.sum(self._norm_dense_j[: self.nbins], axis=-1) + jnp.sum(self.indata.sumw2[: self.nbins], axis=-1),"""))
    (out/'changes.diff').write_text(subprocess.run(['diff','-u','rabbit_jax/fitter.py',f],capture_output=True,text=True).stdout)
    cmd[0] = str(pathlib.Path(tmp)/'bin/rabbit_fit.py')
    with (out/'run.log').open('w') as stream:
        print('JAX_USE_SIMPLIFIED_JAXPR_CONSTANTS=1, logk=np.asarray(indata.logk)[: self.nbins]',file=stream)
        print(shlex.join(cmd),file=stream,flush=True)
        start = time.monotonic()
        p = subprocess.run(['timeout','30m',*cmd],cwd=tmp,env=dict(os.environ,PYTHONPATH=tmp),stdout=subprocess.PIPE,stderr=subprocess.STDOUT)
        stream.buffer.write(p.stdout)
        print('exit',p.returncode,'wall_seconds',round(time.monotonic()-start,3),file=stream)
        sys.exit(p.returncode)
PY
