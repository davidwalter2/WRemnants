#!/bin/bash
set -eo pipefail
W=/work/submit/david_w/WRemnants
cd /ceph/submit/data/user/d/david_w/RecoilCalibration/261218_verus
run() { bash "$W/scripts/studies/recoil_benchmark/run.sh" "$@"; }
for k in tf jaxlinear jax; do
  dir=${k}new
  mkdir -p "$dir"
  ln -sf "$W"/../RecoilCalibration/data/highPU_DeepMETPVRobust/data*postfit.pkl "$dir/"
  ln -sf "$PWD/$k/"z_*postfit.pkl "$dir/"
  if [[ $k == jax ]]; then
    run jaxnew export
  else
    PYTHONPATH=$W/.recoil-verus-jax python3 "$W/.recoil-verus-jax/calibration/highPU_DeepMETPVRobust.py" --data-dir "$dir" --steps export --strict-extrapolation --no-plots
  fi
done
run fits jax
run fits jaxlinear
run check jaxnew jaxlinearnew
