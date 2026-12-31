#!/bin/bash
set -eo pipefail
W=/work/submit/david_w/WRemnants
D=/ceph/submit/data/user/d/david_w/RecoilCalibration/261218_verus
R=$W/../RecoilCalibration
J=$W/.recoil-verus-jax
B=highPU_DeepMETPVRobust
cd "$D"
export PYTHONDONTWRITEBYTECODE=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 OMP_NUM_THREADS=1 TF_NUM_INTEROP_THREADS=2 TF_NUM_INTRAOP_THREADS=8 JAX_PLATFORMS=cpu
export PYTHONPATH=$W/narf:$W/wums:$W:$R/python:$R
kind=$1
shift
mkdir -p "$kind"
ln -sfn "$R/data/$B/input_mumu.pkl" "$kind/input_mumu.pkl"
case $kind in
legacy)
  ln -sf "$R/data/$B/"*postfit.pkl legacy/
  git -C "$R" show 379d765:python/exportModel.py | sed "s/narf\\./wums./g" > legacy/exportModel.py
  echo "import exportModel; dataDir = \"legacy\"" > legacy/main.py
  git -C "$R" show 379d765:calibration/$B.py | sed -n "/^def export():/,/^    quit()/p" >> legacy/main.py
  echo "export()" >> legacy/main.py
  cmd=(python3 -u legacy/main.py);;
tf*)
  # ab054a3 only. Omit ROOT diagnostics from the timing.
  sed '275,302d;473d;477,536d' "$R/python/quantileFitter.py" > "$kind/quantileFitter.py"
  sed '/rqf.plot_refit_quantiles/d;/rqf.qparms_postfit/d' "$R/calibration/$B.py" > "$kind/driver.py"
  cmd=(python3 -u "$kind/driver.py" --dataDir "$D/$kind" --plotDir "$D/$kind/tmp" --steps "$@");;
jax*)
  case $kind in
    jaxold|jaxwide|jaxnew|jaxstrict)
      [[ $* == export ]] || exit 2
      data=$R/data/$B
      if [[ $kind == jaxwide ]]; then data=${data}_v4_dilepton_wide; fi
      ln -sf "$data/"*postfit.pkl "$kind/"
      if [[ $kind == jaxnew ]]; then ln -sf "$D/jax/"z_*postfit.pkl "$kind/"; fi;;
  esac
  export PYTHONPATH=$J
  cmd=(python3 -u "$J/calibration/$B.py" --data-dir "$D/$kind" --no-plots --steps "$@")
  if [[ $kind == jaxstrict ]]; then cmd+=(--strict-extrapolation); fi;;
*) exec python3 -u "$W/scripts/studies/recoil_benchmark/$kind.py" "$@";;
esac
/usr/bin/time -v -o "$kind/$1.time" "${cmd[@]}" > "$kind/$1.log" 2>&1
