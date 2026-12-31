#!/bin/bash
set -eo pipefail
W=/work/submit/david_w/WRemnants
cd /ceph/submit/data/user/d/david_w/RecoilCalibration/261218_verus
mkdir -p jaxwidestrict
ln -sf "$W"/../RecoilCalibration/data/highPU_DeepMETPVRobust_v4_dilepton_wide/*postfit.pkl jaxwidestrict/
bash "$W/scripts/studies/recoil_benchmark/run.sh" jaxwidestrict export --strict-extrapolation
bash "$W/scripts/studies/recoil_benchmark/run.sh" check jaxwidestrict
