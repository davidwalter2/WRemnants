#!/usr/bin/env bash
set -euo pipefail
cd /work/submit/david_w/WRemnants
src=.upsilon_barrel/refined_photon
out=.upsilon_barrel/refined_full
q=scripts/studies/quarkonia
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 MKL_NUM_THREADS=1
export PYTHONDONTWRITEBYTECODE=1 PYTHONPATH=.:wums
python=/home/submit/david_w/.claude/skills/cms-plots/.venv/bin/python
samples=(GGToLLMass5to50 QGToDYQTo2L QGToWQToLNu GGToMuMuMass5to50 QGToDYQTo2Mu QGToWQToMuNu)
for sample in "${samples[@]}"; do
    test -s "$src/${sample}_normalization.json"
    "$python" "$q/build_upsilon_barrel.py" fill "$src" "$out" --refined --photon-complements --sample "$sample"
done
"$python" "$q/build_upsilon_barrel.py" combine "$src" "$out" --refined --photon-complements \
    --baseline-response .upsilon_barrel/highpt_125/barrel_response.hdf5
export APPTAINER_BIND=/tmp,/run,/home/submit,/work/submit,/scratch/submit,/ceph/submit,/cvmfs
export APPTAINERENV_PYTHONPATH="$PWD/rabbit:$PWD/wums:$PWD/narf:$PWD"
export APPTAINERENV_CUDA_VISIBLE_DEVICES='' APPTAINERENV_PYTHONDONTWRITEBYTECODE=1
export APPTAINERENV_OPENBLAS_NUM_THREADS=1 APPTAINERENV_OMP_NUM_THREADS=1 APPTAINERENV_MKL_NUM_THREADS=1
export APPTAINERENV_TF_NUM_INTRAOP_THREADS=2 APPTAINERENV_TF_NUM_INTEROP_THREADS=1
image=/cvmfs/unpacked.cern.ch/gitlab-registry.cern.ch/bendavid/cmswmassdocker/wmassdevrolling:latest
exec singularity exec "$image" python -u "$q/setup_upsilon_masked_rabbit.py" build "$out"
