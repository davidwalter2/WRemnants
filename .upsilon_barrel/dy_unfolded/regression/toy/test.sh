#!/bin/bash
set -euo pipefail
cd /work/submit/david_w/WRemnants
D=.upsilon_barrel/dy_unfolded/regression/toy
export APPTAINER_BIND=/tmp,/run,/home/submit,/work/submit,/scratch/submit,/ceph/submit,/cvmfs
export APPTAINERENV_OPENBLAS_NUM_THREADS=2 APPTAINERENV_OMP_NUM_THREADS=2 APPTAINERENV_MKL_NUM_THREADS=2 APPTAINERENV_TF_NUM_INTEROP_THREADS=1 APPTAINERENV_TF_NUM_INTRAOP_THREADS=2 APPTAINERENV_PYTHONDONTWRITEBYTECODE=1 APPTAINERENV_PYTHONPATH="$PWD:$PWD/rabbit:$PWD/wums:$PWD/narf"
run(){ nice -n 15 singularity exec /cvmfs/unpacked.cern.ch/gitlab-registry.cern.ch/bendavid/cmswmassdocker/wmassdevrolling:latest "$@"; }
for mode in asimov observed; do
 args=(); check=()
 if [[ $mode = asimov ]]; then args=(--pseudoData nominalAsimov injectedAsimov); else check=(--observed); fi
 run python -u rabbit/bin/rabbit_fit.py "$D/upsilon_masked.hdf5" -o "$D" -t 0 --postfix "$mode" --unblind --precondition --preconditionBlocks none --minimizerMethod trust-exact --covMode fisher --hvpBatch 2 --minimizerGtol 1e-6 --saveHists --noChi2 --computeHistErrors --computeHistCov "${args[@]}" --compositeMapping -m Select Y1S_masked -m Select Y2S_masked -m Select Y3S_masked -m Select DY_masked
 run python -u scripts/studies/quarkonia/setup_upsilon_masked_rabbit.py check "$D" "${check[@]}"
done
run bash scripts/studies/quarkonia/project_upsilon_coefficients.sh "$D" "$D/spectra"
