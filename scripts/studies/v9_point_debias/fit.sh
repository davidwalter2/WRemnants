#!/bin/bash
# Run one or more case:guard pairs sequentially on a previously checked free GPU.
set -eo pipefail
O=/ceph/submit/data/user/d/david_w/WMassAnalysis/rabbit_results/261221_v9PointDebias
cd /work/submit/david_w/WRemnants_wt/261216_lowMassVetoFits
S=/work/submit/david_w/WRemnants/scripts/studies/v9_point_debias
if [[ $1 == inside ]];then
    shift
    source setup.sh >/dev/null
    export PYTHONUNBUFFERED=1 PYTHONDONTWRITEBYTECODE=1 OPENBLAS_NUM_THREADS=3 OMP_NUM_THREADS=5 MKL_NUM_THREADS=3 TF_NUM_INTRAOP_THREADS=5 TF_NUM_INTEROP_THREADS=2
    exec "$@"
fi
gpu=$1;shift
export APPTAINER_BIND=/tmp,/run,/home/submit,/work/submit,/ceph/submit,/scratch/submit,/cvmfs
img=/cvmfs/unpacked.cern.ch/gitlab-registry.cern.ch/bendavid/cmswmassdocker/wmassdevrolling:v72
export CUDA_VISIBLE_DEVICES=$gpu APPTAINERENV_CUDA_VISIBLE_DEVICES=$gpu
for task in "$@"; do
    caseid=${task%:*}; guard=${task#*:}
    src=$O/$caseid/input.hdf5
    out=$O/$caseid/$guard
    if [[ -s $out/summary.json || -s $out/failure.json ]]; then
        echo "Already audited $task"
        continue
    fi
    [[ -s $src ]] || { echo "missing $src"; exit 3; }
    nvidia-smi -i "$gpu" --query-gpu=memory.free,utilization.gpu --format=csv
    [[ -z $(nvidia-smi -i "$gpu" --query-compute-apps=pid --format=csv,noheader) ]] || exit 4
    if [[ -f $out/exit && $(cat "$out/exit") != 0 ]]; then
        mv "$out" "$out.attempt-$(date +%s)"
    fi
    mkdir "$out" || continue
    args=(--covMode observed --hvpBatch 128 --snapshotInterval 0.04 --minimizerMaxiter 150)
    if [[ $caseid != z_* ]]; then
        args+=(--paramModel SmoothExtendedABCDIsoMT Fake ch0)
        args+=(--precondition --preconditionParams "${FIT_SCOPE:-.*}" --preconditionBlocks none --preconditionTransform spectral)
    fi
    case ${guard%_check} in
        off) protect=(0 0 0);;
        min3) protect=(3 0 0);;
        min30) protect=(30 0 0);;
        standard) protect=(30 0.5 0.1);;
        bound) protect=(0 0.5 0.1);;
        ordinary) protect=();;
        *) exit 2;;
    esac
    if (( ${#protect[@]} ));then
        args+=(--mcStatDebias kfold --mcStatDebiasCov curvature --mcStatFoldMinKstat "${protect[0]}" --mcStatFoldBound "${protect[1]}" --mcStatFoldMaxDeviation "${protect[2]}")
    fi
    cmd=(rabbit_fit.py "$src" -o "$out" -t 0 --unblind -v 4 --doImpacts --globalImpacts "${args[@]}")
    log=$out/run.log
    { date; hostname; git rev-parse HEAD; git -C rabbit rev-parse HEAD; echo "${cmd[@]}"; } >"$log"
    echo "$(date) $task $gpu"
    rc=0
    timeout -k 120s 40m singularity exec --nv "$img" bash "$S/fit.sh" inside "${cmd[@]}" >>"$log" 2>&1 || rc=$?
    echo "$rc" >"$out/exit"
    echo "$(date) $task $rc"
    if (( rc != 0 )) && [[ -n ${SLURM_JOB_ID:-} ]]; then exit "$rc"; fi
done
