#!/usr/bin/env bash
# Each array task handles one stripe of the frozen shard list. With 32 tasks
# the first six process all Υ states, both DY slices, and data immediately.
set -euo pipefail
: "${SLURM_SUBMIT_DIR:?Submit from the WRemnants repository}"
cd "$SLURM_SUBMIT_DIR"
work=${1:?Specify the prepared skim directory}
export APPTAINER_BIND=/tmp,/run,/home/submit,/work/submit,/scratch/submit,/ceph/submit,/cvmfs
export APPTAINERENV_OPENBLAS_NUM_THREADS=1 APPTAINERENV_MKL_NUM_THREADS=1 APPTAINERENV_OMP_NUM_THREADS=1
export APPTAINERENV_TF_NUM_INTEROP_THREADS=1 APPTAINERENV_TF_NUM_INTRAOP_THREADS=1
export APPTAINERENV_PYTHONDONTWRITEBYTECODE=1 APPTAINERENV_CUDA_VISIBLE_DEVICES=""
export APPTAINERENV_PYTHONPATH="$PWD:$PWD/narf:$PWD/rabbit:$PWD/wums:/opt/lhapdf/lib/python3.13/site-packages"
img=/cvmfs/unpacked.cern.ch/gitlab-registry.cern.ch/bendavid/cmswmassdocker/wmassdevrolling:latest
if [[ "${2:-}" == validate ]]; then
    py=(singularity exec "$img" python scripts/studies/quarkonia/singlemu_unfolding_inputs.py)
    "${py[@]}" inventory --directory "$work"
    "${py[@]}" closure --directory "$work" --compare-skim-dir "${3:?Specify the previous skim directory}"
    exit 0
fi
index=${SLURM_ARRAY_TASK_ID:?}
stride=${SLURM_ARRAY_TASK_COUNT:?}
mode=${2:-all}
case "$mode" in all|pilot|signal|continuum|data|other|mc) ;; *) echo "Unknown skim group $mode" >&2; exit 1;; esac
mapfile -t jobs < <(python3 - "$work/plan.json" "$mode" "$index" "$stride" <<'PY'
import json
import sys
from pathlib import Path

plan, mode, index, stride = sys.argv[1:]
selected = []
for i, path in enumerate(json.loads(Path(plan).read_text())["jobs"]):
    proc = json.loads(Path(path).read_text())["process"]
    is_signal = proc in ("Y1S", "Y2S", "Y3S")
    if (mode == "all" or mode == "pilot" and i < int(stride)
            or mode == "signal" and is_signal or mode == "continuum" and proc == "DY"
            or mode == "data" and proc == "data"
            or mode == "other" and proc not in ("data", "DY") and not is_signal
            or mode == "mc" and proc != "data"):
        selected.append(i)
for i in selected[int(index)::int(stride)]:
    print(i)
PY
)
if (( ${#jobs[@]} == 0 )); then exit 0; fi
exec nice -n 10 singularity exec "$img" bash -c 'source setup.sh >/dev/null; exec python scripts/studies/quarkonia/singlemu_unfolding_inputs.py run "$@"' _ \
    --directory "$work" --threads "$SLURM_CPUS_PER_TASK" --jobs "${jobs[@]}"
