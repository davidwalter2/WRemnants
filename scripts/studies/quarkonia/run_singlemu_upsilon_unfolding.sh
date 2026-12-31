#!/usr/bin/env bash
# Run after the frozen single-muon skims have finished, on a compute node.
set -euo pipefail
if [[ -n "${SLURM_SUBMIT_DIR:-}" ]]; then
    cd "$SLURM_SUBMIT_DIR"
else
    cd "$(dirname "$0")/../../.."
fi
stage=${1:?Specify model, fit, project, plots, spectra, combined-spectra, redraw or publish}
work=${SINGLEMU_STUDY_DIR:-"$PWD/.upsilon_singlemu"}
fit="$work/fit"
spectra="$work/spectra"
src=scripts/studies/quarkonia
img=/cvmfs/unpacked.cern.ch/gitlab-registry.cern.ch/bendavid/cmswmassdocker/wmassdevrolling:latest
export APPTAINER_BIND=/tmp,/run,/home/submit,/work/submit,/scratch/submit,/ceph/submit,/cvmfs
export APPTAINERENV_PYTHONPATH="$PWD:$PWD/rabbit:$PWD/narf:$PWD/wums:/opt/lhapdf/lib/python3.13/site-packages"
export APPTAINERENV_OPENBLAS_NUM_THREADS=${SLURM_CPUS_PER_TASK:-4}
export APPTAINERENV_OMP_NUM_THREADS="$APPTAINERENV_OPENBLAS_NUM_THREADS"
export APPTAINERENV_MKL_NUM_THREADS="$APPTAINERENV_OPENBLAS_NUM_THREADS"
export APPTAINERENV_TF_NUM_INTRAOP_THREADS="$APPTAINERENV_OPENBLAS_NUM_THREADS"
export APPTAINERENV_TF_NUM_INTEROP_THREADS=1 APPTAINERENV_PYTHONDONTWRITEBYTECODE=1
container=(singularity exec "$img")
case "$stage" in
    model)
        for result in "$fit/upsilon_masked.hdf5" "$fit"/fitresults_*.hdf5; do
            if [[ -e "$result" ]]; then echo "Found previous fit product $result. Use a fresh study directory." >&2; exit 1; fi
        done
        "${container[@]}" python "$src/singlemu_unfolding_inputs.py" inventory --directory "$work"
        grid_args=()
        if [[ -n "${SINGLEMU_PT_GRID:-}" || -f "$work/pt_grid.json" ]]; then
            grid_args+=(--pt-grid "${SINGLEMU_PT_GRID:-$work/pt_grid.json}")
        fi
        "${container[@]}" python "$src/singlemu_upsilon_binning.py" "$work/inventory.json" "$work/grid.hdf5" --diagnostics "$work/grid_diagnostics" "${grid_args[@]}"
        "${container[@]}" python "$src/singlemu_upsilon_response.py" --inventory "$work/inventory.json" --grid "$work/grid.hdf5" --output "$work/modeled.hdf5"
        "${container[@]}" python "$src/assemble_singlemu_upsilon_input.py" "$work/inventory.json" "$work/grid.hdf5" "$work/modeled.hdf5" "$fit/barrel_response.hdf5"
        "${container[@]}" python "$src/setup_upsilon_masked_rabbit.py" build "$fit"
        ;;
    fit)
        accelerator=${2:-cpu}
        if [[ "$accelerator" == slurm ]]; then
            accelerator=${CUDA_VISIBLE_DEVICES:?Expected a Slurm-assigned GPU}
            if [[ "$accelerator" == *,* ]]; then echo "Expected a single GPU" >&2; exit 1; fi
            nvidia-smi --id="$accelerator" --query-gpu=name,utilization.gpu,memory.used,memory.total --format=csv
            nvidia-smi --query-compute-apps=gpu_uuid,pid,used_memory --format=csv
        fi
        export RABBIT_CPU_THREADS="$APPTAINERENV_OPENBLAS_NUM_THREADS"
        for target in asimov observed; do
            if [[ -e "$fit/fitresults_$target.hdf5" ]]; then
                check=()
                if [[ "$target" == observed ]]; then check=(--observed); fi
                "${container[@]}" python "$src/setup_upsilon_masked_rabbit.py" check "$fit" "${check[@]}"
            else
                bash "$src/fit_upsilon_observed.sh" "$fit" "$accelerator" 8 1e-5 "$target"
            fi
        done
        ;;
    project)
        mkdir -p "$spectra"
        "${container[@]}" bash "$src/project_upsilon_coefficients.sh" "${2:-$fit}" "$spectra"
        ;;
    spectra)
        # An archived fit and an independently pinned Rabbit checkout can be supplied for a redraw.
        "${container[@]}" python "$src/plot_upsilon_rabbit_spectra.py" "${2:-$spectra/fitresults_coefficients.hdf5}" -o "$spectra/plots" "${@:3}"
        ;;
    combined-spectra)
        mkdir -p "$spectra/plots"
        "${container[@]}" python "$src/export_combined_upsilon_shapes.py" "$work/observable_covariance.hdf5" "$spectra/fitresults_coefficients.hdf5"
        "${container[@]}" python "$src/plot_upsilon_rabbit_spectra.py" "$spectra/fitresults_coefficients.hdf5" -o "$spectra/plots" "${@:2}"
        "${container[@]}" python "$src/report_combined_upsilon_spectra.py" "$work"
        ;;
    plots|redraw)
        mkdir -p "$spectra/plots"
        if [[ "$stage" == plots ]]; then
            "${container[@]}" bash "$src/project_upsilon_coefficients.sh" "$fit" "$spectra"
        fi
        if [[ -n "${SINGLEMU_COMPARE_FIT:-}" ]]; then
            "${container[@]}" python "$src/compare_singlemu_lepton_caps.py" compare \
                --old "$SINGLEMU_COMPARE_FIT" --new "$spectra/observable_covariance.hdf5" --outdir "$spectra/plots"
        fi
        if [[ -f "$work/cut_study/lepton_pt_acceptance.csv" ]]; then
            "${container[@]}" python "$src/plot_singlemu_lepton_pt_acceptance.py" "$work/cut_study/lepton_pt_acceptance.csv" "$spectra/plots"
            mkdir -p "$spectra/plots/cut_study"
            cp "$work/cut_study/"{cut_comparison.html,lepton_pt_acceptance.csv,generator_precision.csv,unconditional_tail.csv} "$spectra/plots/cut_study/"
        fi
        "${container[@]}" python "$src/plot_upsilon_rabbit_spectra.py" "$spectra/fitresults_coefficients.hdf5" -o "$spectra/plots"
        "${container[@]}" python "$src/report_singlemu_upsilon_fit.py" "$fit" "$spectra"
        cp "$spectra/observable_covariance.hdf5" "$spectra/plots/"
        ;;
    publish)
        # The publishing job depends on the successful covariance checks and all 48 plots.
        [[ -s "$spectra/plots/singlemu_unfolding.html" && -s "$spectra/plots/observable_covariance.hdf5" ]]
        study_name=$(basename "$work")
        tag=${SINGLEMU_PUBLIC_TAG:-261206_${study_name#.}}
        archive=/ceph/submit/data/user/d/david_w/Unfolding
        public="/home/submit/david_w/public_html/CMS/Unfolding/$tag"
        mkdir -p "$archive/histmaker_results/$tag" "$archive/rabbit_results/$tag" "$public"
        rsync -a "$work/plan.json" "$work/inventory.json" "$work/grid.hdf5" "$work/modeled.hdf5" "$work/grid_diagnostics" "$archive/histmaker_results/$tag/"
        for item in pt_grid.json archive-closure.json selected-overlap-closure.json cut_study; do
            if [[ -e "$work/$item" ]]; then rsync -a "$work/$item" "$archive/histmaker_results/$tag/"; fi
        done
        rsync -a "$fit/" "$archive/rabbit_results/$tag/"
        rsync -a "$spectra/fitresults_coefficients.hdf5" "$spectra/observable_covariance.hdf5" "$archive/rabbit_results/$tag/"
        rsync -a "$spectra/plots/" "$public/"
        rsync -a "$work/grid_diagnostics/" "$public/binning/"
        ;;
    *) echo "Expected model, fit, project, plots, spectra, combined-spectra, redraw or publish" >&2; exit 1 ;;
esac
