#!/bin/bash
# From WRemnants, sbatch scripts/studies/quarkonia/run_upsilon_lo.sh [predict|plot|both|test]
#SBATCH --partition=submit
#SBATCH --cpus-per-task=2
#SBATCH --mem=6G
#SBATCH --time=00:12:00
#SBATCH --output=.upsilon_combined_spectra/lo_%j.log
set -euo pipefail
q=scripts/studies/quarkonia
base=.upsilon_combined_spectra
out=$base/lo_261218
img=/cvmfs/unpacked.cern.ch/gitlab-registry.cern.ch/bendavid/cmswmassdocker/wmassdevrolling:latest
export APPTAINER_BIND=/tmp,/run,/work/submit,/home/submit,/cvmfs,/ceph/submit,/scratch/submit
export APPTAINERENV_PYTHONPATH="$PWD:$PWD/rabbit:$PWD/wums:$PWD/narf:/opt/lhapdf/lib/python3.13/site-packages"
export APPTAINERENV_LHAPDF_DATA_PATH=/cvmfs/sft.cern.ch/lcg/external/lhapdfsets/current
export APPTAINERENV_PYTHONDONTWRITEBYTECODE=1 APPTAINERENV_OPENBLAS_NUM_THREADS=1 APPTAINERENV_OMP_NUM_THREADS=1
export APPTAINERENV_TF_NUM_INTRAOP_THREADS=1 APPTAINERENV_TF_NUM_INTEROP_THREADS=1
export APPTAINERENV_MPLCONFIGDIR=/tmp/ups_lo_${SLURM_JOB_ID} APPTAINERENV_CUDA_VISIBLE_DEVICES=""
case ${1:-both} in
    test) exec singularity exec "$img" python3 -m pytest -q -p no:cacheprovider \
              scripts/tests/test_upsilon_lo.py rabbit/tests/test_plot_unfolded_comparison.py ;;
    predict|plot|both) ;;
    *) exit 2 ;;
esac
if [[ ${1:-both} != plot ]]; then
    singularity exec "$img" python3 -u "$q/predict_upsilon_lo.py" "$out"
fi
if [[ ${1:-both} != predict ]]; then
    singularity exec "$img" python3 -u "$q/plot_upsilon_rabbit_spectra.py" \
        "$base/muonia/spectra/fitresults_coefficients.hdf5" --predictions "$out" -o "$out/plots"
    singularity exec "$img" python3 -u "$q/report_upsilon_lo.py"
fi
