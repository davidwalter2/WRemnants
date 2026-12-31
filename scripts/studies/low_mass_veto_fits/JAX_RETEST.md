# Repeating the December 29 Rabbit JAX checks

The application test uses the clean upstream checkout at
`/work/submit/david_w/rabbit-verus-jax`, commit `5a608a4844d11e121f1aca563cd55f6664141676`.
The December 21 reference and input preparation are described in [WZ_BENCHMARK.md](WZ_BENCHMARK.md).
The launcher accepts `jax229` for this revision. It calls upstream `rabbit_fit.py` with
the original three `AxisExpPolyModel` specifications. The W/Z jobs put WUMS on the Python
path to load the original TensorFlow fit from the analysis. W-only and signal-region jobs
on SubMIT use the standalone HDF5 writer. No Rust build or local JAX plugin is needed.

## V100

Run from this directory on a checked, idle GPU. Set `GPU` to the available index. Give
the folded W/Z job headroom above its measured 89 GiB of host RAM. The example runs
the cases sequentially. Each output directory must be new. The launcher assigns an
independent compilation cache to each label. The two W/Z starting points are identical.

```bash
analysis=/ceph/submit/data/user/d/david_w/WMassAnalysis
out=$analysis/261229_rabbitVerusJax
inputs=$analysis/261216_lowMassVetoFits/inputs
wz=$analysis/261221_rabbitVerusJax/wz8/cards
mkdir -p "$out"
for suffix in '' _repeat; do
    bash wz_run.sh "$GPU" jax229 "jax_abcd_v100$suffix" "$inputs/WMass_eta_pt_charge_relIso_mt_post_abcd_debiased/WMass.hdf5" abcd
    bash wz_run.sh "$GPU" jax229 "jax_plain_v100$suffix" "$wz/ordinary.hdf5" plain
    bash wz_run.sh "$GPU" jax229 "jax_fold_v100$suffix" "$wz/Combination_ZMassDileptonWMass/Combination.hdf5" fold
done
for k in 0 1 4 5; do
    veto=pre
    if (( k >= 4 )); then veto=post; fi
    mc=inflated
    if (( k % 2 )); then mc=debiased; fi
    bash wz_run.sh "$GPU" jax229 "jax_sr${k}_v100" "$inputs/WMass_eta_pt_charge_${veto}_sr_${mc}/WMass.hdf5" sr 256
done
```

The reported fit time covers the CLI process from launch to exit. GPU allocation
is sampled for that PID only. `wz_monitor.py` records host peak RSS, exit code,
elapsed time and raw GPU observations. The final EDM and parameter variances
are read from each fit output.

## Checks

Use the WMass v72 image and a CPU allocation. The first check compares the native
model against TensorFlow evaluated at the same parameter values on the original binning.
`wz_poly` supplies just the three argument lists for this test.

```bash
cd /work/submit/david_w/WRemnants
source setup.sh
scripts=$PWD/scripts/studies/low_mass_veto_fits
jax=/work/submit/david_w/rabbit-verus-jax
export PYTHONPATH="$PYTHONPATH:$jax" PYTHONDONTWRITEBYTECODE=1
export JAX_PLATFORMS=cpu CUDA_VISIBLE_DEVICES="" VERIFIED_HEP_DISABLE_XLA_CACHE=1
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 TF_NUM_INTRAOP_THREADS=1 TF_NUM_INTEROP_THREADS=1
python3 "$scripts/wz_adapter/check_wz_poly.py" --native --card "$wz/ordinary.hdf5"
cd "$jax"
source setup.sh
python3 -m pytest -p no:cacheprovider -q tests/test_gpu_trust_exact.py tests/test_wz_direct_pm_hessian.py
```

For the fit comparison use a separate shell with the TensorFlow reader from
`WRemnants_wt/261216_lowMassVetoFits/setup.sh` and run `python3 -B jax_retest_report.py`
from the study directory. The script matches each parameter by name, checks the GPU trace
and writes the results, command logs and CSV under `$out/report`. The text in
`$out/notes.txt` supplies the report introduction. No central W mass is printed.
