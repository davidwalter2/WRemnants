# NanoAOD v15 response study, 18 December 2026

Run from the WRemnants root on SubMIT. The published PR revision is
1d4dd41fe604349ad659ca2c6e85f5fa81088ccc. The first pass used the header at
that revision. The native legacy evaluator came later in 2c186c8d.
The study imports the low-rank builder from the adjacent ZMass workspace
using the container and paths in env.sh. Use a fresh O directory in env.sh
for a different input set. The extractor reuses existing shards.

Example Slurm submission with CPU and memory limits

```bash
S=scripts/studies/qspline_v15
D=/ceph/submit/data/user/d/david_w/ZMass/qspline_261218
mkdir -p "$D/ideal"
common=(-p tier3 -t 01:30:00 --parsable -o "$D/%j.log")
extract=$(sbatch "${common[@]}" -c 3 --mem=4G --array=0-7 --wrap="bash $S/env.sh python3 $S/extract.py")
fit=$(sbatch "${common[@]}" -c 1 --mem=3500M --dependency=afterok:$extract --array=0-6 --wrap="bash $S/env.sh python3 -u $S/fit.py")
sbatch "${common[@]}" -c 1 --mem=3950M --dependency=afterok:$fit --wrap="bash $S/env.sh python3 $S/compare.py"
sbatch "${common[@]}" -c 1 --mem=3200M --dependency=afterok:$fit --wrap="bash $S/env.sh python3 $S/refine.py"
sbatch "${common[@]}" -c 2 --mem=4800M --dependency=afterok:$fit --wrap="bash $S/env.sh bash $S/load.sh"
sbatch "${common[@]}" -c 2 --mem=4800M --dependency=afterok:$extract --wrap="bash $S/env.sh bash $S/bench.sh"
sbatch "${common[@]}" -c 1 --mem=2G --wrap="bash $S/env.sh python3 $S/check.py wremnants-data/data/calibration/muon_response_quantile_splines.npz"
```

After verifying outputs, refresh timing numbers and provenance in report.py
for a new run, then run `bash scripts/studies/qspline_v15/env.sh python3 scripts/studies/qspline_v15/report.py`.
The report includes the matching, fitting and validation definitions.
Input manifests are the six text files under ideal. Shard arrays store
generated pT, generated η, charge, pixel indicator and response in that order.
The independent test split uses file indices divisible by five. Held-out
counts in *.test.npy are indexed by pT interval, pixel class and response
interval delimited by Gaussian levels −2, −1, 0, 1 and 2.

Load a model with
`wremnants.production.muon_calibration.make_quantile_spline_response_helper(filename)`.
Use the charge and the fitted and generated kinematics of the same species.
These are MC response models. Applying the W/Z calibration, pixel fraction
corrections or nuisance parameter values to hadrons would require separate
validation. The study makes no changes to production defaults.

## Extended response and tail study

The production header now includes the optimized inversion and C3 join.
The corresponding SciPy implementation in the adjacent ZMass checkout
already has reference_c3.patch applied. On an original checkout matching
inputs.sha256, apply that patch once with `patch -d ../ZMass/calibration_studies/resolution -p1 < scripts/studies/qspline_v15/reference_c3.patch`.
Use inputs_extended.sha256 to check the revised reference, header, manifests
and distributed model files. The original report.py records the first study.

After the first extraction and fit, continue with the same shell variables.
The high-pT extension preserves the original file split for overlapping inputs.

```bash
extra=$(sbatch "${common[@]}" -c 2 --mem=4G --array=0-11 --wrap="bash $S/env.sh python3 $S/extra.py")
extfit=$(sbatch "${common[@]}" -c 2 --mem=5200M --dependency=afterok:$extra --array=0-4 --wrap="bash $S/env.sh python3 -u $S/fit.py --extend")
sparse=$(sbatch "${common[@]}" -c 1 --mem=4G --dependency=afterok:$extfit --wrap="bash $S/env.sh python3 $S/sparse.py")
for part in 0 1; do
  sbatch "${common[@]}" -c 1 --mem=6G --dependency=afterok:$extra --wrap="bash $S/env.sh python3 $S/origin.py $part"
done
sbatch "${common[@]}" -c 1 --mem=3G --dependency=afterok:$extra --wrap="bash $S/env.sh python3 $S/guns.py"
sbatch "${common[@]}" -c 1 --mem=4G --dependency=afterok:$extra --wrap="bash $S/env.sh python3 $S/ranges.py"
for test in "env SPARSE=1 bash $S/load.sh" "env EXTENDED=1 bash $S/load.sh" "bash $S/join.sh"; do
  sbatch "${common[@]}" -c 2 --mem=5G --dependency=afterok:$sparse --wrap="bash $S/env.sh $test"
done
```

Once these jobs succeed, use the shared plotting environment and check the
dated observations and timing numbers in followup.py before republication.

```bash
sbatch "${common[@]}" -c 1 --mem=3G --wrap="env OPENBLAS_NUM_THREADS=1 MPLBACKEND=Agg PYTHONDONTWRITEBYTECODE=1 $HOME/.claude/skills/cms-plots/.venv/bin/python $S/plots.py --only all"
# After the figures are written
bash "$S/env.sh" python3 "$S/followup.py"
```

The final models under ideal/extension are muon200, K150, Pi150, Kquality and
Piquality (.npz). Use muon200 in preference to the intermediate combined200,
which has a biased pixel-less width. The pixel-hit parameters are identical.
The pixel-less group has only two held-out tracks at 190–200 GeV. Treat the
frozen high-pT shape as an extrapolation. Gun quality models require the
selection in fit.quality on reconstructed tracks. Histograms and held-out
coverage are conditional on the selection and measured pixel class.
The revised Python reference is required even for older coefficient files
when comparing against the new C++ evaluator.

## Single-component comparison

Use the same Slurm variables after the extended fit and sparse refit.
The isolated worktree used for PR tests is configured in prtest.sh.
It mounts the pinned dependencies from the corresponding SubMIT checkout
and loads only the PR code. Adjust these paths if moving the worktree.

```bash
pooled=$(sbatch "${common[@]}" -c 1 --mem=5300M --wrap="bash $S/env.sh python3 -u $S/inclusive.py")
sbatch "${common[@]}" -c 1 --mem=3600M --wrap="bash $S/env.sh python3 -u $S/pixel_rates.py"
sbatch "${common[@]}" -c 2 --mem=5G --dependency=afterok:$pooled --wrap="bash $S/prtest.sh python3 -u $PWD/$S/pixel_test.py"
sbatch "${common[@]}" -c 2 --mem=5G --wrap="bash $S/prtest.sh python3 -u $PWD/$S/pr_smoke.py"
# After checking the logs
bash "$S/env.sh" python3 "$S/pixel_report.py"
```

The trial inclusive200.npz duplicates one shape in both class slots to fit
the existing file layout. Load it with pix_only=True to avoid evaluating
the same response twice. Do not use its placeholder fraction for pixel
corrections. The first validation used combined200_inclusive.test.npy,
now named inclusive200.test.npy. pixel_test.py evaluates each unconditional
CDF directly with the production code on every held-out track, without
using pixel status in the prediction. The original timing benchmark needs
the development checkout containing the pre-removal legacy helper.
