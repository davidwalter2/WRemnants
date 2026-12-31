# v9 response weights in the simultaneous W fit

This is a data refit study of MC-statistics debiasing. The report quotes only
mass differences. Keep all raw results and snapshots in the analysis area on
Ceph. The inputs predate the C³ transition in PR 797.

## Inputs

The study directory is
`/ceph/submit/data/user/d/david_w/WMassAnalysis/rabbit_results/261221_v9PointDebias`.
The full data and MC productions referenced by `prepare.py` must remain available.

| Case | Production | Comparison |
| --- | --- | --- |
| post | 261216_lowMassVetoFits, after the dimuon veto and low-mass refresh | Point weights, full fit-time protections or variants |
| pre | 261216_lowMassVetoFits, before the veto | Separate point-weight stress test |
| gen_point / gen_folded | 261213_genFoldingProd | Matched generalized W response, before the background refresh |
| clean_point / clean_folded | 261213_mwDiagnostics | Matched earlier pT folding with reduced backgrounds |
| z_point / z_folded | 261213_genFoldingProd | Dilepton histograms with two saved MC halves, rebuilt as split Rabbit tensors |

Do not interpret the difference between productions as a response effect.
Use pairs from one production. For the W analysis, the Z process is a background.
The independent Z dilepton analysis does not have the ABCD sidebands.

## Reproducing on SubMIT

Use the WRemnants checkout for this study as the working directory. The wrappers
point to the original pinned checkouts under `WRemnants_wt`. The Z setup uses
`261204_cfFolding` at 808ecfa5. Fits use `261216_lowMassVetoFits` at 464905d6,
Rabbit c4a2b2e8 and the rolling v72 image.

Run each stage after the previous Slurm arrays have finished. The wrappers use
explicit resource requests and a per-GPU process check. The original runs also
used the same fit wrapper on pre-checked free V100s on the group machines.
For a fresh study choose a new Ceph run directory consistently across scripts.
An existing input or completed fit is reused.

```bash
S=scripts/studies/v9_point_debias
bash "$S/build.sh" inputs
bash "$S/build.sh" fits
bash "$S/build.sh" audit
python3 "$S/publish.py" /home/submit/david_w/public_html/CMS/WMass/261221_pointDebias
```

The two Z chains do setup, removal of the efficiency group and the protected
and unprotected fits together. They only need to be run once. The fit stage
includes both ordinary Z controls. The audit can run again as results finish.
Inspect the logs and the convergence checks before publication. No fit in this
study requires a change to the analysis code or to the spline evaluator.

## Interventions

All cases except post-shared drop the full muon_eff_all group from the fit.
This removes the columns before Rabbit computes the fold-deviation norms.
Central efficiencies and both nominal halves remain unchanged. Sharing uses
the full-sample log variation in both halves. It preserves the nuisance itself.

| Post-veto suffix | Split template coefficients |
| --- | --- |
| shared | Keep all nuisances, share just the efficiency responses |
| response | Only 144 scale, 73 closure and 72 resolution variations can vary by half |
| other | Share those 289 responses and keep all other variations split |
| common | Share just scale and resolution, without sharing the 73 closure terms |
| reslow | Share all 289 only below 30 effective events per bin and process |
| res0low | Share only resolution mode 0 in those same cells |
| cell | Share the 289 responses only in the leading Z-background cell from the unprotected NLL replay |

The off setting preserves the writer's treatment of low-statistics variations at
input creation. It sets minKstat, bound and maxDeviation to zero at fit time.
The standard setting uses 30, 0.5 and 0.1 respectively. The ordinary setting
disables jackknife debiasing. The preconditioner varies the coordinates used
by the minimizer. Each fit log records its exact command, including the scope.
The shared-efficiency off_check result uses the same preconditioning scope as
its protected counterpart. The off result uses all parameters in the preconditioner.
Both unprotected minimizations in this model exhausted 150 iterations and failed
the Hessian check. They are reported separately without mass values.

The audit streams the matched full and split tensors, replays the saved W
objectives using the previous low-mass study, checks the covariance against
the parameter variances and factors it by Cholesky. Rabbit often reports a
precision stop. Check the EDM, covariance and physical plausibility of the
pulls separately. The older pre-veto fit illustrates why that last step matters.
The inverse curvature is useful for these checks. A coverage study would
require additional MC splits and a suitable covariance treatment.
