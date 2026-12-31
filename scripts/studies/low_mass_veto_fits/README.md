# W mass comparison with the low-mass dimuon veto

Use the clean `261021_dev` snapshot at `464905d6` and its pinned submodules.
The runner selects this checkout through `DEV` and the SubMIT v72 container.
It stores the histograms, Rabbit inputs, fits and staged plots in
`/ceph/submit/data/user/d/david_w/WMassAnalysis/261216_lowMassVetoFits`.
The original productions and the refreshed five-sample file must remain
available at their paths because the post-veto HDF5 file uses external links.

The December 9 sample predates the veto. Setup excludes QCD, ZmumuLowMass
and Quarkonia in the reference, keeping DY from 10 to 50 GeV. The December 13
sample includes the veto. Only the two low-mass DY slices and the three Υ
states are replaced with new histograms. The point-weight templates are
available in both productions. The productions also differ in their pixel
multiplicity response implementation, so the shifts measure a combined change.

| Index | Selection | Fit | MC statistics |
|---|---|---|---|
| 0 | Pre-veto | SR | 1.26 |
| 1 | Pre-veto | SR | Two folds |
| 2 | Pre-veto | Extended ABCD | 1.26 |
| 3 | Pre-veto | Extended ABCD | Two folds |
| 4 | Veto | SR | 1.26 |
| 5 | Veto | SR | Two folds |
| 6 | Veto | Extended ABCD | 1.26 |
| 7 | Veto | Extended ABCD | Two folds |

Run these stages on compute nodes from the directory containing the scripts.
CPU stages accept a Slurm array ID when the index is omitted.

1. Run `bash run.sh hist` on Slurm, then `bash run.sh overlay`. The optional
   `smoke` and `smoke-overlay` stages use one file per sample and separate outputs.
2. Run `bash run.sh setup INDEX` for each index. The first four can start before
   the histogram refresh finishes. Check each pair with `bash run.sh audit INDEX`
   for indices 0, 2, 4 and 6. The checks use nominal arrays, variance arrays,
   fold sums and nuisance names.
3. Run `bash run.sh fit INDEX GPU` for all eight indices on free V100 devices
   after checking other workloads and host memory. The fits use observed data
   and write unblinded outputs to Ceph. The k-fold fits follow the December
   diagnostics settings and report inverse de-biased curvature. This omits
   score noise from finite templates and can underestimate the uncertainty.
4. Run `bash run.sh plot INDEX` for indices 0 through 3. Each call compares
   index + 4 to the reference and invokes Rabbit's pulls and impacts plotter.
   Run `bash run.sh report` after the audits and fits finish. The report checks
   the fitted covariance matrices and shows mass differences in MeV.
5. Use `python3 publish.py` to verify the staged outputs and copy the linked
   report, CSVs, PNGs, PDFs and provenance logs into the WMass public folder.
   The inherited browser serves the folder. Fit files stay on Ceph.

## Pre-veto single-muon pT in the signal region

Run the following from this directory. Outputs go to
`/ceph/submit/data/user/d/david_w/WMassAnalysis/261217_preVetoMuonPt`.
The original study's `hist/post.json` identifies the December 9 production
and the five December 16 samples used to verify the refresh.

1. Run `bash run.sh pre-pt-hist` on Slurm (64 CPUs, 72 GB, 45 minutes).
   This repeats the DY and Υ production with the veto disabled and saves
   only the main histograms.
2. Run `bash run.sh pre-pt-prepare`. The new `hist/pre.hdf5` links the
   five new samples and all remaining datasets from December 9. It replaces
   the old 2–10 GeV DY sample exactly once.
3. Run `bash run.sh pre-pt-plot`. The local WRemnants stack plotter uses
   the pinned dev libraries. Its `--overlayExcludeProcs` option recomputes
   the nonprompt estimate after removing the selected backgrounds. Both
   predictions use the same luminosity and SR selection. The lower panel
   divides by the full prediction. Run `bash run.sh pre-pt-check` to repeat
   the per-bin comparison against the pre-veto SR fit input.
4. Run `bash run.sh pre-pt-mass` to overlay the stored ±10 MeV W mass
   templates on both plots. The stack plotter propagates the varied W
   subtraction through the sidebands using the nominal smoothing variances.
   The checks compare all original curves bin by bin and verify the signs
   below and above the Jacobian peak.

For the same comparisons with the veto applied, run `bash run.sh post-pt-mass`,
`bash run.sh post-pt-plot` and `bash run.sh post-pt-check`. These commands
reuse the fit study's `hist/post.hdf5`, apply identical plotting settings,
and verify each stacked component against the post-veto SR fit input.
The outputs go to `/ceph/submit/data/user/d/david_w/WMassAnalysis/261217_postVetoMuonPt`.

For the reduced prediction plots run `bash run.sh pre-pt-low` and
`bash run.sh post-pt-low` on compute nodes. The stack plotter uses
`--hideProcs W Rare Zmumu_2016PostVFP Ztautau_2016PostVFP` to omit the
direct contributions from both predictions while retaining their subtraction
in the nonprompt estimate. Both 10–50 GeV DY channels remain. The ratio is
the prediction excluding DY below 10 GeV and Υ divided by the visible stack.
Run `bash run.sh pre-pt-low-check` and `bash run.sh post-pt-low-check` to
verify every bin against the original figures and the six DY samples.

## Follow-up on fold stability and low-mass DY scales

These diagnostics use the original inputs and fits above. Their outputs go
under `checks/` in the same Ceph folder. Use Slurm for CPU jobs and allocated
or verified free GPUs for the refits. In a single-GPU Slurm allocation, pass
`auto` for the GPU index. The commands below take place after `bash run.sh`.

1. Run `fit INDEX GPU off` for indices 1, 3, 5 and 7, then `fit INDEX GPU min30`
   for 3 and 7. Capture stdout and stderr as `checks/logs/VARIANT_INDEX.log`,
   in particular `off_7.log`. The tests cap the optimizer at 150 iterations.
   They alter only the runtime fold safeguards, leaving the writer's treatment
   of poorly sampled variations and negative nominal folds in place. Check
   the terminal status, EDM and covariance. A final snapshot alone does not
   imply convergence.
2. The post-veto ABCD loss replays use preserved periodic snapshots in
   `checks/probe/post_in_progress.hdf5` (off, iteration 109) and
   `post_min30_in_progress.hdf5` (min30, iteration 25). Preserve these files.
   New trajectories can differ. Before the next periodic write, copy a
   complete `fitresults_snapshot.hdf5` from the corresponding fit into the
   probe directory if recreating the study elsewhere. Run
   `probe post --suffix _v2`, `probe pre --suffix _v2` and
   `probe post --test min30 --suffix _min30`. The probe refuses to replace an
   existing JSON file. Compare the replayed loss with the saved loss.
3. Run `tensor` for the signed Fisher decomposition of the inflated SR
   impacts. Run `replay` to re-evaluate the DY variations through the
   production SR nonprompt estimator. The fixed and stricter masks use
   identical sideband cells for nominal and varied predictions.
4. Run `controls inflated` and `controls debiased` to switch off each
   response separately. After the replay, run `controls weakMask` and
   `controls weakMaskDebiased`. Each test verifies the untouched parts of
   the input and preserves all nominal yields, variances and constraints.
   Run `fit INDEX GPU VARIANT` for indices 4 and 5, each with `noFake`,
   `noZ` and `weakMask`.
5. Run `dyplot inflated` and `dyplot debiased`, then `diagnostics` and
   `check-report` after the fits have ended. The full report, diagnostic
   tables and per-figure logs stay on Ceph under `checks/plots/`.
   Use `python3 plot_summary.py` to stage the short report and six figures
   under `checks/share/`, then `python3 publish.py --checks` for those files.

## BB-full in the simultaneous extended ABCD fit

This study reuses the original ABCD tensors. Its separate output directory is
`/ceph/submit/data/user/d/david_w/WMassAnalysis/261217_lowMassVetoBBFull`.
Use the same pinned checkout and container. The runner explicitly requests
`--covMode observed` for both constraint families. All debiased comparisons
here use `--mcStatDebiasCov sandwich` and the original ABCD fold protections.
Rabbit marks gamma BB-full experimental.

1. Use `bash run.sh fit INDEX auto VARIANT` in single-GPU Slurm allocations.
   For 2, 6, 3 and 7 use `bbfull` for multiplicative Gaussian and `bbgamma`
   for gamma constraints. The latter starts from the original BB-lite snapshots
   and refits the parameters. The `bbwarm` variant for index 6 repeats Gaussian
   BB-full from the BB-lite solution. For indices 3 and 7 use `bblite` to
   recompute the reference sandwich covariance at the original minimum.
   For the inflated BB-lite references reuse the existing fits directly.
   On SubMIT the gamma jobs use the `gamma-array` entry point with
   `--partition=submit-gpu-express --constraint=Tesla_v100 --gres=gpu:1
   --cpus-per-task=8 --time=01:00:00`. Use `--array=2,6%1 --mem=48G`,
   then `--array=3,7%1 --mem=76G` once the other large jobs on the node end.
   Use the scheduler's actual available resources when repeating.
   The pre-veto gamma minimization here used `--hvpBatch 64`. The GPU ran
   out of memory during the sandwich calculation after the final snapshot
   and EDM were written. The runner now uses `--hvpBatch 8` for both k-fold
   gamma fits. To repeat the covariance calculation alone from that saved
   minimum use `bash run.sh fit 3 auto bbgammacov`. This passes
   `--externalPostfit` and `--noFit` and preserves the first run in place.
   The validation checks every parameter against the saved snapshot.
   For the optional intermediate rate check, save index 7's
   `fitresults_snapshot.hdf5` under
   `diagnostics/snapshots/bbgamma/post_unit_ordinary.hdf5` after the first
   ordinary minimum and before any snapshot of the debiased minimization.
   Verify the saved point against the ordinary warm start in the log.
2. Run `bash run.sh bb-profile TAG --variant VARIANT` on CPU compute nodes
   for each completed BB-full fit. The tags are e.g. `pre_abcd_inflated` and
   `post_abcd_debiased`. The check replays the full-sample likelihood for
   ordinary fits and the full-sample compensator for the two-fold fits. It
   checks the stationarity of the profiled factors in the full sample.
   This does not independently verify the split-sample terms.
3. For the unstable post-veto inflated fits add `--snapshot` during the
   excursion to archive a periodic snapshot for each of `bbfull`, `bbwarm`
   and `bbgamma`. For this study the archived iterations are 202, 208 and 189
   respectively. `bash run.sh bb-endpoints bbfull 202` and
   `bash run.sh bb-endpoints bbgamma 189` reprofile the MC factors at the
   original BB-lite and excursion coordinates. They repeat this with the
   Quarkonia MC factors fixed at unity, then separately with unit MC scale.
   These diagnostics use the same post-veto data and fixed physical parameters.
4. Run `bash run.sh bb-report --unstable-inflated bbfull bbgamma` to check
   the configurations, EDMs, covariances, impact sums and profile replays.
   The two exclusions require archived diagnostics of extreme rate pulls.
   This keeps their pre-veto fits in the comparison and omits the affected
   mass differences. The optimizer status is retained in the private CSV.
   Run `bash run.sh bb-report --diagnostic-gamma` separately for the
   numerically converged gamma fit with extreme Υ pulls.
5. On CPU nodes run `bash run.sh bb-plot KIND PAIR VARIANT` for each of
   `bbfull` and `bbgamma`, with `debiased selection`, `debiased model` and
   `inflated premodel`. Add `inflated selection` and `inflated model` for
   `bbgamma` only. These diagnostic plots use the local Rabbit plotter with
   wider tick spacing for pull ranges above five. All fitting and covariance
   calculations use the pinned version. Use `python3 bbfull_plots.py` to stage the summary
   and verify the linked figures and provenance logs. After inspection,
   `python3 bbfull_plots.py --publish` copies the summary, PDF/PNG figures
   and matching `.log` files to the WMass browser. Fit files and diagnostics
   stay on Ceph.
