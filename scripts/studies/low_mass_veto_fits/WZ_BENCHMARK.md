# Eight-channel W and Z fit timing

Use the production files under `/ceph/submit/data/user/d/david_w/WMassAnalysis/261221_rabbitVerusJax`.
The original card and seed are in `rabbit_results/261214_inSitu_topTheorySysts_WZ/Combination_ZMassDileptonWMass` under WMassAnalysis.
Use a new run label for each measurement. The launcher refuses to overwrite a run.

## Fits on SubMIT

Run in this directory on an idle V100 after checking the host and GPU workloads.
For W only, use the case 7 command from the 261216 production with post-veto selection,
BB-lite k-fold debiasing, observed covariance and impacts.

```bash
bash replay_update.sh 0 jax memoryABCD 7
bash replay_update.sh 1 tf memoryABCD 7
bash replay_update.sh 0 jax memoryABCDWarm 7
```

For the original W/Z card, `bash wz_run.sh 0 jax jax_native` exercises upstream JAX.
Commit cabefbe fails while parsing the order `1,2:2`.
See [plugin checks](wz_adapter/README.md) for the local replacement.
The local WRemnants checkout contains the original TensorFlow polynomial models.
The W/Z launcher uses the no-top-normalization seed and performs a new fit.

```bash
base=/ceph/submit/data/user/d/david_w/WMassAnalysis/261221_rabbitVerusJax/wz8
bash wz_run.sh 0 adapter jax_original
bash wz_run.sh 0 tf tf_single75
bash wz_run.sh 0 adapter jax_fold_v100 "$base/cards/Combination_ZMassDileptonWMass/Combination.hdf5" fold
bash wz_run.sh 1 tf tf_plain_v100 "$base/cards/ordinary.hdf5" plain
bash wz_run.sh 2 adapter jax_plain_v100 "$base/cards/ordinary.hdf5" plain
```

The dense TensorFlow implementation holds about 53 GiB in W/Z systematic templates with both folds.
It rejects MC debiasing with multiple devices. Use a single H200 for this measurement.
Each process has a separate output folder with a log, PID, timing, peak RSS, per-device peaks and GPU samples.
The output of `wz_monitor.py` captures allocator reservations. Warm starts and compilation caches are independent.

## Inputs for the paired comparison

The existing files in `wz8/cards` can be used directly. To refill, run on a CPU worker with sufficient
RAM for the dense templates. Use the WMass v72 container with WRemnants setup for the Python commands.
The shell entry points start their own containers. Use a fresh analysis output directory for a new production.

```bash
bash wz_inputs.sh inputs
bash wz_inputs.sh W 96
bash wz_inputs.sh OS 96
bash wz_inputs.sh SS 32
bash wz_refill.sh W WEW 64 Zmumu Ztautau Zmumu10to50
bash wz_refill.sh OS ZEW 96 Zmumu Ztautau
python3 wz_merge.py W
python3 wz_merge.py OS
bash wz_inputs.sh setup
python3 wz_pair.py
python3 wz_masks.py
```

The base inputs have interrupted ROOT graphs for five samples because some events
have ten entries for the eleven-point weak-mixing-angle scan. The refill books the three
entries covering the fit variations. The merge checks event counts against the archived
samples and replaces those five groups. It also selects the same three entries in all
other Z groups. Use only the merged files for setup. Check `counts_W.json`, `counts_OS.json`
and `card_checks.json` in the output. The current configuration adds `recoilQtExtrap`.
Both inputs have unit W MC variance scale. Only the debiased one contains folded tensors.

## Engaging

Use the active connection on submit82. The benchmark folder in the WMass pool is
`wz8_261221`. It contains the original card and seed under `inputs`, the TensorFlow
checkouts `tf_w` and `rabbit`, the JAX checkout `jax`, `wums` and the `scripts` directory.
`bash wz_stage.sh` sends the folded card and checks its checksum.
The batch launcher copies the ordinary input from the folded one before timing.
For this card, the original H200 TensorFlow run flagged 215,188 templates for shared
systematic responses, including 25,200 analytic Fake entries. An independent blockwise
calculation found 6,263 and zero respectively. The local patch applies the same two
selections in blocks and checks both Boolean masks and the reassembled tensor.
Copy `wz8/masks.json` and `wz_tf_chunks.patch` into the Engaging benchmark folder.
In that directory, for a new staging area, prepare a separate TensorFlow copy with

```bash
cp -a rabbit tf_chunks
(cd tf_chunks && patch -p1 < ../wz_tf_chunks.patch)
```

The `tf_fold_h200` prefix selects the patched checkout. The attempt on node2433
timed out after 30 minutes. Slurm preempted the repeat `tf_fold_h200_same` on node5105
and the job completed on node3101 after the scheduler restriction was relaxed.
The reference run used 8 CPUs and one H200 per job on mit_normal_gpu,mit_preemptable,
with 100 GiB for ordinary W/Z and 144 GiB for debiased W/Z.
Submit one job per configuration from the benchmark folder with GPU and memory limits.
Use `tf` for TensorFlow, `jax` for W-only JAX and `adapter` for W/Z JAX with the local model.

```bash
sbatch scripts/wz_engaging.sbatch tf tf_abcd_h200 WMass.hdf5 abcd
sbatch scripts/wz_engaging.sbatch jax jax_abcd_h200 WMass.hdf5 abcd
for kind in tf adapter; do
    engine=${kind/adapter/jax}
    sbatch scripts/wz_engaging.sbatch "$kind" "${engine}_reference_h200" Combination.hdf5 plain
    sbatch -p mit_normal_gpu,mit_preemptable --mem=100G --time=00:30:00 scripts/wz_engaging.sbatch "$kind" "${engine}_plain_h200" ordinary.hdf5 plain
done
sbatch -p mit_preemptable --mem=144G --time=00:50:00 scripts/wz_engaging.sbatch adapter jax_fold_h200 folded.hdf5 fold
sbatch -p mit_normal_gpu,mit_preemptable --mem=144G --time=00:40:00 scripts/wz_engaging.sbatch tf tf_fold_h200_same folded.hdf5 fold
```

Bring each finished run directory back to Ceph under `wz8` preserving the names.
Run `python3 wz_report.py` with WRemnants setup to validate the traces, generate a CSV,
and record the command and resources with each result. The report omits absolute W masses.
