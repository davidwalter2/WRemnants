# Low-pT tag-and-probe pilot · 22 December 2026

Run from this directory. The development area is
`/work/submit/david_w/ZMass/tnp_261222/CMSSW_16_0_11/src`.
The two local Git branches are both named `lowpt-tnp-16`. WMass/cmssw starts from
`ad92f0685323`. The separate checkout at `Configuration/WMassNanoProduction`
starts from `ec0d7c4`. Preserve untracked source files when preparing any future commit.
There is no new tag.

## Reproduction

Use a worker that supports x86-64-v3. The older tier3 nodes tested here lack AVX2.
The pilot uses the CMSSW_16_0_11 NanoV15_v1.5 runtime under
`/work/submit/david_w/ZMass/rntuple_pr/clonetest`, the development Python files and
an isolated build of the new producer. No existing compilation area is modified.
A full CMSSW build in the development checkout can be used instead by setting
`FULL_BUILD=1` in the pilot environment.

1. Use a 2-CPU, 6 GB, 12-minute Slurm allocation for `bash build_plugin.sh` if the
   isolated plug-in is not built. A full build should use the normal CMSSW setup.
2. Reuse the three AOD files from the previous audit. Their LFNs are in
   `../261220_tnp_audit/pilot.sh`. The pilot caches one file per worker process
   using the audit's `cached_run.py`. Output files are under
   `/ceph/submit/data/user/d/david_w/WMassAnalysis/261222_tnp_rntuple`.
   Use a new output folder for changed code, since successful runs are skipped.
3. Submit `pilot.sh SingleMuon`, `pilot.sh DY` and `pilot.sh MuOnia` independently
   using Slurm with four CPUs each. Allow 14 GB for SingleMuon and 10 GB each for
   the other two. Each pilot generates its own cmsDriver configs, checks the
   selections and runs the 1, 2 and uncut settings over identical input events.
   Generated configs reference the worker's temporary file descriptor.
4. After all nine runs, run `bash validate.sh` with one CPU and 4 GB on a worker.
   Uproot reads the RNTuples. The event counts, IP and index checks are in
   `checks.json`. `python3 -B render.py` rebuilds the report and extrapolations using
   that file and the previous audit's event counts.
5. Publish only `report.html`, `pilot.csv`, `checks.json` and `estimates.csv` together
   under `CMS/WMass/261222_tnp_rntuple`.

For the independent script checks run
`python3 -B verify_production.py /work/submit/david_w/ZMass/tnp_261222/CMSSW_16_0_11/src/Configuration/WMassNanoProduction`.
This uses a simulated cmsDriver, verifies the original wrapper arguments and checks the
generated CRAB task names for both modes and formats without submitting any tasks.

## 2016 MuOnia trigger diagnostic

For the separate 1 GeV MuOnia job, set `MODES=1` and
`TRIGGER_TEST="$PWD/trigger_test.py"` when submitting `pilot.sh MuOnia`. This
appends the diagnostic to the generated configuration and writes to
`MuOnia/trigger_test`. The additional trigger bits are outside the production
defaults. In a worker allocation run `python3 -B check_triggers.py /ceph/submit/data/user/d/david_w/WMassAnalysis/261222_tnp_rntuple > trigger_checks.json`
with the same Python as validate.sh. Rerun `python3 -B render.py` and include
`trigger_checks.json` alongside the four public files. The HLT mass filters
were checked against CMSSW_8_0_36_UL_patch1, HLTrigger/Configuration/python/HLT_GRun_cff.py.
The presence of a muon and a track in the same event does not encode a pair match.
