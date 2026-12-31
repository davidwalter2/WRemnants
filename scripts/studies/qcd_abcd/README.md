# Single-muon QCD closure

Run from the WRemnants root on a compute node after checking its load. Set the
thread count to the available capacity. These are the commands for the 2016
postVFP study. The first command reads the 3,158 NanoV9 files once. The second
invokes the public WRemnants closure plotter with `--qcdStudy`.

```bash
work=/ceph/submit/data/user/d/david_w/WMassAnalysis/histmaker_results/261221_qcd_abcd
out=/home/submit/david_w/public_html/CMS/WMass/261221_qcd_abcd
bash scripts/studies/qcd_abcd/run.sh -j 48 -o "$work/qcd.npz"
bash scripts/studies/qcd_abcd/make_report.sh "$work/qcd.npz" "$out"
```

Keep the JSON file list and NPZ together. The published report is specific to
the full study. For a pilot use `--maxFiles` on the skim, choose a distinct
output, and expect sparsity checks to reject small samples.

* `skim.py` selects one W candidate, holding the second-muon veto fixed. The
  primary signal uses the nominal beam-spot dxy requirement. Larger impact
  parameters only supply the displaced controls. All counts have unit weight.
  The bit mask in `pairs` carries the event-level tag, angular match, matching
  generator index and b-hadron ancestry. No data or dedicated signal MC enters.
* `measure.py` applies WRemnants selectors with the same ordered far, near,
  target layout for both choices of sideband. It checks all binned predictions
  and variances against the count formulas, the archived six counts and the
  common target. The label `mt` inside the ordered histograms is only a region
  index for the dxy test. Reported dxy thresholds are in micrometres in the
  CSV axis names. The primary setting is `dxy_500_1000_1500`.
* `report.py` and `web.py` generate the plots and report. Use `closure.csv`
  for the total ratios and Poisson tests, `paired.csv` for changes in K,
  `cells.csv` for the six raw regions and predictions, and `smoothed.csv`
  for the separate fully smoothed cross-check. Only rows marked `final` have
  bootstrap errors for the smoothed result.
* The stages `raw`, `promptVeto`, `pairOnly` and `clean` precede the reco
  low-mass veto. They retain all events, apply the standard prompt veto,
  exclude just the specified pairs, or apply both. `current` adds the reco
  veto to `promptVeto`, and `final` adds it to `clean`. `keepB`, `legDR` and
  `legIdx` vary the pair definition with both standard vetoes in place.

The reference is AN 2020/012 v11, section 6.4, Eq. 15 and Fig. 103. The
archived input used for the count check is
`260811_qcdClosure/mw_with_mu_eta_pt_maxFiles_m1_qcdOnly.hdf5` under the
same Ceph histmaker results directory.

## Four-dimensional simple ABCD follow-up

The updated skim adds reconstructed ptW using the same XY-corrected MET
as the transverse mass. Keep the first study's skim unchanged. From the
repository root on a compute node, with the same work variable as above, run

```bash
out4=/home/submit/david_w/public_html/CMS/WMass/261221_qcd_abcd_4d
bash scripts/studies/qcd_abcd/run.sh -j 48 -o "$work/qcd_w.npz"
bash scripts/studies/qcd_abcd/make_report.sh "$work/qcd_w.npz" "$out4" --qcdDifferential
```

The primary grids use charge, four signed eta regions, the note's five pT
intervals and four W bins above the nominal mT cut. In cells.csv filter on
sample=signal and axis=ptW or mt. The closure maps display prediction/truth.
K is its reciprocal. Compare to axis=none for the 3D reference. The
native_*.csv.gz files retain even empty bins. The tests in strata.py compare
all four counts in each 3D bin between both 4D grids, validate the simple
selector, simulate the fixed-margin null distribution and profile possible
W-dependent changes in log K.

## Selected-muon ancestry

Use a new skim name for the additional generator columns. On the compute
node with the same work variable as above, run

```bash
outb=/home/submit/david_w/public_html/CMS/WMass/261221_qcd_abcd_b
bash scripts/studies/qcd_abcd/run.sh -j 48 -o "$work/qcd_b.npz"
bash scripts/studies/qcd_abcd/make_report.sh "$work/qcd_b.npz" "$outb" --qcdBottom
```

The origin tags trace the selected muon through the stored NanoAOD
first-mother chain. `bottom` accepts any open b-hadron ancestor.
`semileptonic` requires the first non-muon parent to be an open b hadron
and a sign-compatible muon neutrino with the same parent. The second
selection removes resolved charm and tau cascades. Intermediate particles
may be absent in NanoAOD. The ancestry tests are independent of the
event-level quarkonium veto.

Use cells.csv with axis=none, ptW or mt for the 40 or 160 simple-ABCD
cells. In summary.csv w_bin=-1 combines predictions after the per-cell
calculation. In paired.csv change compares a selected sample to the total.
split_change instead keeps all events and separates the tag and its
complement before prediction. Both signed changes are in percentage points
and use the covariance of the shared counts. For the matched simple and
extended comparison select neta=2 in profiles.csv. There A and B are the
near displaced band and Ax and Bx are the far band.

## Parent-hadron kinematics in direct semileptonic decays

The skim also records motherPt and motherEta at the first non-muon ancestor.
Keep the previous skim unchanged. Use the same compute-node setup and Ceph
work directory as above.

```bash
outp=/home/submit/david_w/public_html/CMS/WMass/261221_qcd_abcd_parent
bash scripts/studies/qcd_abcd/run.sh -j 48 -o "$work/qcd_parent.npz"
bash scripts/studies/qcd_abcd/make_report.sh "$work/qcd_parent.npz" "$outp" --qcdParent
```

In cells.csv, h and mu are the parent and muon grids with charges combined.
Append _q to retain the reconstructed muon charge. The grid names heta and
hpt replace only the corresponding variable. All parent grids include both
eta tails and the high pT tail. The parent is the same recorded hadron
used for the direct semileptonic tag.

In projections.csv each small-dxy nonisolated event keeps its reconstructed
muon bin and receives the transfer factor of its grid cell. The projection
code checks event conservation in every cell and compares total statistical
errors against those propagated directly from the grid. Each delta compares
with the muon scheme at the same charge granularity. Errors and covariance
matrices use the joint counts to include correlations between projections
and schemes. The cov_*.csv files store covariance of prediction/truth in
ratio units. For the two main parent schemes joint.csv contains all nonempty
intersections with the 40 muon bins (grid mu_q).

## Secondary vertices and muon isolation

Use a fresh skim for the association flag and geometric check. From the
repository root on a compute node with the same Ceph work directory, run

```bash
outsv=/home/submit/david_w/public_html/CMS/WMass/261221_qcd_abcd_sv
bash scripts/studies/qcd_abcd/run.sh -j 32 -o "$work/qcd_sv.npz"
bash scripts/studies/qcd_abcd/make_report.sh "$work/qcd_sv.npz" "$outsv" --qcdSV
```

The main selection (test=sv) is the direct semileptonic sample, |dxy| below
0.15 cm. The two categories use the sign of the selected muon's Muon_svIdx.
The vertex table can be filtered after assignment, so never dereference
this link to access the SV collection. svNear is an independent geometric
match to a good SV. The nominal and loose tests change only the outer
dxy cut. The parent test uses the same events with parent eta and pT.

In summary.csv r is the point-biserial correlation with numerical isolation,
phi is the binary correlation with passing isolation, and the within
coefficients subtract means in each kinematic cell. The standardized rates
apply the combined cell weights to both categories. cells.csv contains
the two-by-two counts, correlation and efficiency gap in each cell.
Thresholds are strict upper bounds in thresholds.csv. The ABCD check
uses the tagged muons as control and the untagged muons as target.

## Local isolation and displacement choices

The local-variable study records the vertex-agnostic isolation components,
track and muon identification observables, and an event parity flag.
Use a new skim name and keep the additional *_failID.npz beside it. From
the repository root on a compute node with the work path above, run

```bash
outlocal=/home/submit/david_w/public_html/CMS/WMass/261221_qcd_abcd_local
bash scripts/studies/qcd_abcd/run.sh -j 36 --includeFailID -o "$work/qcd_local.npz"
bash scripts/studies/qcd_abcd/make_report.sh "$work/qcd_local.npz" "$outlocal" --qcdLocal
```

The 40-bin tests use charge, signed muon eta and muon pT. The W-slice
cross-check uses 10 bins after combining charges and eta signs. All
reported same-selection predictions are checked against the WRemnants
simple ABCD selector. Threshold matching and calibration use even event
numbers without a W selection. The corresponding validation uses odd
events. The unmodified fixed-threshold comparisons use all events.

In cells.csv the flags are displaced or in the alternative control region
and passing isolation. The sign of phi is the sign of prediction minus
truth. The bin with a single denominator event for the fixed charged-ring
check precludes a 40-bin estimate there. Use the matched threshold instead.

For the nominal selection in transfer.csv use key=total. Method=frozen
uses B/A from training. Method=local counts the three controls in the
validation selection. Method=corrected multiplies that prediction by
K=AD/(BC) from the training sample. Method=reference is an MC diagnostic
using D/C from training. No W kinematics enter a calibration bin.
The direct and cleaned samples use separate corrections. Reusing a
calibration in several windows induces correlations between windows.

For the nominal corrected method, validation.csv records all 40 training
and validation tables per sample and split. Forward trains on even events
at all mT and evaluates on odd events with mT at least 40 GeV. Reverse
swaps the event halves. Low_to_high is a separate test of sample
dependence, training below 40 GeV and testing at or above it with all
events. These estimates overlap and should not be combined as independent
experiments.

## Prompt W versus nonprompt QCD

Reuse qcd_local.npz and its companion failed-ID file from the local tests.
The following commands add unweighted W+ and W− samples (96 files each) and
run scripts/plotting/roc_curve.py with --promptSkim on a compute node.

```bash
outroc=/home/submit/david_w/public_html/CMS/WMass/261221_qcd_abcd_roc
bash scripts/studies/qcd_abcd/run.sh --rocPrompt --includeFailID --maxFiles 96 -j 16 -o "$work/w_roc.npz"
bash scripts/studies/qcd_abcd/roc.sh "$work/qcd_local.npz" "$work/w_roc.npz" "$outroc"
```

In scores.csv, auc is the exact ranking probability for a nonprompt
score to exceed a prompt score, with half credit for ties. Negate
Muon_segmentComp for ranking. legacy_area is the integral on the
WRemnants prompt-acceptance axes. matched averages the 40 within-bin
AUCs from cells.csv with the direct b or cleaned QCD population as
weights. The matched errors condition on those weights. The plotted
points in curves.csv are thinned for display.

For the rates.csv table use window=high and region=common to compare
all cuts with identical preselection. Region=isolated also requires
isolation below 0.15 and, for segment compatibility and track kink,
beam-spot |dxy| below 0.05 cm as in the earlier sidebands. Enrichment
is the nonprompt efficiency divided by the prompt efficiency. The
efficiencies.csv scan uses strict lower cuts (strict upper cuts on
segment compatibility) and never splits tied scores to hit the W rate.

## Isolation × beam-spot displacement scan

Use the medium-ID qcd_local and w_roc skims above. Run on a compute node
with the same work directory. The wrapper invokes the public WRemnants
closure command with --qcdDxyScan and the prompt input.

```bash
outscan=/home/submit/david_w/public_html/CMS/WMass/261221_qcd_abcd_dxy_scan
bash scripts/studies/qcd_abcd/make_report.sh "$work/qcd_local.npz" "$outscan" --qcdDxyScan "$work/w_roc.npz"
```

The moving boundary runs from 0.005 to 0.050 cm in 0.001 cm steps.
A and B have |dxy| at or above the boundary and below 0.15 cm. C and D
have |dxy| below the boundary. B and D pass isolation below 0.15.
The second-muon veto is fixed at the original value throughout.

* summary.csv and cells.csv give the uncorrected 40-bin study and the W
  counts. The high selection requires mT of at least 40 GeV. w_leak is
  W B/(B+D), w_loss is 1 minus W D relative to the nominal boundary, and
  efficiency is the QCD B/(B+D). All three are fractions. Bias and its
  statistical error are percentages. The change from nominal and its error
  are in percentage points and include shared counts via the three disjoint
  displacement intervals. The 0.1% W leakage reference uses all mT.
* validation.csv and calibration.csv reproduce the individual train/test
  splits. Cell numbering increases in muon pT, signed eta and charge order,
  with pT varying fastest. K is trained per cell, threshold and sample.
* crossfit.csv sums the two high-mT predictions before forming the ratio
  to truth. Each half uses K from all mT of the other half. Propagate the
  ratio from independent low/high × even/odd × ABCD counts. A high-mT count
  affects the prediction in its own half and K for the other half. The
  finite_bias column checks the effect of adding one to each denominator
  count. It is a sensitivity check on the unmodified ABCD estimate.
* slices.csv repeats this calculation for the W intervals with 10 bins
  in |eta| and pT. The same inclusive training samples enter each interval.
  Comparisons between thresholds, windows and direct/clean samples are
  correlated. The unweighted MC rates do not give the purity in data.

## Charged pions, kaons and the kink tag

Use the same skims and their exclusive medium-ID failure files. Run on a
compute node through the WRemnants ROC entry point.

```bash
outmesons=/home/submit/david_w/public_html/CMS/WMass/261221_qcd_abcd_mesons
bash scripts/studies/qcd_abcd/roc.sh "$work/qcd_local.npz" "$work/w_roc.npz" "$outmesons" --mesonSkim
```

The nominal region in composition.csv requires mT at least 40 GeV, isolation
below 0.15, medium ID and beam-spot |dxy| below 0.050 cm. Tight changes this
last value to 0.020 cm. The loose comparison before isolation has an outer
limit of 0.15 cm. Source both combines charged pion and charged kaon parents,
including those with an earlier b or c ancestor. Source kl uses PDG ID 130.
The parent is the first retained non-muon ancestor of the status-1 muon
matched via Muon_genPartIdx. No generator decay position is available.

The generator settings were checked in the ParameterSets tree of file
0000/NanoV9MCPostVFP_1.root from each of the three production directories
240509_055138, 240509_055254 and 240509_055421. The Pythia parameters
enable decays of 211, 321 and 130 within the configured cylinder. To read
the embedded settings in the study container, use the following from the
repository root on a compute node.

```python
import awkward as ak
import json, re, uproot
from pathlib import Path
work = Path("/ceph/submit/data/user/d/david_w/WMassAnalysis/histmaker_results/261221_qcd_abcd")
for path in json.loads((work / "qcd_local.json").read_text())["files"]:
    if not path.endswith("/0000/NanoV9MCPostVFP_1.root"):
        continue
    with uproot.open(path) as f:
        blobs = f["ParameterSets"]["IdToParameterSetsBlobs.1.pset_"].array()
        for blob in ak.to_list(blobs):
            raw = re.sub(r"(?:[0-9A-Fa-f]{2}){4,}", lambda m: bytes.fromhex(m[0]).decode("ascii", "replace"), blob)
            if "211:mayDecay" in raw:
                print(path, raw[:500])
```

The ROC conventions follow the preceding study. In fixed.csv the smallest
W budget matches the loss from tightening the nominal dxy cut to 0.020 cm.
In controls.csv kink-only cuts split the medium-ID sample. The fail and
fail20 controls add disjoint candidates and preserve the entire nominal
medium-ID target. For each tag, qcd_share is the share of that source in
the selected QCD B region. The rates use B/(B+D) separately for each
sample. The z column uses the signed difference of observed and expected
B under independence with fixed margins in each cell divided by the
conditional standard deviation. A blank prediction flags sparse cells.
Cells are numbered with muon pT varying fastest, then signed eta and charge.

## Eight-region two-component closure

On a compute node with the same QCD input and work path as above, run

```bash
out8=/home/submit/david_w/public_html/CMS/WMass/261221_qcd_abcd_eight
bash scripts/studies/qcd_abcd/make_report.sh "$work/qcd_local.npz" "$out8" --qcdEight
```

The two ABCD planes use trkKink at most 20 (suffix 0) and above 20
(suffix 1). The isolation cut is 0.15. A and B have beam-spot |dxy|
at or above the boundary and below 0.15 cm. C and D lie below the
boundary. B and D are isolated. All events have medium ID.

* counts.csv contains the independent Poisson inputs by muon cell,
  parity, mT below or above 40 GeV and source. origins.csv splits the
  high-mT heavy-flavor counts into b and charm. Charged pion or kaon
  parents take precedence. correlations.csv subtracts the means of
  binary flags within each muon cell before combining covariances.
* The main model groups all candidates outside charged pion and kaon
  decays into H. Each training template gets 0.5 per region before
  setting the meson D0 from D1 times C0/C1. The H template uses its
  training correction A0 D0/(B0 C0). In each validation cell, only
  observed control counts enter the Poisson fit. Source normalizations
  and two common scale factors (isolated, small dxy) float. For a
  given meson fraction in C, the fit profiles the remaining parameters
  using the observed margins. Each fitted component obeys its ABCD
  relation. The code checks the optimum on a grid and verifies both
  equations.
* For the full signal selection, filter summary.csv on controls=6,
  target=sum and method=main. For the low-kink signal alone, use
  controls=7 and target=D0. The latter includes D1 in the likelihood.
  Method simple merges kink categories for six controls and uses only
  the low-kink plane for seven. Method corrected adds a correction
  from the other fold. The oracle methods use truth-split validation
  controls and are diagnostics only.
* cells.csv records every prediction and standardized residual.
  fits.csv gives expected and observed counts, fitted meson counts,
  control deviance and boundary flags. test_fold is the validation
  parity. A value of −1 denotes training below 40 GeV and testing
  above it. Other than the low-to-high test, each validation fold
  uses the other parity in training. Each fold's held-out signal counts
  can enter training for the opposite fold. Compare the separate one-way
  results with methods test0 and test1.
* Uncertainties use joint finite differences in the independent inputs.
  resampling.csv gives a Poisson bootstrap of both folds with 1,000
  draws for each cut. The paired difference compares the main model
  with corrected ABCD in percentage points. Bootstrap shifts are
  diagnostics and are not subtracted from the central results.
