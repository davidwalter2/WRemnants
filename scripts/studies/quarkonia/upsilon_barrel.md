# Barrel Υ unfolding with masked generator channels

The current 48 GeV grid uses two barrel rapidity bins and a forward highPT category.
See [Forward highPT category](#forward-highpt-category).

The measured channel uses the standard Kalman muons, both with |η| < 1.4, the barrel trigger, |Δη| < 1.8, pT(μμ) ≥ 13 GeV and 8.8 < m(μμ) < 10.8 GeV. There is one rapidity interval, |Y| < 1.4, at detector level and separately at pre-FSR generator level. The original two-category study imposed |Y_reco| < 1.25 on the barrel. The rapidity extension requires rescanning all data, signal and DY inputs. A reconstructed barrel candidate may still have either generator pT or generator |Y| outside the measurement. That contribution has its own feed-in process.

The trigger itself limits the added acceptance. The final dimuon filter `hltDimuon8UpsilonBarrelL3Filtered` sets `MaxRapidityPair=1.25` on both selected trigger versions. The v5 setting is in CMSSW_8_0_20, `HLTrigger/Configuration/python/HLT_GRun_cff.py`, and the v6 setting is in CMSSW_8_0_26, `HLTrigger/Configuration/python/HLT_25ns15e33_v4_cff.py`. Differences between online and offline reconstructed rapidity allow 207 additional data candidates across the offline boundary.

## Four variations per state and bin

For each Υ(1S), Υ(2S), Υ(3S) the truth pT edges are 13, 20, 26, 39 GeV followed by an open upper bin. Each of the twelve resonance–pT cells has four independent cross sections in pb, including the dimuon branching fraction. The masked helicity indices −1, 0, 1, 2 correspond to H_UL, H_0, H_1, H_2, with H_i = H_UL A_i. H_UL is the total cross section. H_0 is twice the longitudinal cross section in this convention. H_1 and H_2 describe longitudinal–transverse and transverse–transverse interference, respectively. Interference cross sections can have either sign.

For c = cos θ*, the pre-FSR Collins–Soper distribution is

```text
dσ/dΩ = 3/(16π) × [
    H_UL (1 + c²)
  + H_0  (1 − 3c²)/2
  + H_1  sin(2θ*) cos φ*
  + H_2  (1 − c²) cos(2φ*)/2
].
```

The isotropic production reference has (H_UL, H_0, H_1, H_2) = σ × BR × (1, 2/3, 0, 0) in every bin. Only the UL angular term survives integration over the sphere. This separates the four estimable parity-even angular components from a count of diagonal helicity populations. The three quarkonium polarization coefficients, where the corresponding density is physical, are

```text
λθ  = (2 H_UL − 3 H_0) / (2 H_UL + H_0)
λφ  = H_2 / (2 H_UL + H_0)
λθφ = 2 H_1 / (2 H_UL + H_0).
```

WRemnants implements the angular factors in `wremnants/production/include/theoryTools.hpp`. The normalization follows the [Collins–Soper coefficient convention](https://arxiv.org/abs/1606.00689). The three λ parameters are those used in the [CMS Υ polarization measurement](https://cms-results.web.cern.ch/cms-results/public-results/publications/BPH-11-023/index.html).

In the earlier two-category fit each state had four independent rates and four polarization triplets for |Y| < 1.25. Forward there were three independent rates and two polarization triplets because one triplet was shared across 13–20 and 20–39.5 GeV. Its 75 coordinates were rate and local angular amplitudes at the reference. The barrel fit has 16 pb-valued observables per state and no sharing of polarization between pT bins.

## Rabbit model

The measured barrel channel contains counts. The three masked channels Y1S_masked, Y2S_masked and Y3S_masked each use axes ptVGen × helicitySig, with contents in pb. A change of one H contributes its accepted and migrated angular template to the measured channel and the same change in pb to the matching generator cell. The fit reads observations from the measured channel only. The output includes each masked postfit histogram and the full cross-resonance covariance.

The two interference terms vanish at the isotropic reference. The dense Rabbit writer must retain a signed additive variation in a masked bin whose nominal content is zero. This behavior is covered by `rabbit/tests/test_masked_signed_observable.py`. The card test checks the exact serialized columns. Simultaneous signed injections check all 48 masked observables and their joint covariance through the fitter.

The shift study changes only the origin of the reconstructed φ* cumulative distribution. The second fit uses φ* − π/4 modulo 2π for that lookup. It uses the same physical Collins–Soper angles for every generator weight. For a uniform φ* distribution the original four quadrants average cos(2φ*) to zero, whereas the shifted quadrants have averages ±2/π. The response and its uncertainty quantify how much of this cancellation remains with the actual cuts. The fixed-isotropy comparison floats every H_UL with H_0 = 2H_UL/3, H_1 = H_2 = 0, using the same nominal MC-statistics prescription as the full fit.

## Reproduction

Run the ROOT histmakers in the WRemnants ROOT container and the numerical stages on a SubMIT compute allocation. Source scripts and DY scale/PDF conventions are given in [the full study](upsilon_unfolding.md). For each input run the same disjoint shards as before and add `--barrel-only-absy 1.4` to both the Υ/data histmaker and the DY scan. Normalize both complete DY sets with `upsilon_dy.py normalize`. Use a separate output directory to preserve the two-category production.

Set INPUT to the new compact ROOT files, OUT to the barrel analysis directory, and GEN to the previous production directory that contains gen/gen_*.csv and metadata. Use the cms-plots environment with the checkout, rabbit and wums on PYTHONPATH for the following stages. Many steps are independent across samples.

```bash
b=scripts/studies/quarkonia/build_upsilon_barrel.py
python "$b" prepare "$INPUT" "$OUT"
for sample in pt0to8 pt8to13 pt13toInf dy2to10 dy10to50; do
    python "$b" accumulate "$INPUT" "$OUT" --sample "$sample"
done
python "$b" train "$INPUT" "$OUT"
for sample in data pt0to8 pt8to13 pt13toInf dy2to10 dy10to50; do
    python "$b" fill "$INPUT" "$OUT" --sample "$sample"
done
python "$b" combine "$INPUT" "$OUT" --gen-source "$GEN"

mkdir -p "$OUT/phi_shift"
cp "$OUT/detector_cells.npz" "$OUT/phi_shift/"
python "$b" train "$INPUT" "$OUT/phi_shift" --training-directory "$OUT" --phi-origin 0.7853981633974483
for sample in data pt0to8 pt8to13 pt13toInf dy2to10 dy10to50; do
    python "$b" fill "$INPUT" "$OUT/phi_shift" --sample "$sample"
done
python "$b" combine "$INPUT" "$OUT/phi_shift" --gen-source "$GEN"
```

Run the following in the WRemnants Rabbit environment for each of the two directories. The masked channels preserve the cross sections in pb. For the detector prediction Rabbit uses 16.806804487 fb⁻¹.

```bash
r=scripts/studies/quarkonia/setup_upsilon_masked_rabbit.py
for dir in "$OUT" "$OUT/phi_shift"; do
    python "$r" build "$dir"
    common=(--unblind --precondition --preconditionBlocks none --minimizerMethod trust-exact
            --covMode fisher --hvpBatch 16 --saveHists --noChi2 --computeHistErrors --computeHistCov
            --compositeMapping -m Select Y1S_masked -m Select Y2S_masked -m Select Y3S_masked)
    python rabbit/bin/rabbit_fit.py "$dir/upsilon_masked.hdf5" -o "$dir" -t 0 "${common[@]}" \
        --pseudoData nominalAsimov injectedAsimov --postfix asimov
    python "$r" check "$dir"
    python rabbit/bin/rabbit_fit.py "$dir/upsilon_masked.hdf5" -o "$dir" -t 0 "${common[@]}" --postfix observed
    python "$r" check "$dir" --observed
done
```

After the two diagnostics have extracted the masked outputs, run `scripts/studies/quarkonia/diagnose_upsilon_barrel.py "$OUT" --previous "$GEN"` with Python to produce the tables and azimuthal sensitivity figure.

## November 2026 data and closure checks

The 2,297,120 barrel events populate 19 detector pT bins × 10 mass bins × 4 cos θ* bins × 4 φ* bins. The smallest pT–mass cell contains 501 data events. Changing the reconstructed azimuthal origin preserves each physical pT–mass yield. Both sets of four angular quantiles were trained using all three signal slices plus both DY samples. Their median held-out cell RMS departures from a uniform 4×4 occupancy are 4.13% and 4.26%.

| Detector diagnostic, 4 truth pT bins per state | Original azimuthal origin | Origin shifted by π/4 |
|---|---:|---:|
| Fitted negative total rates (out of 12) | 10 | 0 |
| Spin matrices with a negative eigenvalue (out of 12) | 12 | 1 |
| Worst split-MC discrepancy | 31.8% | 6.1% |
| Normalized design condition number | 175 | 43 |
| Median expected absolute correlation between H_UL and H_2 | 0.9989 | 0.9578 |
| Median expected H_2 error divided by the bin’s reference H_UL | 0.588 | 0.113 |

All twelve fixed-isotropy diagnostic rates are positive with either binning. Allowing H_2 to float in the original layout permits a large interference change to compensate a change in total rate. Moving the boundaries supplies a direct azimuthal shape constraint. Per state and pT bin, the expected H_2 uncertainty improves by factors of 3.9–6.9. The shifted fit gives physical spin matrices in every bin above 20 GeV. The exception is Υ(2S), 13–20 GeV. The unconstrained central values remain diagnostic estimates. Each reported deviance describes agreement within that layout’s own partition of angular space.

The reference simulation places 10.27% of the in-domain production in 1.25 ≤ |Y_gen| < 1.4. That strip supplies only 0.0213% of the matched selected in-domain signal. The result reported for the complete |Y_gen| < 1.4 bin therefore extrapolates its rapidity distribution using the generator prior.

[Fit tables and figures](https://submit.mit.edu/~david_w/CMS/Unfolding/261130_upsilon_barrel/barrel_results.html). The cards, response, signed masked histograms and joint covariance are stored in `/ceph/submit/data/user/d/david_w/Unfolding/histmaker_results/261130_upsilon_barrel/`. The shifted results are under `phi_shift/`.

## Angular coefficient spectra and postfit covariance

Project the observed shifted-φ fit with the original card and its saved parameter covariance. Rabbit's existing `AngularCoefficients` mapping takes the three signed H_i/H_UL ratios in each masked channel. Combine it with `Select` for H_UL in one composite to retain all cross-resonance, cross-pT and rate–coefficient terms. This projection uses the existing fit minimum. The plots show the rates including the dimuon branching fraction in pb per bin, including the open ≥39 GeV bin. The postfit coefficient errors are first-order errors at the fitted point.

```bash
q=scripts/studies/quarkonia
fit="$OUT/phi_shift"
plotout="$OUT/helicity_plots"
mkdir -p "$plotout/plots"
bash "$q/project_upsilon_coefficients.sh" "$fit" "$plotout"
python "$q/export_upsilon_covariance.py" "$fit/fitresults_observed.hdf5" \
    "$plotout/fitresults_coefficients.hdf5" "$plotout/observable_covariance.hdf5"
python "$q/plot_upsilon_rabbit_spectra.py" "$plotout/fitresults_coefficients.hdf5" -o "$plotout/plots"
python "$q/plot_upsilon_covariance.py" "$plotout/observable_covariance.hdf5" "$plotout/plots"
```

Run the projection and spectrum plotter in the WRemnants Rabbit environment. The covariance plotter also runs in the cms-plots environment with the checkout and its Rabbit submodule on PYTHONPATH. The exported HDF5 uses resonance, generator pT and component order, with component varying fastest. It contains the native helicity and ratio covariances. The export validates both matrices against the stored marginal errors and checks every ratio-covariance entry against analytic propagation of the helicity covariance.

[Spectra, covariance figures and binning diagnostics](https://submit.mit.edu/~david_w/CMS/Unfolding/261130_upsilon_angular_coefficients/angular_coefficients.html).
The numerical results, axes, labeled matrix CSVs, ranked bin pairs and native mapped Rabbit result are archived in `/ceph/submit/data/user/d/david_w/Unfolding/rabbit_results/261130_upsilon_angular_coefficients/`.

## Folded detector azimuth

Use the physical reconstructed Collins–Soper azimuth, wrapped to [−π, π]. The edges in |φ*|/π are 0, ¼, ½, ¾ and 1 in each reconstructed pT–mass cell. All four signal basis functions are even under azimuthal reflection. Within each fixed azimuth band, signed cos θ* has four conditional quartiles from the combined nominal Υ and DY MC. The target of equal occupancy applies to these four polar bins within each band. Keeping the two cos θ* hemispheres distinguishable retains sensitivity to H₁. The truth weights continue to use the physical generator angles.

The following produces the folded map and refills the response from the existing barrel inputs. INPUT, OUT and GEN have the meanings in the reproduction section above.

```bash
q=scripts/studies/quarkonia
folded="$OUT/phi_folded"
python "$q/build_upsilon_barrel.py" train "$INPUT" "$folded" --training-directory "$OUT" --fold-abs-phi
for sample in data pt0to8 pt8to13 pt13toInf dy2to10 dy10to50; do
    python "$q/build_upsilon_barrel.py" fill "$INPUT" "$folded" --sample "$sample"
done
python "$q/build_upsilon_barrel.py" combine "$INPUT" "$folded" --gen-source "$GEN"
```

Run the masked card, nominal and injected Asimov closures, observed fit and checks from the Rabbit model section with `dir="$folded"`. Then export and plot the observed angular coefficients, joint matrices and binning comparison.

```bash
bash "$q/project_upsilon_coefficients.sh" "$folded" "$folded"
python "$q/plot_upsilon_rabbit_spectra.py" "$folded/fitresults_coefficients.hdf5" -o "$folded/plots"
python "$q/plot_upsilon_covariance.py" "$folded/observable_covariance.hdf5" "$folded/plots"
python "$q/plot_upsilon_folded_bins.py" "$folded"
python "$q/compare_upsilon_folded.py" "$OUT/phi_shift" "$folded"
```

In the 20–26 GeV generator bin, folding gave expected H₂ uncertainties 0.641, 0.669 and 0.641 times the shifted-bin uncertainties for Υ(1S), Υ(2S) and Υ(3S), respectively. The observed correlations of the rate with A₂ changed from 0.986, 0.983 and 0.984 to 0.963, 0.960 and 0.961. All twelve fitted spin matrices are physical at their central values. The observed deviance is 22,081 for 2,992 degrees of freedom with fixed DY and feed-in backgrounds and the nominal template statistical uncertainties.

[Folded spectra, binning and comparison](https://submit.mit.edu/~david_w/CMS/Unfolding/261130_upsilon_folded/folded_results.html). The folded angular map, per-sample fills and response are in `/ceph/submit/data/user/d/david_w/Unfolding/histmaker_results/261130_upsilon_barrel/phi_folded/`. The fit results, covariances and tables are in `/ceph/submit/data/user/d/david_w/Unfolding/rabbit_results/261130_upsilon_folded/`.

## Signed polar-angle quantile scan

The angular map supports different numbers of polar and azimuthal bins. For the scan, both finer layouts use the same four physical folded azimuth bands and the same conditional polar CDFs as the four-bin fit. For each layout the flattening order is detector pT–mass cell, signed cos θ* quantile, |φ*| band (fastest). The response HDF5 records `n_costheta_bins` and `n_phi_bins`. Existing square maps can also be read.

```bash
for n in 6 8; do
    dir="$OUT/phi_folded_c$n"
    python "$q/build_upsilon_barrel.py" train "$INPUT" "$dir" \
        --training-directory "$OUT" --fold-abs-phi --n-costheta-bins "$n"
    for sample in data pt0to8 pt8to13 pt13toInf dy2to10 dy10to50; do
        python "$q/build_upsilon_barrel.py" fill "$INPUT" "$dir" --sample "$sample"
    done
    python "$q/build_upsilon_barrel.py" combine "$INPUT" "$dir" --gen-source "$GEN"
done
```

Run the same masked Rabbit closures, observed fit, coefficient projection and per-layout plotters for each directory as for the four-bin folded measurement. The eight-bin layout can be rebinned exactly to four by adding adjacent polar bins; the six- and four-bin layouts share the two halves divided at the median.

```bash
python "$q/compare_upsilon_cos_bins.py" "$OUT/phi_folded" "$OUT/phi_folded_c6" \
    "$OUT/phi_folded_c8" --outdir "$OUT/cos_scan"
```

[Polar-bin scan, observed fits and nominal expectations](https://submit.mit.edu/~david_w/CMS/Unfolding/261130_upsilon_cos_scan/cos_scan.html).

## Expected sensitivity with six folded azimuth bands

To split each middle azimuth band in half, train the three maps with
`--fold-abs-phi --abs-phi-edges-over-pi 0 .25 .375 .5 .625 .75 1` and
`--n-costheta-bins` set to 4, 6 or 8. Use `$OUT/phi_split_c4`, `$OUT/phi_split_c6`
and `$OUT/phi_split_c8` for the maps and responses. Run the fill, combine, masked-card
build and nominal/injected Asimov steps above for each map. The expected comparison
uses the four-band Asimov fits from the preceding scans. The 190 detector cells
and all pre-FSR bin edges come from the original barrel study.

```bash
python "$q/check_upsilon_expected_power.py" "$OUT" "$OUT/phi_split_study"
python "$q/compare_upsilon_phi_asimov.py" "$OUT" "$OUT/phi_split_scan"
python "$q/report_upsilon_phi_split.py" "$OUT" "$OUT/phi_split_study/plots"
```

All six angular layouts pass ten effective total MC events per detector bin. For six
polar quantiles the minimum effective count is 48.64 and the minimum expected yield
is 10.54 at 16.8068 fb⁻¹. In the nine resonance–generator-pT bins above 20 GeV,
splitting the middle azimuth bands reduces the median expected uncertainties of
σUL, A₀, A₁ and A₂ by 17.5%, 13.1%, 3.7% and 23.5%, respectively.
[Expected fit comparison, threshold locations and bin edges](https://submit.mit.edu/~david_w/CMS/Unfolding/261201_upsilon_phi_split/expected_phi_split.html).

## Nine generator pT bins extending to zero

The 1:2 grid has seven internal truth intervals with two detector intervals each.
Its first truth bin covers 0–20 GeV with a reconstructed threshold of 13 GeV.
The final detector and truth bins both start at 47 GeV. Pass both grids to
`prepare` to keep these user-specified edges fixed. Accumulate and retrain the
six-by-six angular maps in the new detector cells before filling the response.

```bash
grid="$OUT/pt_grid_1to2"
study="$OUT/pt_grid_study"
python "$q/build_upsilon_barrel.py" prepare "$INPUT" "$grid" \
    --detector-pt-edges 13 20 21 22 23 24 25 26 27 28 30 32 35 38 42 47 inf \
    --gen-pt-edges 0 20 22 24 26 28 32 38 47 inf
for sample in pt0to8 pt8to13 pt13toInf dy2to10 dy10to50; do
    python "$q/build_upsilon_barrel.py" accumulate "$INPUT" "$grid" --sample "$sample"
done
python "$q/build_upsilon_barrel.py" train "$INPUT" "$grid" \
    --fold-abs-phi --abs-phi-edges-over-pi 0 .25 .375 .5 .625 .75 1 --n-costheta-bins 6
for sample in data pt0to8 pt8to13 pt13toInf dy2to10 dy10to50; do
    python "$q/build_upsilon_barrel.py" fill "$INPUT" "$grid" --sample "$sample"
done
python "$q/build_upsilon_barrel.py" combine "$INPUT" "$grid" --gen-source "$GEN"
```

Run the masked-card build, nominal and injected Asimov fits and closure checks
above with `dir="$grid"`. To compare with the four-truth-bin, six-azimuth-band fit:

```bash
python "$q/check_upsilon_expected_power.py" "$OUT" "$study" --layouts pt_grid_1to2
python "$q/check_upsilon_pt_migration.py" "$INPUT" "$GEN" "$study"
python "$q/compare_upsilon_pt_asimov.py" "$OUT/phi_split_c6" "$grid" "$study"
python "$q/report_upsilon_pt_grid.py" "$grid" "$study"
```

The minimum total MC effective count is 70.72 over 5,760 detector bins. The largest
absolute cross-pT correlation in the rate and angular-coefficient basis is 0.100.
For the first truth bin, 89–90% of production and 0.63–0.64% of selected signal
come from below 13 GeV. Its full rate and polarization therefore depend on the
assumed spectrum and angular composition within the bin.
[Expected fit, acceptance and migration report](https://submit.mit.edu/~david_w/CMS/Unfolding/261201_upsilon_pt_grid/expected_pt_grid.html).

## Two bins in absolute rapidity

The current reconstructed pT edges in GeV are 13, 20, 21, 22, 23, 24, 25, 26,
27, 28, 30, 32, 35, 38, 42, 48, ∞. The pre-FSR edges are 0, 20, 22, 24,
26, 28, 32, 38, 48, ∞. Both levels use |Y| edges 0, 0.55, 1.4. This split
gives 50.86% of the total expected detector yield and 48.83% of the yield at
reconstructed pT ≥ 20 GeV to the inner bin. Each |Y|–pT–mass cell has six
azimuth bins with six conditional signed polar quantiles each.

Start the two-bin run with the following grid in a fresh output directory.
Use the same accumulate, train, fill, and combine commands as in the preceding
section with the new grid. Accumulate the MC training histograms in this directory
so the angular quantiles use its own detector cells.

```bash
grid="$OUT/y48_two"
study="$OUT/y48_study"
python "$q/scan_upsilon_rapidity.py" "$INPUT" "$study"
python "$q/build_upsilon_barrel.py" prepare "$INPUT" "$grid" \
    --detector-pt-edges 13 20 21 22 23 24 25 26 27 28 30 32 35 38 42 48 inf \
    --gen-pt-edges 0 20 22 24 26 28 32 38 48 inf --abs-y-edges 0 0.55 1.4
```

Build the reference grid in `$OUT/y48_one` with the same pT edges and one |Y|
interval. Run the masked card and nominal and signed-injection Asimov fits for
both configurations. The two-rapidity masked channels have axes
`ptVGen × absYVGen × helicitySig`; the fits have 216 and 108 generator parameters.

```bash
python "$q/check_upsilon_expected_power.py" "$OUT" "$study" --layouts y48_one y48_two
python "$q/compare_upsilon_rapidity_asimov.py" "$OUT/y48_one" "$OUT/y48_two" "$study"
python "$q/report_upsilon_rapidity.py" "$OUT" "$study"
```

[Expected populations, unfolding precision and migration by rapidity](https://submit.mit.edu/~david_w/CMS/Unfolding/261201_upsilon_rapidity/expected_rapidity.html).

## Forward highPT category

The barrel intervals are 0 ≤ |Y| < 0.55 and 0.55 ≤ |Y| < 1.25.
HighPT covers 1.25 ≤ |Y| < 2.4. The pre-FSR response uses the same three
intervals. The forward category retains HLT_Dimuon13_Upsilon, at least one muon
with |η| ≥ 1.4, leading/subleading muon pT > 13/6 GeV, and dimuon pT > 13 GeV.

Use the full two-category Kalman shards in `.upsilon_kalman` for prepare,
accumulate, train and fill. The preparation options for the current configuration are

```bash
python "$q/build_upsilon_barrel.py" prepare .upsilon_kalman "$OUT/highpt_125" \
    --detector-pt-edges 13 20 21 22 23 24 25 26 27 28 30 32 35 38 42 48 inf \
    --gen-pt-edges 0 20 22 24 26 28 32 38 48 inf \
    --abs-y-edges 0 .55 1.25 2.4 --highpt-absy-min 1.25
```

Use the accumulate, train, fill and combine commands above with the new sources and directory.
The ten mass bins, six fixed azimuth bands, and six conditional signed polar quantiles give
5,760 detector bins in highPT. Produce the occupancy report and tables with
`python "$q/report_upsilon_highpt.py" "$OUT/highpt_125" "$OUT/highpt_study"`.
[HighPT expected populations and angular atlas](https://submit.mit.edu/~david_w/CMS/Unfolding/261201_upsilon_highpt/expected_highpt.html).

## Combined barrel and highPT observed unfolding

The masked card in `$OUT/highpt_125` combines 11,520 barrel and 5,760 highPT
detector bins. For each resonance the masked axes are `ptVGen × absYVGen × helicitySig`.
Run the observed branch of the masked Rabbit fit and check above once on that
card. Use the saved joint minimum and its full covariance for the angular projection.

```bash
q=scripts/studies/quarkonia
fit="$OUT/highpt_125"
study="$OUT/joint_unfolding"
bash "$q/project_upsilon_coefficients.sh" "$fit" "$study"
python "$q/plot_upsilon_rabbit_spectra.py" "$study/fitresults_coefficients.hdf5" -o "$study/plots"
python "$q/report_upsilon_joint_fit.py" "$study" "$fit"
python "$q/report_upsilon_joint_fit.py" "$study" "$fit" --report-only
```

The spectrum plotter uses the central Rabbit histogram plotter. The lower panels
show model / unfolded data for σUL and model − unfolded data for each Aᵢ. The
matrix export indexes resonance, pre-FSR pT, pre-FSR |Y| and component in that
order, with component changing fastest. The report includes the complete matrices
in both bases and their single-observable submatrices.
[Joint observed unfolding and spectra](https://submit.mit.edu/~david_w/CMS/Unfolding/261201_upsilon_joint_unfolding/joint_unfolding.html).

## 2016 post-VFP background skims and weight variations

Use `upsilon_dy.py plan` to freeze the two DY mass samples and the physical mW
background datasets from the 2016 post-VFP catalog in a new directory. An existing
manifest is reused. Each physical dataset has its own cross-section normalization.
The scan counts signed generator events over all source entries and applies
both Υ triggers to standard muons. For these unskimmed NanoAOD v9 samples the
ALCARECO emulation uses the documented global/tracker, station and track-isolation
proxy. It selects the highest-pT opposite-sign pair in the 8.5–11.4 GeV
preselection window, then applies the ordinary Υ cuts.

Run the following from the repository root. Size the Slurm concurrency limit
to available resources. The example uses two CPUs per scan worker.

```bash
out="$PWD/.upsilon_barrel/refined_bkg"
runner=scripts/studies/quarkonia/run_upsilon_background_scan.sh
export PYTHONPATH="$PWD:$PWD/wums"
"$HOME/.claude/skills/cms-plots/.venv/bin/python" scripts/histmakers/upsilon_dy.py plan "$out"
mkdir -p "$out/logs"
last=$(($(wc -l < "$out/shards.tsv")-1))
last_sample=$(($(awk '$2 == 0' "$out/shards.tsv" | wc -l)-1))
scan_job=$(sbatch --parsable -p submit -c 2 --mem=5500M -t 01:40:00 --array="0-$last%48" \
    -o "$out/logs/scan-%A_%a.log" "$runner" scan "$out")
sbatch -p submit -c 1 --mem=2500M -t 00:40:00 --array="0-$last_sample%8" \
    --dependency="afterok:$scan_job" -o "$out/logs/norm-%A_%a.log" "$runner" normalize "$out"
```

Normalization checks every frozen source file is present exactly once.
The compact event `weight` stores pb before prefiring, `prefireNom` stores
the nominal survival probability, and `systWeights` contains multiplicative
factors relative to `weight`. Each shard records the ordered variation labels.
DY at 10–50 GeV includes the large-pT scale correction in `weight`.

### Photon-induced phase space below the mW generation filter

The nominal mW photon samples require one status-1 muon of either charge with
pT above 15 GeV and |η| below 2.6. In the 5–50 GeV γγ sample the hard decay
is μ⁺μ⁻. The γq samples force a hard μ⁺μ⁻ or μν decay; their 50 GeV partonic
mass threshold applies to the complete boson–quark system. The mW requirement
does not cover the full Υ trigger selection. The matched inclusive γγ and γq
productions cover additional final states and the low-muon-pT region.

Use a separate physical source inventory for the following six skims. Apply
the same classifier to the inclusive and filtered samples of each pair.
The filtered production supplies events with the hard-process muon multiplicity
of the forced W or neutral channel and a prompt, from-hard-process status-1
muon with pT > 16 GeV and |η| < 2.5. This interior stays clear of the generation
thresholds at NanoAOD precision. The inclusive production supplies the
complement, including the other hard lepton flavors. The mW γγ sample above
50 GeV is used unchanged. Both physical components keep their full signed
sample denominators and carry independent MC statistical uncertainties.

In the Slurm recipe above, set `out="$PWD/.upsilon_barrel/refined_photon"`,
pass `--photon-stitch` to `plan`, and submit the scan array with the runner
stage `scan-photon`. Use the ordinary `normalize` stage. The resulting three
filtered shards replace the original filtered sources and three inclusive
sources are added. Each normalized shard and its report identify the assignment
in `photon_partition` and `photon_partition_version`. Compare generator
cross sections and selected yields using

```bash
"$HOME/.claude/skills/cms-plots/.venv/bin/python" \
    scripts/analysisTools/unfolding/check_upsilon_photon_stitch.py \
    .upsilon_barrel/refined_bkg .upsilon_barrel/refined_photon
```

### Combined card with background uncertainties

Build the 29 background fills against the frozen detector angular map. A
normalized stitched photon component takes precedence when the same sample key
also occurs in the default mW catalog. The combine step validates the partition
and angular-map metadata for each fill. Its baseline response supplies the
observed counts, the signal response, and the pre-FSR reference cross sections.

```bash
q=scripts/studies/quarkonia
background=.upsilon_barrel/refined_bkg
photon=.upsilon_barrel/refined_photon
baseline=.upsilon_barrel/highpt_125
fit=.upsilon_barrel/refined_full
mkdir -p "$fit"
if [[ ! -e "$fit/angular_map.hdf5" ]]; then cp "$baseline/angular_map.hdf5" "$fit/"; fi
for spec in "$background"/*_normalization.json "$photon"/*_normalization.json; do
    key=$(basename "$spec" _normalization.json)
    src=$(dirname "$spec")
    if [[ "$src" == "$background" && -f "$photon/${key}_normalization.json" ]]; then continue; fi
    python "$q/build_upsilon_barrel.py" fill "$src" "$fit" --refined --photon-complements --sample "$key"
done
python "$q/build_upsilon_barrel.py" combine "$background" "$fit" --refined --photon-complements \
    --baseline-response "$baseline/barrel_response.hdf5"
python "$q/setup_upsilon_masked_rabbit.py" build "$fit"
```

Run the card builder and observed Rabbit fit in the WRemnants Rabbit environment.
The two measured channels share 109 standard-normal nuisance coordinates. They
represent 100 common NNPDF3.1 Hessian directions, one αs variation, one
seven-point QCD scale envelope, three detector prefiring variations on v9 MC
and four background rate factors. For each reco bin, the scale endpoints are
chosen after summing the two DY mass slices. The NNPDF directions are mirrored
about the production PDF prediction. Paired shapes keep both signed endpoints.
At ±1 the rate factors multiply their nominal by the mW factor and its
reciprocal. Between endpoints the signed card uses Rabbit's additive normal
interpolation. Masked cross sections depend directly on the helicity parameters.
Their fitted covariance includes the profiled detector and background uncertainties.

The observed fit uses the same 17,280 reconstructed bins as the original joint fit.
For these v15 signal inputs the 428-file audit found no event prefiring weights or
full muon, jet and photon collections from which to recompute them. The v9 backgrounds
carry native nominal ECAL and muon prefiring and their variations. The fit uses the
production PDF centrally and applies generator PDF and scale ratios on top of the
10–50 GeV DY high-pT-scale central weight.

The updated deviance is 28,892.25 for 16,956 degrees of freedom. The fitted low-mass
DY yield is 344,063 events, compared with 451,624 prefit. Its combined prediction is
positive in all 17,280 bins. The largest absolute DY PDF pull is 5.88 prior standard
deviations. The fit, card and matrices are in
`/ceph/submit/data/user/d/david_w/Unfolding/rabbit_results/261201_upsilon_backgrounds/`.
[Updated spectra, nuisance pulls and model yields](https://submit.mit.edu/~david_w/CMS/Unfolding/261201_upsilon_backgrounds/joint_unfolding.html).

### Running electromagnetic coupling in the DY continuum

Enable `--dyVacuumPolarization` in a WRemnants histmaker to apply the bundled
SCETLib time-like continuum table to the 2–10 and 10–50 GeV MiNNLO dimuon
samples. The optional argument is a path to a replacement CSV. The weight
uses the hard dimuon invariant mass before QED showering. At 9.46 GeV it is
0.95011 relative to the fixed electromagnetic coupling at the Z mass.
The tabulated photon continuum excludes the narrow Υ resonances. Multiplying
the whole DY event by the squared photon amplitude ratio uses photon dominance
at low mass. The SCETLib neutral-current calculation weights the photon–Z
interference by one power of the amplitude ratio and leaves pure Z exchange
at its original strength. [Table definition and numerical comparison](../../../wremnants-data/data/TheoryCorrections/photon_vp_0p2to20000.md)

For the dedicated Υ histmaker, run `upsilon_dy.py plan "$src" --dy-only` and the
scan array described above. The raw DY skims record `massVlhe` from the two
oppositely charged final LHE muons. Apply the correction during normalization.
Each normalized tree carries the correction and its input event weight.
The inclusive signed generator denominator defines the luminosity scale. The
central high-pT scale factor for the 10–50 GeV sample, the production PDF,
and all detector and theory variations compose with the new weight.

The following commands reproduce the comparison in a fresh model directory
using the existing non-DY templates and angular map. Run the numerical stages
on a compute node and the observed fit on an available GPU.

```bash
q=scripts/studies/quarkonia
src=.upsilon_barrel/vp_dy
fixed=.upsilon_barrel/refined_full
fit=.upsilon_barrel/vp_model
mkdir -p "$fit"
ln -sr "$fixed/angular_map.hdf5" "$fit/"
for f in "$fixed"/fill_*.hdf5; do
    case "$f" in */fill_dy2to10.hdf5|*/fill_dy10to50.hdf5) continue ;; esac
    ln -sr "$f" "$fit/"
done
for sample in dy2to10 dy10to50; do
    python scripts/histmakers/upsilon_dy.py normalize "$sample" "$src" \
        --manifest "$src/manifest.json" --dyVacuumPolarization
    python "$q/build_upsilon_barrel.py" fill "$src" "$fit" \
        --refined --photon-complements --sample "$sample"
done
python scripts/analysisTools/unfolding/check_upsilon_dy_vp.py .upsilon_barrel/refined_bkg "$src" \
    --output "$src/event_validation.json"
python "$q/build_upsilon_barrel.py" combine "$src" "$fit" --refined --photon-complements \
    --baseline-response .upsilon_barrel/highpt_125/barrel_response.hdf5
python "$q/setup_upsilon_masked_rabbit.py" build "$fit"
bash "$q/fit_upsilon_observed.sh" "$fit" 0 8
python "$q/report_upsilon_vp.py" --before "$fixed" --after "$fit" --outdir .upsilon_barrel/vp_effects
```

In the combined observed fit the DY prediction falls from 451,624 to 429,243
events prefit and from 344,063 to 343,689 postfit. The deviance rises from
28,892.25 to 28,967.49 for 16,956 degrees of freedom. The DY αs nuisance pull
moves from +4.82 to +6.18 prior standard deviations. The change in the central
coupling accounts for about one fifth of the baseline prefit-to-postfit DY
yield difference. [Mass dependence, fitted yields and nuisance pulls](https://submit.mit.edu/~david_w/CMS/Unfolding/261201_upsilon_vp/dy_vp_summary.html)

### DY generator signs and background prefiring maps

Both DY mass slices use `std::copysign(1.,genWeight)`. Each slice uses its
inclusive cross section divided by the sum of these signs before selection.
The 10–50 GeV events also carry `MEParamWeightAltSet3[0]`. Both slices use
the SCETLib continuum correction described above. The original positive
and negative event counts fix the normalization independently of the detector
survival probability.

All 29 v9 background samples use the 2016 post-VFP mW map with the standard
Kalman kinematics of all loose muons. The ECAL survival factor and ECAL up/down
variations come from their NanoAOD branches. Detector variations and the DY
PDF, αs and scale templates are formed with this common central prescription.
The DY validation applies the same helper to just the two selected muons and
compares it with the stored nominal, the stored variations and the all-loose
muon map in both mass slices and all three rapidity intervals.

For the scan array recipe above, set `out=.upsilon_barrel/prefire_bkg`,
pass `--all-stitched` to `upsilon_dy.py plan`, and use the runner stages
`scan-map` and `normalize-map`. This includes all six photon partition
components and enables vacuum polarization for both DY samples. Fill each
sample against the same angular map. Run the following combine step after
the signal response and all 29 fills are ready.

```bash
q=scripts/studies/quarkonia
src=.upsilon_barrel/prefire_bkg
fit=.upsilon_barrel/prefire_lumi
python "$q/build_upsilon_barrel.py" combine "$src" "$fit" --refined --photon-complements \
    --baseline-response .upsilon_barrel/prefire_signal/barrel_response.hdf5
python "$q/setup_upsilon_masked_rabbit.py" build "$fit"
bash "$q/fit_upsilon_observed.sh" "$fit" 0 4 1e-5
python scripts/analysisTools/unfolding/validate_upsilon_muon_prefiring.py \
    .upsilon_barrel/vp_dy "$fit/dy_map_validation.json"
python "$q/report_upsilon_prefiring_lumi.py" \
    --signal-validation .upsilon_barrel/prefire_signal/signal_prefiring_validation.json
```

### Luminosity and the muon-prefiring response

The 2016 post-VFP mW luminosity uncertainty is a single unit-Gaussian
parameter named `lumi`. Its yield factors at +1 and −1 standard deviation
are 1.012 and 1/1.012. It is shared across both measured trigger channels,
all rapidity bins, the three Υ signals, feed-in and all backgrounds.
The card takes the era-dependent value from `Datagroups.lumi_uncertainties`
and evaluates the factor as `1.012**lumi`. The masked spectra carry units
of pb. The luminosity dependence of the fitted cross sections is propagated
via the simultaneous likelihood and its covariance.

For each measured bin the prediction before bin-by-bin MC statistics is

```text
L_nominal × 1.012^lumi × [Σ_h H_h (R_h + Σ_q ΔR_hq(θ_q)) + B(θ)].
```

Here `h` indexes all floated pre-FSR helicity bins and `q` indexes the
muon-prefiring map variations. Their reconstructed response differences
use Rabbit's smooth asymmetric template interpolation. Each change of
efficiency acts on the floated helicities, including both signed
interference components. Luminosity multiplies this complete prediction,
including varied backgrounds. The nominal detector exposure is
16.806804487 fb⁻¹. The masked channels publish the physical `H_h` at each
point of the fit. The scale and response products are recorded in the
card's `hmeasured_response` group. The analytical one-bin test in
`rabbit/tests/test_measured_response.py` checks the detector and masked
spectra, mixed derivatives, and unfolded variance after profiling
luminosity, prefiring and BB-lite MC statistics.

In the combined observed fit the luminosity nuisance is +2.758 ± 0.880
in units of its prior width, corresponding to a fitted exposure factor
of 1.03344. Conditioning the postfit Gaussian covariance on luminosity gives
an uncertainty component of `abs(Cov(H,lumi))/sigma_lumi` for each rate.
For the 81 unfolded unpolarized cross sections this component has a median
of 1.04% of the fitted rate and a range of 0.90–1.16%. The reconstructed
signal predictions made directly from the original physical response and
all shifted helicities agree with the fitted model within 1.5×10⁻¹¹ events
per bin and resonance.

### Rebuilding the ALCARECO muon-prefiring response

Run the signal histmaker with `--muon-prefiring-map` on the three physical
Pythia slices. Each selected v15 event supplies the two Kalman track momenta,
directions and charges. The calculation treats both tracks as loose muons
because this ALCARECO collection omits the loose-ID bit. Generator-only rows
receive unit detector weight. The post-VFP mW helper applies the survival
factor for each muon and its eleven |η|-region statistical variations, the
additional hotspot variation, and the shared ±11% plateau variation. The
calculation uses the original signal generator weights, stitching factors and
dimuon branching fractions.

Set `SIG` to a fresh output directory and `PREVIOUS` to the unrefined signal
model with the identical detector binning (here `.upsilon_barrel/highpt_125`).
Use the ROOT container with this checkout, narf and wums on `PYTHONPATH` for
the scan. Use the cms-plots environment with the checkout and wums on
`PYTHONPATH` for the response. Individual signal shards and fills can run in
parallel on compute allocations.

```bash
mkdir -p "$SIG/inputs"
ln -sr "$PREVIOUS/angular_map.hdf5" "$SIG/"
ln -sr "$PREVIOUS"/fill_{data,dy2to10,dy10to50}.hdf5 "$SIG/"
for sample in pt0to8 pt8to13 pt13toInf; do
    case "$sample" in pt0to8) n=2 ;; pt8to13) n=6 ;; pt13toInf) n=20 ;; esac
    for (( i=0; i<n; i++ )); do
        python scripts/histmakers/upsilon_unfolding.py "$sample" "$SIG/inputs" \
            --muon-prefiring-map --shard "$i" --shards "$n" --threads 2
    done
    python scripts/studies/quarkonia/build_upsilon_barrel.py fill "$SIG/inputs" "$SIG" --sample "$sample"
done
python scripts/studies/quarkonia/build_upsilon_barrel.py combine .upsilon_kalman "$SIG"
python scripts/analysisTools/unfolding/check_upsilon_prefiring_response.py "$SIG" "$SIG/inputs" \
    "$PREVIOUS/barrel_response.hdf5" .upsilon_barrel/vp_model/barrel_observed.hdf5 \
    --output "$SIG/signal_prefiring_validation.json"
```

The signal response applies the survival weights to the reconstructed term,
including matched feed-in, while the unconditional pre-FSR spectra remain in
physical cross-section units. The nominal MC statistical variances use squared
detector weights. The signed response differences in
`signal_prefiring_response_per_pb` have axes resonance, generator pT, generator
|Y|, helicity, reconstructed bin. At arbitrary helicity cross sections (H),
the expected change in signal counts for a unit nuisance shift is the
luminosity times the contraction of (H) with the corresponding response
difference. The event-level check verifies all 26 endpoints at the helicities
from the preceding fit and separately checks feed-in, nominal bin variances,
and closure to the unweighted signal response.

### Transferring the unfolded spectrum to single-muon-triggered dimuons

The 2016 post-VFP `mz_dilepton.py --upsilonUnfolded [JSON]` option applies the
observed masked-channel result to the three dedicated `MuFilterPt20` Υ
productions. Each event uses the decaying resonance's pre-FSR
`(pT, |Y|, cosθ*, φ*)`. The angles use the negative muon in the Collins–Soper
frame, with the beam direction signed by the parent rapidity, as in the
unfolding. In each generator cell the weight is

```text
(3/4) × (H_UL P_UL + H_0 P_0 + H_1 P_1 + H_2 P_2) / σ_source
```

Here `H_i = H_UL A_i` for the three angular coefficients. The denominator is
the **unfiltered**, angle-integrated dimuon cross section of the corresponding
dedicated production. Its isotropic decay gives `A0 = 2/3`, `A1 = A2 = 0`.
The original filtered cross sections of 183.7, 31.41 and 42.96 pb supply the
absolute sample normalization. These values already contain the dimuon
branching fraction. The spectrum weight replaces the previous three constant
literature factors. Generator `|Y| ≥ 2.4` and events without a unique
usable target decay receive weight one.

Run the native reference generation on an allocated compute node from the
WRemnants checkout. The example uses eight generator workers. The production
used Pythia 8.240 in CMSSW_10_6_30_patch1 with the three private GEN cards,
including their separate feed-down settings. It samples seven disjoint
hard-scattering intervals with four seeds and 25,000 events each. Generate
the cards in a Python 3.9+ environment, run Pythia in EL7, and export with
the WRemnants Python environment including NumPy and h5py.

```bash
q=scripts/studies/quarkonia
ref=.upsilon_mz_reweight/reference
fit=.upsilon_barrel/prefire_lumi/barrel_observed.hdf5
payload=wremnants-data/data/reweighting/upsilon_prefsr_2016postVFP.json
python "$q/export_upsilon_reweighting.py" prepare "$ref" /work/submit/lavezzo/261117_onia_production/prod/cfg
/cvmfs/cms.cern.ch/common/cmssw-el7 -B /work/submit,/home/submit -- bash "$q/run_upsilon_source_reference.sh" "$ref" 8 25000 4
python "$q/export_upsilon_reweighting.py" export "$ref" "$fit" "$payload"
```

The exporter calibrates the `pTHat ≥ 8 GeV` strata to the catalog cross
section divided by the measured production filter efficiency. It extends
the first generator bin down to `pTHat = 0` to cover the inclusive unfolded
`0 ≤ pT < 20 GeV` domain. Across the three rapidity bins, 78–79%, 67–69%
and 64–66% of the respective first-bin source rates come from `pTHat < 8 GeV`.
Transferring that inclusive result to events passing the single-muon trigger
uses the simulated shape within the bin. The JSON includes the
`81 × 81` finite-generator-statistics covariance `source_covariance_pb2` in
C order `[resonance, pT, |Y|]`, conditional on the catalog rates and filter
efficiencies. The corresponding fit covariance is
`helicity_covariance_pb2` in the observed HDF5, with helicity varying fastest.

The independent NanoAOD audit counts the pre-FSR daughters actually stored
in all 41 original files. Its interior control requires `|Y| < 2.4` and at
least one Born muon with `pT > 28 GeV` and `|η| < 2.25`. The NanoAOD to
unfiltered-reference ratios are 0.994, 0.988 and 0.986 for the three states.
Run the audit and historical dimuon validation in the WRemnants ROOT
environment with `source setup.sh` and access to the archived inputs.

```bash
audit=.upsilon_mz_reweight/nano_source_audit.json
v=.upsilon_mz_validation
python "$q/check_upsilon_singlemu_source.py" "$audit" --threads 8
python "$q/validate_unfolded_mz.py" prepare --directory "$v"
python "$q/validate_unfolded_mz.py" run --directory "$v" --family dy --workers 1 --threads 8
python "$q/validate_unfolded_mz.py" run --directory "$v" --family upsilon --payload "$payload" --workers 1 --threads 8
python "$q/validate_unfolded_mz.py" merge --directory "$v" --payload "$payload"
python "$q/report_mz_unfolded_upsilon.py" --after "$v/corrected.hdf5" --fit "$fit" --payload "$payload" --nano-audit "$audit" --outdir "$v/plots"
```

The validation repeats the archived 2–20 GeV single-muon-trigger selection.
It uses `--dyVacuumPolarization` on the 2–10 and 10–50 GeV dimuon DY samples
and `--mllRegionsCorrectionControl` to book the original spectra and Υ
helicity derivatives. The report compares absolute reconstructed yields and
the three resonance-window projections in dimuon pT, rapidity and cosθ*.
It propagates the unfolded and generator-reference covariances and detector
MC statistics. The transfer here applies to the dimuon validation.

### Joint pre-FSR DY and Υ unfolding

The continuum uses one bin in the generated dimuon mass, **8 ≤ m < 12 GeV**,
the nine resonance pT intervals with edges 0, 20, 22, 24, 26, 28, 32, 38,
48 GeV and infinity, and the three |Y| intervals with edges 0, 0.55, 1.25
and 2.4. The reconstructed mass range remains 8.8–10.8 GeV. Each of the 27
DY truth cells has free H_UL, H₀, H₁ and H₂, in pb. The detector channel has
17,280 bins and the fit has four masked generator channels.

The low-mass MiNNLO production uses an underlying-Born pT cut of 10 GeV for
the 2–10 GeV mass slice. Its first 0–20 GeV pre-FSR truth bin measures the
cross section supported by this production. Underlying-Born pT and pre-FSR
dimuon pT can differ after recoil. An inclusive DY measurement extending to
zero throughout 8–12 GeV would require additional generator coverage or an
explicit extrapolation. Both inclusive production denominators remain the
sum of generator signs before selection. The 10–50 GeV sample additionally
uses its central large-pT-scale factor. Both samples use their production PDF
and the SCETLib vacuum-polarization factor evaluated at the hard LHE dimuon
mass.

The truth pair uses the WRemnants pre-FSR convention and the negative muon in
the Collins–Soper frame. Generator moments are filled before detector
selection or prefiring. Both DY mass slices contribute to the same masked
channel. A selected event from an in-domain generated pair belongs to the
response even when its reconstructed muons fail truth matching. The response
file records these events separately for auditing. Selected events outside
the generated mass or rapidity domain, or without identifiable truth, enter
DYFeedIn.

Let H⁰ be all nine cross-section moments of the unconditional MC in a truth
cell, including the parity-odd and sine terms, and P the corresponding
Collins–Soper polynomials. An in-domain event's derivative with respect to
each of the four measured H is Pᵢ / (P · H⁰). The four event-weight
deformations are additive around the nominal event weight. This centers the
detector response on the simulated yield, retaining its fixed higher
moments and within-cell correlations. The generator checks integrate these
derivatives against all nine dual angular projectors. The file records the
signed-MC closure and its independent-shard statistical error, as well as the
minimum angular density in each cell.

For each PDF, αs or scale direction, the in-domain detector variation
subtracts R · δH_gen from its original detector-level yield shift. This
conditions its first-order acceptance and shape effects on the floated
helicity cross sections. At the correspondingly shifted H it recovers the
original theory variation. The fixed feed-in keeps its full theory effect.
The seven-point scale envelope chooses a common endpoint per reco bin after
summing the two conditional processes. ECAL and mapped muon prefiring keep
their detector yield changes and mixed derivatives of the response with H.
The baseline's common luminosity uncertainty applies throughout.

Start from the frozen mapped-prefiring DY skims and previous detector
response. Run the truth scan on allocated SubMIT workers. The published
inputs have 88 low-mass and 223 high-mass shards. For example, the following
array command requests at most 40 simultaneous six-core workers; adjust to
current availability. The same script accepts a single compact filename,
such as `dy10to50_000of223.root`, for interactive or batch execution.
Run the remaining stages after all 311 truth files have their JSON completion
record.

```bash
q=scripts/studies/quarkonia
fit=.upsilon_barrel/dy_unfolded
base=.upsilon_barrel/prefire_lumi
mkdir -p "$fit/logs" "$fit/truth"
sbatch --partition=submit --array=0-310%40 --cpus-per-task=6 --mem=6G \
    --time=01:30:00 --output="$fit/logs/truth_%A_%a.log" "$q/run_upsilon_dy_truth.sh"
python "$q/build_upsilon_dy_response.py" --truth "$fit/truth" --output "$fit/dy_response.hdf5"
python "$q/setup_upsilon_masked_rabbit.py" build "$fit" \
    --baseline "$base/barrel_response.hdf5" --dy-response "$fit/dy_response.hdf5"
bash "$q/fit_upsilon_observed.sh" "$fit" "$GPU" 4 1e-5 asimov
bash "$q/fit_upsilon_observed.sh" "$fit" "$GPU" 4 1e-5 observed
```

Use a free GPU for each fit. The Asimov stage checks the nominal and a signed
helicity injection. The observed stage writes `barrel_observed.hdf5` with
the masked H and full covariance. In the GPU-enabled WRemnants environment,
project the saved fit to σ_UL and Aᵢ and plot from the saved covariance.

```bash
spectra=.upsilon_barrel/dy_unfolded_spectra
bash "$q/project_upsilon_coefficients.sh" "$fit" "$spectra"
python "$q/plot_upsilon_rabbit_spectra.py" "$spectra/fitresults_coefficients.hdf5" -o "$spectra/plots"
diagnostics=.upsilon_dy_joint/diagnostics
for mode in fisher postfit; do
    python "$q/check_upsilon_dy_sensitivity.py" "$mode" --fit "$fit" --outdir "$diagnostics"
done
python "$q/report_upsilon_dy_fit.py" "$fit" "$spectra" --diagnostics "$diagnostics"
```

The full generator scan found a pre-FSR pair in all 1,213,575,224 inputs.
The production-supported reference rate summed over rapidity is 1,276.406 pb
in the first pT bin and 89.557 pb at pT ≥ 20 GeV. The selected DY domain
contributes 25.25874 pb, including 0.01407 pb with unmatched reco muons.
Feed-in contributes 0.28038 pb, with 0.25261 pb from generated masses of at
least 12 GeV. The minimum of the nominal angular density on a fine
sphere grid is 0.7651 relative to isotropic. The largest empirical generator
derivative departure from its target is 0.00625 ± 0.00210 absolute across
972 tested entries. Generator angular quadrature gives the identity for the
four free components to floating-point precision. The new in-domain and
feed-in components reproduce the previous detector DY prediction, sum of
squared weights and all unconditioned nuisance shifts in every reco bin.

### Standard Kalman dimuon mass calibration

The ALCARECO response uses nine measured regions in reconstructed
`abs(Y)` (edges 0, 0.55, 1.25, 2.4) and dimuon pT (edges 13, 20, 32 GeV
and infinity). For a simulated matched Υ of state s and pole mass Mₛ,
the corrected reconstructed mass is Mₛ(1 + δ) + r(m − Mₛ). The signed
fractional offset δ and width ratio r describe the effective dimuon line
shape, including the simulated radiative tail. The transfer to a different
muon definition, a continuum process or individual track momenta would
require its own calibration.

The central fit uses the 1S peak in 4 MeV bins between 9.20 and 9.72 GeV.
It conditions on the observed count in each part of the 200 MeV mass bins
within a calibration region. Detector angular bins and the finer detector
pT bins are pooled. A positive linear continuum floats with the signal shape.
The low bit of the event hash assigns the data and three simulated Υ slices
to two disjoint folds. Fold zero supplies the estimates. Fold one supplies
the spectra for the fixed-calibration tests and independent shape estimates.
The stored 18 × 18 covariance includes profiled data statistics, a 12-block
delete-one MC jackknife, and coherent shifts from a narrower mass window and
a quadratic continuum. The two additional nuisances allow the 2S and 3S
responses to move separately toward their own training-fold estimates.
The forward 20–32 GeV holdout discrepancy motivated these two directions.
The directions and their amplitudes are computed entirely on fold zero.

From the repository root, use the CMS plotting environment with
`PYTHONPATH=.:wums` for the calibration and event-based response, and the
WRemnants Rabbit environment for the card and likelihood. Run the ROOT reads
and fits on an allocated or load-checked compute host.

```bash
q=scripts/studies/quarkonia
cal=.upsilon_dy_joint/calibration
raw=.upsilon_barrel/prefire_signal/inputs
base=.upsilon_barrel/dy_unfolded
fit=.upsilon_barrel/kalman_calibrated
grid=.upsilon_barrel/highpt_125/angular_map.hdf5
python "$q/calibrate_upsilon_mass_response.py" collect --data .upsilon_kalman --mc "$raw" --output "$cal/fine_mass_inputs.npz"
python "$q/calibrate_upsilon_mass_response.py" fit --input "$cal/fine_mass_inputs.npz" --output "$cal/kalman_mass_response.json"
python "$q/plot_upsilon_mass_calibration.py" "$cal/kalman_mass_response.json" "$cal/plots"
sbatch -p submit -c2 --mem=5G -t 00:50:00 --array=0-27%6 \
    "$q/run_upsilon_mass_sidebands.sh" "$raw" "$fit/sidebands"
```

The sideband pass reads selected tracks in the upstream ALCARECO mass
window that can migrate into the 8.8–10.8 GeV unfolding. After the signal
and sideband shards are complete, rebuild the mass response, angular bin
assignments and shifted signal templates.

```bash
python "$q/apply_upsilon_mass_response.py" --baseline "$base/barrel_response.hdf5" \
    --angular-map "$grid" --source "$raw" --sidebands "$fit/sidebands" \
    --calibration "$cal/kalman_mass_response.json" --output "$fit/barrel_response.hdf5"
python "$q/setup_upsilon_masked_rabbit.py" build "$fit"
bash "$q/fit_upsilon_observed.sh" "$fit" "$GPU" 8 1e-5 asimov
bash "$q/fit_upsilon_observed.sh" "$fit" "$GPU" 8 1e-5 observed
```

The control comparison uses only fold-one data and half the integrated
luminosity. The detector prediction in the joint Rabbit comparison retains
all simulated events with the reduced exposure. The separate fine-mass test
uses fold one for both data and MC.

```bash
for tag in baseline calibrated; do
    source_fit=$base
    if [[ $tag == calibrated ]]; then source_fit=$fit; fi
    fold=.upsilon_barrel/kalman_holdout_$tag
    python "$q/prepare_upsilon_validation_fold.py" "$source_fit/barrel_response.hdf5" "$fold" \
        --fold-counts "$cal/observed_hash_folds.npy"
    python "$q/setup_upsilon_masked_rabbit.py" build "$fold"
    bash "$q/fit_upsilon_observed.sh" "$fold" "$GPU" 8 1e-5 observed
done
python "$q/summarize_upsilon_calibration_fit.py" "$base" "$fit" "$cal/full_fit_comparison.json" --evaluate-central
python "$q/summarize_upsilon_calibration_fit.py" .upsilon_barrel/kalman_holdout_baseline \
    .upsilon_barrel/kalman_holdout_calibrated "$cal/holdout_fit_comparison.json" --evaluate-central
```

The calibration described here uses the pre-`Muon_highPurity` compact
samples. When that track-quality requirement enters production, rerun the
calibration using the new data and MC compact files, the corresponding
sidebands, angular map and baseline fit. Recompute the fold counts in a
fresh output directory. A track-level study can independently constrain the
momentum response versus muon charge, pT and η using the Kalman tracks in
the NanoAOD. The high-purity track study uses a ten-parameter momentum
response trained on Υ(1S). To test its transfer to Υ(2S) and Υ(3S), run
the following on a compute allocation with the Kalman leg skims and exact
event-level calibration payload in the same directory. The test selects hash
fold one, integrates over pT in each of the three rapidity bins, and keeps the
original pairs and category assignment when recalculating their mass.

```bash
tracks=.upsilon_barrel/kalman_tracks
python "$q/check_upsilon_track_transfer.py" "$tracks" \
    --output "$tracks/heldout_excited_transfer.json"
```
