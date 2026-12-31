# Simultaneous pre-FSR Υ(1S), Υ(2S), Υ(3S) inputs

The standard-muon selection and MC-trained detector binning meet the data occupancy requirement. The 75-parameter Rabbit fit recovers simultaneous injections on Asimov data. On MuOnia data the fixed-background model gives a saturated deviance of 28,319 for 6,325 degrees of freedom. Nine of 21 fitted rates are negative, including every forward rate below 39.5 GeV. Sixteen of 21 regions have a negative eigenvalue of the spin density matrix. The observed solution is unsuitable for correcting the single-muon sample. The full conditional response and unfiltered generator templates are available for further modeling.

The measurement coordinates are the resonance, boson transverse momentum and absolute rapidity, and three polarization coefficients in the Collins–Soper frame. The two detector channels use the standard Kalman muon collection in 2016 post-VFP MuOnia and full simulation. Candidate routing follows [Arne Reimers’ selection, slide 9](https://indico.cern.ch/event/1754593/contributions/7374230/attachments/3384443/6078782/261118_acr_mz_Y.pdf).

| Requirement | Barrel | High pT |
|---|---|---|
| Muons | Opposite charges, each 1 < pT < 100 GeV and abs(η) < 2.4 | Same |
| Dimuon mass | 8.8 < m < 10.8 GeV | Same |
| Geometry | Both abs(η) < 1.4, abs(Y) < 1.25, abs(Δη) < 1.8 | At least one abs(η) ≥ 1.4 |
| Transverse momentum | Dimuon pT ≥ 13 GeV | Dimuon pT > 13 GeV, leading muon pT > 13 GeV, subleading > 6 GeV |
| Trigger | HLT_Dimuon8_Upsilon_Barrel | HLT_Dimuon13_Upsilon |

Each selected event contributes one pair. Data use the 2016 Legacy certification. The v15 TkAlUpsilonMuMu skim provides the two muons. The histmaker reads Muon_pt, Muon_eta, Muon_phi and Muon_charge for every process. The [previous pilot](https://submit.mit.edu/~david_w/CMS/Unfolding/261130_upsilon/) used CVH momenta and a lower barrel threshold.

## Samples and weights

The three Υ production slices cover disjoint generator-filter intervals. All three enter the detector prediction, including migrations across 13 GeV. The removed 8–13 GeV interval is a measurement bin. Arne’s filter-adjusted cross sections divided by generator weight sums before ALCARECO skimming are recorded in wremnants/upsilon_samples.py. Each state carries its physical dimuon branching fraction (0.0248, 0.0193, 0.0218). The spectra and angular maps use truth-matched signal, including feed-in from outside the proposed truth domain. The ROOT shards retain unmatched candidates for study.

The NanoV9 post-VFP DY 2–10 GeV sample was generated with a 10 GeV Born-pT threshold and large-pT scales. DY 10–50 GeV uses MEParamWeightAltSet3[0] for the matching scale choice. Each sample keeps its production PDF. The normalization uses the standard WRemnants cross section and the sum of generator-weight signs over the full production. The signed event weights include no additional PDF or theory reweighting. Raw MC projections use 16.806804487 fb⁻¹, obtained by intersecting the 27 MuOnia LuminosityBlocks trees with the certification and summing WRemnants bylsoutput.csv over the 92,572 unique certified sections. Both HLT paths were unprescaled.

The unskimmed v9 DY muons need a proxy for the upstream v15 ALCARECO selection. We require global and tracker muons, pT > 3 GeV, abs(η) < 2.5, at least one matched station, and tuneP-converted track isolation below 0.3. We choose the highest-vector-pT opposite-charge pair in 8.5–11.4 GeV before the common selection. The actual v15 skim uses full detector R03 isolation, track quality and match-count information. These differences can affect the continuum normalization and shapes.

## Binning and angular response

The occupancy scan uses data counts in each category, signed rapidity and 200 MeV mass bin, requiring at least 501 events per cell. The 13–20 GeV interval is a control bin. Above 20 GeV the pT scan uses a 0.5 GeV grid and merges the open-ended tail. Detector pT edges depend on rapidity and category. The final mass edges, ordered cells and counts are in detector_cells.npz and plots/quantile_cells.csv.

Within each cell the 2D map takes the marginal CDF of φ* and the conditional CDF of cos θ* within each φ* quantile. Its inputs are the three Υ slices and both DY samples in pb. The implementation shares the WRemnants fractional-bin projection routine. It enforces monotone CDFs for signed-weight projections and stores the resulting lookup, including interpolation, in angular_map.hdf5. An event-hash half-split measures out-of-sample flatness before refitting the lookup on all MC. The final binning has four quantiles on each angular axis. The 501-event lower bound applies before the angular subdivision.

Truth cells have pT ≥ 13 GeV and abs(Y) < 2.4. The region with abs(Y) < 1.25 follows the barrel pT edges. The rest follows the forward high-pT channel. The stored Υ supplies pT and rapidity. The negative muon defines the Collins–Soper angles with the beam axis signed by the boson longitudinal momentum. The pre-FSR pair uses the PHOTOS status-746 daughters when present and the original stable pair otherwise, transported to the parent with the WRemnants helper.

All three GEN fragments (SMP-RunIISummer20UL16GEN-00025, -00026 and -00027) force direct dimuon decays. The Pythia 8.240 particle table uses the default two-body phase-space decay for each. Thus the pre-FSR angular density at fixed state, pT and Y is 1/(4π) per dcosθ dφ. The normalized [parity-conserving polarization parameterization](https://cms-results.web.cern.ch/cms-results/public-results/publications/BPH-11-023/index.html) gives the following linearized event weights in column order.

```text
1
cos²θ − 1/3
(1 − cos²θ) cos(2φ)
sin(2θ) cos(φ)
```

The detector applies acceptance and migration to each column. The analytic integrals over the full angular range are 1, 0, 0, 0. The cell populations require a separate production spectrum. The standalone Pythia driver reproduces the generator release and CP5 settings before PHOTOS, the stable-muon generator filter and ALCARECO. Seven independent hard-pT slices, each with four replicas, provide an estimate of σ × BR and its MC integration covariance. This prior supplies the absolute denominator for the selected response. The data likelihood can vary the yields and polarizations.

## Reproduction

Use a SubMIT compute allocation. Set OUT to a shared output directory. Run the ROOT stages in the WRemnants container (wmassdevrolling:v53) with the checkout and wums on PYTHONPATH. Use the cms-plots environment for histogramming and plotting. The commands below describe the full inputs. In production, parallelize each ROOT scan using disjoint zero-based --shard J --shards N indices and wait for all shards before normalization. The response split diagnostic requires at least two shards per signal slice.

```bash
for sample in data pt0to8 pt8to13 pt13toInf; do
    python3 scripts/histmakers/upsilon_unfolding.py "$sample" "$OUT" --threads 2
done
for sample in dy2to10 dy10to50; do
    python3 scripts/histmakers/upsilon_dy.py scan "$sample" "$OUT" --threads 2
    python3 scripts/histmakers/upsilon_dy.py normalize "$sample" "$OUT"
done
python scripts/analysisTools/unfolding/check_upsilon_shards.py "$OUT" --output "$OUT/verification.json"
q=scripts/studies/quarkonia/build_upsilon_quantiles.py
python "$q" "$OUT" prepare
for sample in pt0to8 pt8to13 pt13toInf dy2to10 dy10to50; do
    python "$q" "$OUT" accumulate "$sample"
done
python "$q" "$OUT" finalize
python scripts/studies/quarkonia/make_upsilon_quantile_templates.py "$OUT"
python scripts/analysisTools/unfolding/check_upsilon_response.py "$OUT/templates_quantiles.hdf5" "$OUT/response_quantiles.json"
python "$q" "$OUT" check-events
```

Build the unfiltered reference in CMSSW_10_6_30_patch1 using the CERN EL7 wrapper. Pass absolute paths and create the output directory first. Each run task uses its own seed.

```bash
mkdir -p "$OUT/gen"
driver="$PWD/scripts/studies/quarkonia/run_upsilon_prefsr.sh"
/cvmfs/cms.cern.ch/common/cmssw-el7 --command-to-run bash "$driver" build "$OUT/gen"
for task in {0..27}; do
    /cvmfs/cms.cern.ch/common/cmssw-el7 --command-to-run bash "$driver" run "$OUT/gen" "$task" 8000
done
python scripts/studies/quarkonia/make_upsilon_generator_templates.py "$OUT"
```

## Output conventions

templates_quantiles.hdf5 embeds the frozen detector lookup and truth grid. Each group under shards carries sparse reco_index, truth_index, sumw and sumw2 arrays. Data are in events and MC in pb. The detector index flattens (cell, cosθ quantile, φ quantile). Truth index 0 denotes data or DY, 1–3 denote matched signal outside the truth grid, and active signal starts at 4. The matched_migration axes are state, generator cell and reconstructed kinematics grouped onto the same truth grid, with index zero for out of domain. response_quantiles.json reports the rank and the worst split-shard disagreement for the full rate and spin design matrix.

generator_templates.hdf5 contains the analytic angular integrals in unit_angular_integrals, the production prior in sigma_times_BR_pb, its replica-based covariance in mc_covariance_pb2, and the product in unconditional_templates_pb.

After both template files exist, run `python scripts/studies/quarkonia/normalize_upsilon_response.py "$OUT"`. The resulting response_per_pb.hdf5 maps the truth-cell cross sections times branching fractions in pb to the selected yield in pb. Multiply each rate or spin response by the corresponding cell cross section, add the fixed DY and out-of-domain backgrounds, then multiply by luminosity. The file includes data counts, the independent prior covariance, efficiencies, and matched-signal stability and purity. The archived shard sumw2 arrays are the inputs for the selected-template MC uncertainties.

## November 2026 Kalman production

There are 2,845,818 candidates in the measurement at or above 13 GeV, including 1,308,849 at or above 20 GeV. The ten mass bins span 8.8–10.8 GeV. Above the 13–20 GeV control interval the following pT edges pass the 501-event test in every signed-Y/mass cell.

| Reconstructed region | pT edges in GeV above the control interval |
|---|---|
| Barrel, abs(Y) < 1.25 | 20, 21, 22.5, 24, 26, 28, 30.5, 34, 39, ∞ |
| High-pT, abs(Y) < 1.4 | 20, 27, ∞ |
| High-pT, 1.4 ≤ abs(Y) < 2.4 | 20, 22.5, 24.5, 27, 29.5, 33.5, 39.5, ∞ |

Actual lookup on the signed MC sample gives a median 0.33% cell RMS departure from a flat 4×4 histogram and a worst cell RMS of 1.64%. Independent held-out MC gives 4.72% median and 15.75% worst. Data give 8.26% median and at least 15 events per angular bin. The independent 224,000-event generator sample gives 664,934 pb for the unfiltered production cross section. Both sides of the efficiency ratio use the common 658,100 pb McM normalization. The largest of the nine generator angular moment pulls relative to isotropy has magnitude 2.05.

| Channel | Data ≥13 GeV | Nominal signal + DY | Data ≥20 GeV | Nominal signal + DY ≥20 GeV |
|---|---:|---:|---:|---:|
| Barrel | 2,296,913 | 2,687,384 | 824,678 | 1,261,827 |
| High pT | 548,905 | 732,050 | 484,171 | 668,911 |

The nominal comparison uses raw MC efficiencies and the generator state mixture. DY supplies 27.65 pb in both categories combined. The MC exceeds the data by 53% in the barrel and 38% in the high-pT channel above 20 GeV.

### Selected generator binning and likelihood

The scan tests 65,536 designs formed by merging neighboring pT bins, sharing polarization across finer rate bins, or extending the first forward polarization group across 20 GeV. It compares the signed signal derivatives from two disjoint MC shard sets in the metric of the full detector prediction. The reported split is the largest half-difference divided by the total response, after exposure balancing, along any linear combination of parameters. The same split enters the bin choice and its reported diagnostic.

| Truth abs(Y) | σ × BR pT edges [GeV] | Polarization pT edges [GeV] |
|---|---|---|
| 0–1.25 | 13, 20, 26, 39, ∞ | 13, 20, 26, 39, ∞ |
| 1.25–2.4 | 13, 20, 39.5, ∞ | 13, 39.5, ∞ |

Each state has seven rates and three polarization coefficients in each of six cells, giving 75 parameters. The worst split decreases from 0.921 for the 216-parameter fine grid to 0.310. A 111-parameter alternative reaches 0.472. Independent polarization in the forward control interval and the first signal interval gives a floor of 0.646. The selected binning shares their linearized polarization amplitudes at the isotropic reference and fixes the internal rate proportions of each merged bin to the unconditional prior.

Run `python scripts/analysisTools/unfolding/scan_upsilon_truth.py "$OUT" --workers N` with one BLAS thread per allocated worker, then `python scripts/studies/quarkonia/setup_upsilon_rabbit.py build "$OUT"` in the WRemnants Rabbit environment. The setup script includes the fit and closure commands. The card uses all 6,400 detector bins and nominal MC statistical uncertainties. The fitted rate and polarization variations use unconstrained parameters with linear interpolation. DY and out-of-domain signal are fixed processes. The nominal and shifted Asimov spectra exercise the rate and spin responses through the same likelihood as data.

For the corrected exposure, the largest shifted-Asimov difference from injection was 1.5 × 10⁻⁹ of its fitted standard error. The observed data contribute 19,615 units of deviance in the barrel and 8,704 in the high-pT category. The optimizer stopped with status 2 at EDM 3 × 10⁻²⁵ and a positive-definite fitted covariance. Each of the 6,400 reconstructed expectations is positive. The unphysical rates and spin matrices arise in the unfolding to truth. The fit includes nominal MC statistics. Background modeling, detector efficiencies and the mass response need validation before extracting a data correction.

The full normalized shards, training histograms, lookup tables, generator prior, selected response, Rabbit card and diagnostic fit results are archived at `/ceph/submit/data/user/d/david_w/Unfolding/histmaker_results/261130_upsilon_kalman/`. The browser serves the [figures and validation tables](https://submit.mit.edu/~david_w/CMS/Unfolding/261130_upsilon_kalman/).
