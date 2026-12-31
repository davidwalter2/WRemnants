# Masked quarkonium fits

Start in the WRemnants checkout with the pinned Rabbit, narf and wums submodules
in the W mass analysis environment. Use a fresh fit directory for each response
and model. Choose an available GPU or run on CPU. The launchers refuse to
overwrite existing fit results.

The commands below assume that `J` and `Y` are fit directories containing the
prepared response files and that `PLOTS` points to the desired figure directory.
Set `PLOTS` **after** sourcing the environment, which sets its own default.

```bash
source setup.sh
q=scripts/studies/quarkonia
```

## J/ψ

Put `jpsi_response.hdf5` in `$J`. The input contains the JPsi, JPsiFeedIn and
DY2to10 templates in that order. The measured bins are flattened in pT,
absolute rapidity, mass and angle order, with angle varying fastest.
The signal response is indexed by generator pT, absolute rapidity,
helicity and measured bin.

```bash
bash "$q/run_jpsi_fits.sh" "$J"
python3 "$q/plot_jpsi_unfolding.py" "$J" --outdir "$PLOTS/jpsi"
```

The launcher builds the card, fits nominal and shifted Asimov data, fits
observations, then runs `check_jpsi_rabbit.py`. Set `SKIP_SETUP=1` to reuse
a card and `SKIP_ASIMOV=1` for an observed-only run. The optional positional
arguments after the directory are amplitude axes, slope axes and an output tag.
Both axis lists default to `pt,absy`. For example, use `pt,absy,angle pt,absy`
to fit separate amplitudes in angle with common slopes. Supply the same tag
to the checker with `--postfix` and the corresponding observed file to the
plotter with `--fitresult`.

The default trigger selection removes 2.90–2.94 and 3.26–3.30 GeV.
To retain every bin, build with `setup_jpsi_rabbit.py "$J" --keep-mass-edges`
and reuse the resulting card. The heavy-flavor seed uses sidebands below
2.98 and above 3.22 GeV. The exponential fit has free amplitudes and slopes.
Luminosity multiplies all measured processes, including this background.
A prior on its amplitudes would change how luminosity constrains the fit.

The December model uses the supplied reference prefiring templates. Its
signal and DY muon statistical prefiring variations use different groupings.
The model has no mixed signal response derivatives for these shifts.
The six raw DY scale-grid shifts have no agreed envelope prescription.
The builder warns and lists the omitted names in `meta_info.omitted_raw_dy_scales`.
It rejects incomplete grids and unpaired shifts other than one-sided DY PDF
members. Large DY pulls and poor observed mass fits need separate physics review.

## Υ and optional DY continuum

Put `barrel_response.hdf5` in `$Y`. The first three states must be Y1S, Y2S,
Y3S. The continuum version also unfolds DY in the same generator binning.
A single rapidity interval may be squeezed out of the response. The flattened
detector cells must form contiguous channels with matching angular offsets.
To assemble the continuum from separate inputs, add `--baseline FILE` and
`--dy-response FILE` to the build command and use a new directory.

```bash
python3 "$q/setup_upsilon_masked_rabbit.py" build "$Y"
bash "$q/fit_upsilon_observed.sh" "$Y" cpu 8 1e-5 asimov
bash "$q/fit_upsilon_observed.sh" "$Y" cpu 8 1e-5 observed
bash "$q/project_upsilon_coefficients.sh" "$Y" "$Y"
python3 "$q/plot_upsilon_rabbit_spectra.py" "$Y/fitresults_coefficients.hdf5" -o "$PLOTS/spectra"
python3 "$q/plot_upsilon_covariance.py" "$Y/observable_covariance.hdf5" "$PLOTS/covariance"
```

Replace `cpu` with the free GPU index for accelerated fits. The fit launcher
uses the current container, or starts the W mass image from a SubMIT shell.
Set `WMASS_IMAGE=native` for a configured local installation.

The three resonances use an isotropic reference. DY uses its simulated
moments and the detector prediction is affine about that reference.
Prefiring and other supplied response variations include their mixed terms
with the fitted helicities. The December background normalization priors
cover Top, Diboson and the two photon-induced samples when present with
detector systematics. W→μν and feed-in backgrounds have no dedicated
normalization priors. Reassess this choice before interpreting data.

## Reading the results

The likelihood uses the measured bins. Masked channels report integrated
pre-FSR cross sections in pb times branching fraction, ordered as UL, H0,
H1 and H2. Angular coefficients are Hi/UL. The Υ exporter verifies the
full projected covariance against first-order error propagation including
correlations between states. Bins with a rate close to zero can have
unreliable ratio errors. The checkers report negative spin-density
eigenvalues without imposing positivity or changing the fitted values.

Check the minimizer messages, observed deviance and pulls even when closure
passes. The masked closure threshold is 0.01 standard deviations. Both
checkers require finite EDM in [0, 0.0001]. A trust-region status of 2
can occur at small EDM and merits inspection. Fits that reproduce the
input model under injection can still describe observed data poorly.
