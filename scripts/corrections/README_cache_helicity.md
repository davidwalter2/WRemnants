# SCETlib helicity cache conversion

`cache_to_theorycorr.py` keeps its sigma_UL conversion as the default. Add
`--helicity` to use matched UL and fixed-order UL,0,...,7 caches. For each
variation the target is `matched_UL * FO_i / FO_UL`. NP, TNP and transition
parameters affect only matched UL. FO renormalization/factorization scales,
PDF members and alphaS also change the FO ratio.

The helicity route reads **one nominal-weight** `nominal_gen` reference via
`read_mu_hist_combine_tau(..., eras=["13TeVGen"], combine_with_tau=False)`.
Use `--sample-family mumu` with the muon reference/map (`CorrZ`), or `tautau`
with the tau reference/map (`CorrZtautau`). The latter has support only above
50 GeV; the muon correction starts at 10 GeV. The reference must be normalized
to the inclusive parent-boson cross section.

Required extra option: `--groups path/to/family_groups_v2.npz`. The map's axes,
edges, sample, era, nominal histogram, no-tau-combination flag and reference
SHA-256 must match. Unknown or failing statuses are errors. Groups may merge
mass and pT, but must not mix rapidity, charge, or the support boundary.

The converter sums numerator and denominator cross sections independently per
group and helicity, then assigns the same tensor to each member cell:

```
corr=False: reference_group[h] / reference_group[UL]
corr=True:  target_group[h,variation] / reference_group[UL]
```

Empty/outside/below-support cells and histogram flows carry `(1,0,...,0)` on
both corr slices. Missing cache coverage is an error. `--allow-partial-cache`
is explicitly a validation mode: wholly absent groups become marked identity
cells, while partly covered groups still fail. It also permits an incomplete
PDF eigenvector set for tiny-cache checks. Such outputs are marked
`validation_only` in metadata and are not full production corrections.

`--nominal-name example --pdfvars-name example_pdfvars --pdfas-name example_pdfas`
writes `exampleHelicity_CorrZ.pkl.lz4`,
`exampleHelicity_pdfvars_CorrZ.pkl.lz4`, and
`exampleHelicity_pdfas_CorrZ.pkl.lz4`. Names already containing `Helicity` are
preserved. Use these effective names in `--theoryCorr`. PDF and alphaS sidecars
are independently optional and use the same nominal reference as central.
`--central-only` omits NP/scale/TNP variations for validation. Set `--threads`
explicitly for the resources assigned to the run.

Each payload contains the tensor under `get_corr_name(generator)`, the nominal
reference, grouped sums/statuses/coverage, and each evaluated parameter vector.
The layered SCETlib config and evaluated anchor are stored in `file_meta_data`
so the existing `scetlib_corr_config` extractor can read them. Config/anchor
disagreement is an error. `correction_metadata.denominator_weight =
"generator_nominal"` tells the loader to divide out `central_pdf_weight` for
all tensor entries, including PDF and alphaS, bypassing member LHE weights.
Files without that metadata keep their existing application behavior. For tau
samples the loader prefers `CorrZtautau`, with generic `CorrZ` fallback.

Tests (run in the configured container, on an appropriate compute host):

```
python scripts/tests/test_cache_helicity.py
python scripts/tests/test_cache_helicity_integration.py \
  --references /path/to/minnlo_ref_hists/production --output /path/to/mock-test
python scripts/tests/validate_cache_helicity.py /path/to/exampleHelicity_CorrZ.pkl.lz4 \
  --generator exampleHelicity --label Z --output-json /path/to/closure.json
```

The integration test uses the real reference/maps and a **mock** numerator.
The closure validator integrates the grouped angular distribution reconstructed
from the nine reference moments after applying the exported correction. Raw
finite-event closure, higher angular modes and the joint reference/template MC
covariance require event-level inputs and are not certified by this check.
