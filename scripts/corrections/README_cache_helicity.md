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

For hcp1 bundles, put SCETlib's `build-clad/lib`, `py`, `prod/scetlib_run` and
`examples/matched_ad` on `PYTHONPATH`, and use the producer's LHAPDF grid paths.
`--cache` is a **bundle directory** containing `manifest.json`, `matched.conf`,
`fo.conf`, `matched.npz` and the nine `fo_*.npz` files. Pass additional bundle
directories with `--cache-shards`; they must have identical configs and anchors
and disjoint bins. Only replay a producer bundle after its `READY` marker exists.

For example, a tiny-cache validation with all requested variation families is:

```bash
python scripts/corrections/cache_to_theorycorr.py --helicity \
  --cache /path/to/tiny --conf /path/to/tiny/matched.conf \
  --minnlo /path/to/minnlo_dy_helicity_ref_binB_2016PostVFP_mumu.hdf5 \
  --groups /path/to/minnlo_dy_helicity_ref_binB_2016PostVFP_mumu_groups_v2.npz \
  --sample-family mumu --allow-partial-cache --threads 2 \
  --nominal-name tiny --pdfvars-name tiny_pdfvars --pdfas-name tiny_pdfas \
  -o /path/to/tiny-corrections

python scripts/tests/validate_cache_helicity.py \
  /path/to/tiny-corrections/tinyHelicity_CorrZ.pkl.lz4 \
  --generator tinyHelicity --native-bundles /path/to/tiny --native-threads 2
```

`--native-bundles` independently compares every stored fine-grid numerator to
the producer's public **folded** output, without using the converter's adapter
or its folding/mapping code. Repeat for the PDF/alphaS files and `CorrZtautau`.
For the [0,0.5] GeV bin, the authorized hcp2 prescription copies **A_i only**
from [0.5,1] GeV at the same mass and |Y|, independently for every variation.
The matched UL is the first bin's own integral. A READY
`scetlib-helicity-matched-only-v1` endpoint shard can be included alongside
ordinary bundles. It has no FO component files; SCETlib's
`MatchedEndpointCache` reads its matched content. Both endpoint and donor must
exist with compatible configs, registries and member plans. Donor shards can
arrive in either order. Missing donors, zero FO denominators, and missing
matched integrals are errors; no matched spectrum is borrowed.

The payload records `first_pt_bin_fo_proxy` (exact fine-cell donor map), and
`correction_metadata.first_pt_bin_fo`. This is an approximation, not an NNLO
cumulant result. The explicit `kinematically_empty_mask` uses
`s + Qlo^2 - 2 sqrt(s) sqrt(Qlo^2+qTlo^2) cosh(Ylo) < 0` at 13 TeV: 33 cells
on the mass>=10 grid. These cells remain identity even in a group containing
nonempty cells; they contribute to neither group sum and require no cache.
The group audit also stores this mask. Missing other bins remain an error in
production mode. The 464 endpoint IDs are a grid property, not a claim that
464 matched endpoint caches have been built.

`fine_target_cross_sections` stores evaluated targets only in supported passing
cells; `target_evaluated` identifies them. Other entries are placeholders, not
predictions. Their FO ratio need not exist (for example, FO UL may be zero in an
empty cell). Signed fine-bin contributions are summed before checking positive
group UL. The exported lookup still uses the explicit positive identity there.

Reference and central target **group** UL must be positive. Signed alternate
predictions are retained exactly; `nonpositive_target_ul` in the group audit
and per-variation counts in the mapping/closure JSON identify nonpositive
alternate group UL. In the hcp1 tiny bundle the inherited `lambda4_nu-0.5`
variation produces negative matched UL in its low-pT bin. Export and numerical
closure do not establish that this far-from-anchor variation is physically
valid; it needs a fresh prediction check before production use.

Identity in these metadata-bearing files is relative to the generator-nominal
baseline: `central_pdf_weight` is divided out in fallback cells as well.
