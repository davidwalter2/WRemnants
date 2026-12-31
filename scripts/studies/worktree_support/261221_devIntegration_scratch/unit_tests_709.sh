#!/bin/bash
export OPENBLAS_NUM_THREADS=8
python -m pytest -p no:cacheprovider -q \
  scripts/tests/test_theory_corr_name_flags.py \
  scripts/tests/test_production_variations.py \
  scripts/tests/test_muon_weight_helpers.py \
  scripts/tests/test_quantile_splines.py \
  scripts/tests/test_bsm_theory_weights.py \
  scripts/tests/test_np_damping_wall_c2.py \
  scripts/tests/test_np_softplus.py \
  scripts/tests/test_low_mass_dimuon_veto.py \
  scripts/tests/test_upsilon_helicity_corr.py \
  scripts/tests/test_upsilon_iso_sf.py \
  scripts/tests/test_vacuum_polarization.py \
  scripts/tests/test_hist_substitution.py \
  scripts/tests/test_mcstat_fold_systematics.py \
  scripts/tests/test_fit_input_uncertainties.py \
  scripts/tests/test_lattice_cs_term.py \
  scripts/tests/test_insitu_axes.py \
  scripts/tests/test_insitu_mass_production.py \
  scripts/tests/test_insitu_mass_rabbit.py \
  scripts/studies/insitu_mass/test_massfit.py \
  scripts/studies/insitu_mass/test_rabbit_model.py 2>&1
