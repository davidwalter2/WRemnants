#!/usr/bin/env python3
"""Real v2 converter/native closure, including an endpoint without a donor."""

import argparse
import json
from collections import OrderedDict
from pathlib import Path

import numpy as np

from scripts.tests.validate_cache_helicity import check_native_numerator
from wremnants.postprocessing.scetlib_ad import helicity_corrections as hc
from wremnants.postprocessing.scetlib_ad.helicity_backend import HelicityBackend
from wremnants.utilities.io_tools import input_tools

ap = argparse.ArgumentParser(description=__doc__)
ap.add_argument("--bundles", type=Path, nargs="+", required=True)
ap.add_argument("--reference", type=Path, required=True)
ap.add_argument("--threads", type=int, default=2)
ap.add_argument("--out", type=Path, required=True)
a = ap.parse_args()
b = HelicityBackend(a.bundles[0] / "matched.conf", a.bundles, a.threads)
assert b.lp_matched
reference = input_tools.read_mu_hist_combine_tau(
    str(a.reference), "Zmumu", "nominal_gen", eras=["13TeVGen"], combine_with_tau=False
)
points = OrderedDict(
    central={},
    NP={"np_eff_lambda2": float(b.anchor[b.param_names.index("np_eff_lambda2")] + 0.1)},
    scale={"scale_kappa_R": 2.0},
    PDF={"pdf_eig0": 1.0},
    alphaS={"alphas": 0.116},
    profile={"scale_x2": 0.7},
)
tnp = next(n for n in b.param_names if n.startswith("tnp_"))
points["TNP"] = {tnp: float(b.anchor[b.param_names.index(tnp)] + 1.0)}
for label in ("NP", "profile", "TNP"):
    points["PDF+" + label] = {**points["PDF"], **points[label]}
target, covered, mapping = hc.evaluate_variations(b, reference, b.anchor, points)
result = check_native_numerator(
    dict(
        fine_target_cross_sections=target,
        target_evaluated=covered,
        grouped_cross_sections=dict(covered=covered),
        variation_points=mapping,
    ),
    reference,
    a.bundles,
    a.threads,
)
# NP only changes the matched pieces at central PDF/alpha_s.
fo = [1, 2, 3, 4, 6, 7, 8]
np.testing.assert_allclose(
    target[covered][:, fo, 1], target[covered][:, fo, 0], rtol=1e-12, atol=1e-14
)
assert np.any(target[covered][:, 5, 1] != target[covered][:, 5, 0])
scope = b.manifests[0].get("central_fo_ratio_scope")
strict = (
    b.manifests[0]["fo_pdf_policy"] == "all-members" or scope == "fo-parameters-only"
)
labels = list(points)
for label in ("NP", "profile", "TNP"):
    mixed = labels.index("PDF+" + label)
    if strict:
        np.testing.assert_allclose(
            target[covered][:, fo, mixed],
            target[covered][:, fo, labels.index("PDF")],
            rtol=1e-12,
            atol=1e-14,
        )
    else:
        ordinary = labels.index(label)
        np.testing.assert_allclose(
            target[covered][:, fo, mixed] / target[covered][:, :1, mixed],
            target[covered][:, fo, ordinary] / target[covered][:, :1, ordinary],
            rtol=1e-12,
            atol=1e-14,
        )
result.update(
    points=points,
    fo_pdf_policy=b.manifests[0]["fo_pdf_policy"],
    central_fo_ratio_scope=scope,
    mixed_resummation_fo_independence=strict,
    bundles=[str(p) for p in a.bundles],
    np_moves_matched_sigma4=True,
    np_leaves_fo_unchanged=True,
)
a.out.write_text(json.dumps(result, indent=2) + "\n")
print(json.dumps(result, indent=2))
