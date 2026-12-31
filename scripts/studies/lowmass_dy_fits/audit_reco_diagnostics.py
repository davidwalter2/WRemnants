"""Check selected-event reconstruction diagnostics against their nominal template."""

import argparse
import json
from pathlib import Path

import h5py
import numpy as np
from wums import ioutils


def audit(path, expected_events=None):
    with h5py.File(path) as source:
        data = ioutils.pickle_load_h5py(source["Zmumu2to10_2016PostVFP"])
        if expected_events is not None:
            assert data["event_count"] == expected_events
        outputs = data["output"]
        nominal = outputs["nominal"].get().project("relIso", "mt")
        event = outputs["reco_events"].get()
        raw_event = outputs["reco_events_raw"].get()
        assert np.allclose(nominal.values().ravel(), event.values(), rtol=1e-11, atol=1e-8)
        assert np.allclose(nominal.variances().ravel(), event.variances(), rtol=1e-11, atol=1e-8)

        exhaustive = ["events", "truth_status", "direct_category", "candidate_category", "partner_match",
                      "category_cvh_leak", "object_category", "partner_pt", "partner_eta", "pair_dr",
                      "partner_pt_pair_dr", "partner_eta_pair_dr", "gen_pair_mass", "tag_response_pair_dr",
                      "nSelected", "nMuon", "nExtra", "nExtraTracker", "nExtraGlobal", "nExtraPF",
                      "nExtraRawInAcc", "nExtraRawOutEta", "nExtraRawLowPt", "nExtraDR01", "nExtraDR03",
                      "nClosebyOS", "nClosebySS", "nPromptMuon"]
        max_value_diff, max_variance_diff = 0., 0.
        for name in exhaustive:
            for suffix, reference in (("", event), ("_raw", raw_event)):
                h = outputs["reco_" + name + suffix].get().project("region")
                assert np.allclose(h.values(), reference.values(), rtol=1e-11, atol=1e-8), (name, suffix)
                assert np.allclose(h.variances(), reference.variances(), rtol=1e-11, atol=1e-8), (name, suffix)
                max_value_diff = max(max_value_diff, np.max(abs(h.values() - reference.values())))
                max_variance_diff = max(max_variance_diff, np.max(abs(h.variances() - reference.variances())))

        diagnostic_names = [n for n in outputs if n.startswith("reco_")]
        for name in diagnostic_names:
            h = outputs[name].get()
            assert np.isfinite(h.values(flow=True)).all(), name
            assert np.isfinite(h.variances(flow=True)).all(), name
            assert (h.variances(flow=True) >= 0).all(), name
            if name.endswith("_raw"):
                assert np.array_equal(h.values(flow=True), h.variances(flow=True)), name
                assert np.array_equal(h.values(flow=True), np.rint(h.values(flow=True))), name

        def values(name):
            return outputs["reco_" + name + "_raw"].get().values()

        nselected = values("nSelected")
        assert np.array_equal(nselected[:, 1, :].sum(axis=1), raw_event.values())
        truth = values("truth_status")
        resolved = truth[:, 4:].sum(axis=1)
        categories = values("direct_category")
        assert np.array_equal(categories[:, :2].sum(axis=1), truth[:, :4].sum(axis=1))
        assert np.array_equal(categories[:, 2:].sum(axis=1), resolved)
        match = values("partner_match")
        candidate_pass = values("candidate_pass_veto")
        candidate_leak = values("candidate_cvh_leak")
        assert np.array_equal(candidate_pass.sum(axis=1)[:, 1:], match[:, 1:])
        assert np.array_equal(candidate_pass[:, 1, :], candidate_leak[:, 1, :])
        category_leak = values("category_cvh_leak")
        assert not category_leak[:, 3, 0].any()  # direct partner passing original veto must be a CVH leak

        # The global-veto failure mask permits only the diagnostic raw-pT bit
        # when the actual corrected-muon veto passes.
        metadata = ioutils.pickle_load_h5py(source["meta_info"])
        global_veto = not metadata["args"].get("useGlobalOrTrackerVeto", False)
        if global_veto:
            mask = values("veto_failure_mask")
            assert np.array_equal(mask[:, :2, :].sum(axis=1), candidate_pass[:, 1, :])

        return {
            "source": str(path), "input_events": int(data["event_count"]),
            "weight_sum": float(data["weight_sum"]), "selected_raw": int(raw_event.values().sum()),
            "selected_raw_by_region": raw_event.values().tolist(),
            "selected_weighted_by_region": event.values().tolist(),
            "nominal_closure_max_abs": float(abs(nominal.values().ravel() - event.values()).max()),
            "nominal_variance_closure_max_abs": float(abs(nominal.variances().ravel() - event.variances()).max()),
            "exhaustive_histogram_count": len(exhaustive) * 2,
            "exhaustive_closure_max_abs": float(max_value_diff),
            "exhaustive_variance_closure_max_abs": float(max_variance_diff),
            "finite_diagnostic_histogram_count": len(diagnostic_names),
            "raw_counts_integer_and_sumw2_equal_counts": True,
            "one_selected_muon_every_event": True,
            "truth_status_raw_by_region": truth.tolist(),
            "truth_resolved_raw_by_region": resolved.tolist(),
            "direct_categories_raw_by_region": categories.tolist(),
            "object_categories_raw_by_region": values("object_category").sum(axis=2).tolist(),
            "partner_matching_raw_by_region": match.tolist(),
            "cvh_leak_events_raw_by_region": category_leak[:, :, 1].sum(axis=1).tolist(),
            "candidate_pass_veto_raw_by_region": candidate_pass[:, 1, :].sum(axis=1).tolist(),
            "candidate_is_cvh_leak_raw_by_region": candidate_leak[:, 1, :].sum(axis=1).tolist(),
            "candidate_pass_veto_and_leak_histograms_identical": True,
            "direct_partner_pass_veto_without_event_cvh_leak": 0,
            "global_veto_failure_mask_agrees_with_veto_pass": global_veto,
            "status": "passed",
        }


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("input", type=Path)
    parser.add_argument("--output", type=Path, required=True)
    parser.add_argument("--expected-events", type=int)
    args = parser.parse_args()
    result = audit(args.input, args.expected_events)
    args.output.write_text(json.dumps(result, indent=2, allow_nan=False) + "\n")
    print(json.dumps(result, indent=2, allow_nan=False))


if __name__ == "__main__":
    main()
