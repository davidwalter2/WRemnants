#!/usr/bin/env python3
"""Audit hard-missing-partner role robustness using only the closed snapshot."""
import argparse
import json
from pathlib import Path

import numpy as np
import ROOT


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("snapshot", type=Path)
    parser.add_argument("--reference-report", type=Path, required=True)
    parser.add_argument("--output", type=Path, required=True)
    args = parser.parse_args()
    normalization = json.loads(args.reference_report.read_text())["provenance"]["normalization"]
    ROOT.gROOT.SetBatch(True)
    frame = ROOT.RDataFrame("Events", str(args.snapshot)).Filter(
        "lmdy_partnerGenIndex >= 0 && lmdy_partnerPt > 15 && std::abs(lmdy_partnerEta) < 2.4 && lmdy_directCount == 0")
    for name, expression in {
        "selected_corrected_charge": "int(Muon_correctedCharge[lmdy_selectedIndex])",
        "selected_raw_charge": "int(Muon_charge[lmdy_selectedIndex])",
        "selected_corrected_pt": "double(Muon_correctedPt[lmdy_selectedIndex])",
        "selected_raw_pt": "double(Muon_pt[lmdy_selectedIndex])",
        "assigned_tag_gen_pdgid": "int(GenPart_pdgId[lmdy_tagGenIndex])",
    }.items():
        frame = frame.Define(name, expression)
    columns = ["run", "luminosityBlock", "event", "nominal_weight", "lmdy_region", "lmdy_tagGenPt",
               "lmdy_partnerPt", "lmdy_pairDR", "lmdy_tagChargeFlip", "selected_corrected_charge",
               "selected_raw_charge", "selected_corrected_pt", "selected_raw_pt", "assigned_tag_gen_pdgid"]
    data = frame.AsNumpy(columns)
    raw_flip = data["lmdy_tagChargeFlip"].astype(bool)
    assert np.array_equal(raw_flip, data["selected_raw_charge"] * data["assigned_tag_gen_pdgid"] > 0)
    corrected_flip = data["selected_corrected_charge"] * data["assigned_tag_gen_pdgid"] > 0
    soft_tag = data["lmdy_tagGenPt"] <= 15
    masks = {
        "all_hard_missing": np.ones(len(raw_flip), dtype=bool),
        "raw_tag_charge_mismatch": raw_flip,
        "assigned_tag_gen_pt_le15": soft_tag,
        "raw_charge_mismatch_and_soft_tag": raw_flip & soft_tag,
        "raw_charge_mismatch_and_both_gen_legs_gt15": raw_flip & ~soft_tag,
        "corrected_tag_charge_mismatch": corrected_flip,
        "corrected_charge_mismatch_and_soft_tag": corrected_flip & soft_tag,
    }
    regions = ["Bx", "B", "D_SR", "Ax", "A", "C"]
    tables = {}
    for name, mask in masks.items():
        tables[name] = []
        for region, label in [(-1, "all_six")] + list(enumerate(regions)):
            use = mask & ((data["lmdy_region"] == region) if region >= 0 else True)
            weights = data["nominal_weight"][use]
            tables[name].append({"region": label, "raw": int(use.sum()),
                "sum_nominal_weight": float(weights.sum()), "sum_nominal_weight_squared": float(np.square(weights).sum()),
                "expected_data_yield": float(weights.sum() * normalization),
                "expected_data_yield_mc_error": float(np.sqrt(np.square(weights).sum()) * normalization)})
    flagged = raw_flip | corrected_flip | soft_tag
    cases = [{name: data[name][index].item() for name in columns} for index in np.flatnonzero(flagged)]
    report = {"snapshot": str(args.snapshot), "reference_report": str(args.reference_report),
              "normalization": normalization, "selection": "partnerGenIndex>=0, partnerPt>15, abs(partnerEta)<2.4, directCount==0",
              "tables": tables, "flagged_cases": cases,
              "interpretation": "Role labels follow the charge-blind raw Nano association. These scalar checks test "
              "whether a swapped role could change the gen-pT>15 hard classification; they do not establish track truth."}
    args.output.write_text(json.dumps(report, indent=2, allow_nan=False) + "\n")
    print(json.dumps({"normalization": normalization, "totals": {key: rows[0] for key, rows in tables.items()},
                      "flagged_cases": cases}, indent=2))


if __name__ == "__main__":
    main()
