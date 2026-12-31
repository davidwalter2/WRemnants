#!/usr/bin/env python3
"""Scan a same-pair longitudinal impact-parameter compatibility cut in mw."""
import json
import math
from pathlib import Path

import run_companion_scan as scan

DZ_CUTS = (.02, .05, .10, .20, .50, 1., math.inf)
PRIOR = Path("/ceph/submit/data/user/d/david_w/WMassAnalysis/histmaker_results/261209_KF_companion_veto/input_manifest.json")
DECLARED = False


def declare_helper():
    import ROOT
    global DECLARED
    if DECLARED:
        return
    cpp = """
#include <algorithm>
#include <array>
#include <cmath>
#include "Math/Vector4D.h"
namespace companion_dz {
""" + scan.cpp_array("limits", DZ_CUTS[:-1]) + """
template<class Mask, class Pt, class Eta, class Phi, class Charge, class Loose, class Dz>
int firstPassingDz(double tagPt, double tagEta, double tagPhi, int tagCharge, double tagDz,
                   const Mask& good, const Pt& pt, const Eta& eta, const Phi& phi,
                   const Charge& charge, const Loose& loose, const Dz& dz) {
    int first = limits.size() + 1;
    ROOT::Math::PtEtaPhiMVector tag(tagPt, tagEta, tagPhi, wrem::muon_mass);
    for (std::size_t k = 0; k < pt.size(); ++k) {
        if (good[k] || !loose[k] || charge[k] * tagCharge >= 0 ||
            !(pt[k] > 3. && std::abs(eta[k]) < 2.4)) continue;
        const double dphi = std::remainder(double(phi[k]) - tagPhi, 2. * std::acos(-1.));
        if (!(std::hypot(double(eta[k]) - tagEta, dphi) < 1.)) continue;
        ROOT::Math::PtEtaPhiMVector partner(pt[k], eta[k], phi[k], wrem::muon_mass);
        const double mass = (tag + partner).M();
        if (!std::isfinite(mass) || !(mass < 12.)) continue;
        const double difference = std::abs(double(dz[k]) - tagDz);
        const int bin = std::upper_bound(limits.begin(), limits.end(), difference) - limits.begin();
        first = std::min(first, bin);
    }
    return first;
}
}
"""
    if not ROOT.gInterpreter.Declare(cpp):
        raise RuntimeError("Failed to declare mw companion dz scanner")
    DECLARED = True


def book(df, dataset, axes, cols, args):
    import hist
    declare_helper()
    df, results, weight = scan.nominal_and_regions(df, dataset, axes, cols, args)
    df = df.Define("companion_dzbin", "companion_dz::firstPassingDz(goodMuons_pt0, "
                   "goodMuons_eta0, goodMuons_phi0, goodMuons_charge0, Muon_dz[goodMuons][0], "
                   "goodMuons, Muon_pt, Muon_eta, Muon_phi, Muon_charge, Muon_looseId, Muon_dz)")
    scan_axes = [hist.axis.Integer(0, 6, name="region", flow=False),
                 hist.axis.Integer(0, len(DZ_CUTS) + 1, name="dzBin", flow=False)]
    for suffix, weights in (("", weight), ("_raw", [])):
        results.append(df.HistoBoost("companion_dz" + suffix, scan_axes,
                                     ["companion_region", "companion_dzbin", *weights],
                                     storage=hist.storage.Weight()))
    return results


def main():
    from wremnants.production.datasets import dataset_tools
    samples = json.loads(PRIOR.read_text())["samples"]
    catalogue = dataset_tools.getDatasets

    def frozen_inputs(**kwargs):
        datasets = catalogue(**kwargs)
        for dataset in datasets:
            dataset.filepaths = samples[dataset.name]["filepaths"]
        return datasets

    dataset_tools.getDatasets = frozen_inputs
    scan.main(booking=book)


if __name__ == "__main__":
    main()
