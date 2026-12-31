#!/usr/bin/env python3
"""Book a companion-muon cut scan on the actual nominal mw dataframe.

Source setup.sh in the production checkout, then run this script with --
followed by the usual mw_with_mu_eta_pt.py arguments. This also works across
worktrees: we replace the terminal histogram bookkeeping in memory, so the
selection, RNG, corrections and input catalogue all come from WREM_BASE.

For each cone i, companion_i and companion_i_raw contain signed nominal
weight (with sumw2) and literal counts by region and first passing mass cut.
Sum mass-bin indices 0 through j inclusive for the rejected events, or all
bins for the denominator. The last bin has no accepted OS companion.
"""
import math
import os
from pathlib import Path
import sys

DR_CUTS = (.05, .1, .15, .2, .25, .3, .4, .5, .6, .8, 1., 1.5, 2., math.inf)
MASS_CUTS = (.5, 1., 2., 3., 3.3, 3.8, 4., 5., 6., 8., 9., 9.8, 10.2,
             10.6, 11., 12., 15., 20., 30., 50., math.inf)
REGIONS = ("Bx", "B", "D", "Ax", "A", "C")

# Work on the pre-fold, nominal dataframe, after all analysis filters.
NOMINAL_BOOKING = '    if dataset.is_data:\n        nominal = df.HistoBoost("nominal", axes, cols)'
DECLARED = False


def cpp_array(name, vals):
    values = ", ".join("std::numeric_limits<double>::infinity()" if math.isinf(x)
                       else str(x) for x in vals)
    return f"constexpr std::array<double, {len(vals)}> {name} = {{{values}}};"


def declare_helper():
    import ROOT
    global DECLARED
    if DECLARED:
        return
    source = """
#include <algorithm>
#include <array>
#include <limits>
#include <cmath>
#include "Math/Vector4D.h"
namespace companion_scan {
"""
    source += cpp_array("cones", DR_CUTS) + "\n" + cpp_array("masses", MASS_CUTS)
    source += """
template <class Mask, class Pt, class Eta, class Phi, class Charge, class Loose>
auto firstPassingMass(double tagPt, double tagEta, double tagPhi, int tagCharge,
                      const Mask& good, const Pt& pt, const Eta& eta,
                      const Phi& phi, const Charge& charge, const Loose& loose) {
    std::array<int, cones.size()> first;
    first.fill(masses.size());
    ROOT::Math::PtEtaPhiMVector tag(tagPt, tagEta, tagPhi, wrem::muon_mass);
    for (std::size_t k = 0; k < pt.size(); ++k) {
        if (good[k] || !loose[k] || charge[k] * tagCharge >= 0 ||
            !(pt[k] > 3. && std::abs(eta[k]) < 2.4)) continue;
        const double dphi = std::remainder(double(phi[k]) - tagPhi, 2. * std::acos(-1.));
        const double dr = std::hypot(double(eta[k]) - tagEta, dphi);
        ROOT::Math::PtEtaPhiMVector partner(pt[k], eta[k], phi[k], wrem::muon_mass);
        const double mass = (tag + partner).M();
        if (!std::isfinite(dr) || !std::isfinite(mass)) continue;
        const int bin = std::upper_bound(masses.begin(), masses.end(), mass) - masses.begin();
        for (std::size_t i = 0; i < cones.size(); ++i)
            if (dr < cones[i]) first[i] = std::min(first[i], bin);
    }
    return first;
}
}
"""
    if not ROOT.gInterpreter.Declare(source):
        raise RuntimeError("Companion scan C++ declaration failed")
    DECLARED = True


def nominal_and_regions(df, dataset, axes, cols, args):
    if args.mtCut != 40:
        raise ValueError("Six-region scan requires the nominal mT boundary at 40 GeV")
    if dataset.name.split("_")[0] in {
        "Wplusmunu", "Wminusmunu", "Wplustaunu", "Wminustaunu", "Zmumu", "Ztautau"
    }:
        df = df.Filter("massVlhe > 50.", "companionStudyHighMassBoson")

    # Retain the nominal projection for a direct per-region normalization check.
    weight = [] if dataset.is_data else ["nominal_weight"]
    results = [df.HistoBoost("nominal", axes, [*cols, *weight])]

    # Explicitly enforce the nominal axes' in-range tag acceptance.
    df = df.Filter(f"goodMuons_pt0 >= {args.pt[1]} && goodMuons_pt0 < {args.pt[2]} && "
                   f"goodMuons_eta0 >= {args.eta[1]} && goodMuons_eta0 < {args.eta[2]} && "
                   "goodMuons_relIso0 >= 0. && transverseMass >= 0.")
    df = df.Define("companion_region", "3 * int(goodMuons_relIso0 >= 0.15) + "
                   "int(transverseMass >= 20.) + int(transverseMass >= 40.)")
    return df, results, weight


def book_scan(df, dataset, axes, cols, args):
    import hist
    declare_helper()
    df, results, weight = nominal_and_regions(df, dataset, axes, cols, args)
    df = df.Define("companion_first_mass",
                   "companion_scan::firstPassingMass(goodMuons_pt0, goodMuons_eta0, "
                   "goodMuons_phi0, goodMuons_charge0, goodMuons, Muon_pt, "
                   "Muon_eta, Muon_phi, Muon_charge, Muon_looseId)")
    scan_axes = [hist.axis.Integer(0, 6, name="region", flow=False),
                 hist.axis.Integer(0, len(MASS_CUTS) + 1, name="massBin", flow=False)]
    for i in range(len(DR_CUTS)):
        col = f"companion_massbin_{i}"
        df = df.Define(col, f"int(companion_first_mass[{i}])")
        for suffix, weights in (("", weight), ("_raw", [])):
            results.append(df.HistoBoost(f"companion_{i}{suffix}", scan_axes,
                                         ["companion_region", col, *weights],
                                         storage=hist.storage.Weight()))
    return results


def main(booking=book_scan):
    if sys.argv[1:2] != ["--"]:
        raise SystemExit("Usage: run_companion_scan.py -- <mw histmaker arguments>")
    histmaker = Path(os.environ["WREM_BASE"]) / "scripts/histmakers/mw_with_mu_eta_pt.py"
    source = histmaker.read_text()
    if source.count(NOMINAL_BOOKING) != 1:
        raise RuntimeError(f"Could not locate unique nominal histogram booking in {histmaker}")
    # Attach to the production graph in this process only. This allows replay of
    # a frozen production worktree without modifying its source or duplicating cuts.
    book = "    return book_scan(df, dataset, axes, cols, args), weightsum\n"
    source = source.replace(NOMINAL_BOOKING, book + NOMINAL_BOOKING)
    histmaker_args = sys.argv[2:]
    # Measure the scan on the pre-veto denominator, including in newer mw worktrees.
    veto_options = {"--noLowMassDimuonVeto", "--invertLowMassDimuonVeto"}
    if "--noLowMassDimuonVeto" in source and veto_options.isdisjoint(histmaker_args):
        histmaker_args.append("--noLowMassDimuonVeto")
    sys.argv = [str(histmaker), *histmaker_args]
    scope = {"__name__": "__main__", "__file__": str(histmaker), "book_scan": booking}
    exec(compile(source, str(histmaker), "exec"), scope)


if __name__ == "__main__":
    main()
