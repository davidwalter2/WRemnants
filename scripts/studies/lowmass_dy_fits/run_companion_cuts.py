"""Measure correlated W efficiencies when dropping the mass and/or cone cut."""
import run_companion_scan as scan


def book(df, dataset, axes, cols, args):
    import hist
    import ROOT

    df, results, weight = scan.nominal_and_regions(df, dataset, axes, cols, args)
    # Use the production predicate for the reference. Intercept its filter by
    # using the same expression directly on the pre-veto dataframe.
    inputs = ("goodMuons_pt0, goodMuons_eta0, goodMuons_phi0, goodMuons_charge0, "
              "ROOT::VecOps::ArgMax(goodMuons), Muon_pt, Muon_eta, Muon_phi, "
              "Muon_mass, Muon_charge, Muon_looseId, Muon_dz")
    if not ROOT.gInterpreter.Declare("""
#ifndef WREM_COMPANION_CUTS
#define WREM_COMPANION_CUTS
template<class Charges, class Ids>
int companionCuts(double pt, double eta, double phi, int charge, std::size_t tag,
                  const wrem::Vec_f& pts, const wrem::Vec_f& etas, const wrem::Vec_f& phis,
                  const wrem::Vec_f& masses, const Charges& charges, const Ids& ids,
                  const wrem::Vec_f& dz) {
    ROOT::Math::PtEtaPhiMVector p(pt, eta, phi, wrem::muon_mass);
    int mask = 0;
    for (std::size_t i = 0; i < pts.size(); ++i) {
        if (i == tag || !ids[i] || charges[i]*charge >= 0 ||
            !(pts[i] > 3. && std::abs(etas[i]) < 2.4 &&
              std::abs(double(dz[i])-dz[tag]) < 0.2 &&
              std::isfinite(phi) && std::isfinite(phis[i]))) continue;
        const bool cone = wrem::deltaR2(eta, phi, etas[i], phis[i]) < 1.;
        const double m = (p + ROOT::Math::PtEtaPhiMVector(pts[i], etas[i], phis[i], masses[i])).M();
        const bool low = m >= 0. && m < 12.;
        mask |= 8 | (low ? 4 : 0) | (cone ? 2 : 0) | (low && cone ? 1 : 0);
    }
    return mask;
}
#endif
"""):
        raise RuntimeError("Failed to compile companion selections")
    df = df.Define("companion_mask", f"companionCuts({inputs})")
    df = df.Define("companion_checked",
                   f"((companion_mask & 1) == wrem::hasLowMassDimuon({inputs})) ? companion_mask : 16")
    scan_axes = [hist.axis.Integer(0, 6, name="region", flow=False),
                 hist.axis.Integer(0, 17, name="mask", flow=False)]
    for suffix, weights in (("", weight), ("_raw", [])):
        results.append(df.HistoBoost("companion_cuts" + suffix, scan_axes,
                                     ["companion_region", "companion_checked", *weights],
                                     storage=hist.storage.Weight()))
    return results


if __name__ == "__main__":
    scan.main(booking=book)
