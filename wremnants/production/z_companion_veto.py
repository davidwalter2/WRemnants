"""Charge-separated companion veto for the nominal dilepton Z graph."""

import hist
import ROOT

_DECLARED = False


def declare_companion_helpers():
    global _DECLARED
    if not _DECLARED:
        if not ROOT.gInterpreter.Declare("""
#include <algorithm>
#include <array>
#include <cmath>
#include "Math/Vector4D.h"
namespace wrem {
template<class Mask, class Pt, class Eta, class Phi, class Q, class ID, class F>
void forEachZCompanion(double pt0, double eta0, double phi0, int q0,
                      const Mask& zLegs, const Pt& pt, const Eta& eta,
                      const Phi& phi, const Q& charge, const ID& loose, F visit) {
    const ROOT::Math::PtEtaPhiMVector tag(pt0, eta0, phi0, wrem::muon_mass);
    for (std::size_t i=0; i<pt.size(); ++i) {
        if (zLegs[i] || !loose[i] || charge[i] == 0 ||
            !(pt[i] > 3. && std::abs(eta[i]) < 2.4)) continue;
        if (!(wrem::deltaR2(eta0,phi0,eta[i],phi[i]) < 1.)) continue;
        const ROOT::Math::PtEtaPhiMVector companion(pt[i],eta[i],phi[i],wrem::muon_mass);
        const double mass = (tag+companion).M();
        if (std::isfinite(mass) && mass >= 0.) visit(i, charge[i]*q0 > 0, mass);
    }
}
template<class Mask, class Pt, class Eta, class Phi, class Q, class ID>
std::array<double, 2> zCompanionMasses(double pt0, double eta0, double phi0, int q0,
                      const Mask& zLegs, const Pt& pt, const Eta& eta,
                      const Phi& phi, const Q& charge, const ID& loose) {
    std::array<double, 2> minima = {-1., -1.};
    forEachZCompanion(pt0,eta0,phi0,q0,zLegs,pt,eta,phi,charge,loose,
        [&](std::size_t, bool sameSign, double mass) {
            auto& minimum = minima[sameSign];
            if (minimum < 0. || mass < minimum) minimum = mass;
        });
    return minima;
}
template<class Mask, class Pt, class Eta, class Phi, class Q, class ID, class Dz>
std::array<int, 2> zCompanionDzBins(double pt0, double eta0, double phi0, int q0,
                      const Mask& zLegs, const Pt& pt, const Eta& eta, const Phi& phi,
                      const Q& charge, const ID& loose, double tagDz, const Dz& dz) {
    const std::array<double,6> edges = {0.02, 0.05, 0.10, 0.20, 0.50, 1.00};
    // Bin 6 is vetoed only without a dz cut. Bin 7 has no baseline pair.
    std::array<int, 2> bins = {7, 7};
    forEachZCompanion(pt0,eta0,phi0,q0,zLegs,pt,eta,phi,charge,loose,
        [&](std::size_t i, bool sameSign, double mass) {
            if (!(mass < 12.)) return;
            const double diff = std::abs(tagDz - dz[i]);
            const int bin = std::upper_bound(edges.begin(), edges.end(), diff) - edges.begin();
            bins[sameSign] = std::min(bins[sameSign],bin);
        });
    return bins;
}
}"""):
            raise RuntimeError("Failed to compile zCompanionMass")
        _DECLARED = True


def book_z_companion(df, dataset, recoil_helper, max_dz=None):
    """Test each trigger-matched Z leg using the same dilepton recoil as mz_wlike."""
    declare_companion_helpers()
    # The production Z candidate guarantees exactly one selected muon of each charge.
    # The OR of role masks also excludes both legs after a KF/CVH charge migration.
    df = df.Filter("mll > 60. && mll < 120.").Define("zLegs", "trigMuons || nonTrigMuons")
    output = []
    if recoil_helper is None:
        # Same uncalibrated fallback as mz_wlike's --noRecoil mode.
        df = df.Alias("MET_corr_rec_pt", "MET_pt").Alias("MET_corr_rec_phi", "MET_phi")
    fail = hist.axis.Boolean(name="failVeto")
    zmass = hist.axis.Regular(60, 60., 120., name="mass")
    pair = hist.axis.Regular(120, 0., 60., name="pairMass")
    pt = hist.axis.Variable([26.,30.,34.,38.,42.,46.,50.,56.,60.], name="tagPt")
    mt = hist.axis.Variable(
        [0.,20.,22.5,40.,45.,60.,70.,80.,90.,100.,120.,160.,float("inf")],
        name="mt", underflow=False, overflow=False)
    joint_axes = [mt, hist.axis.Boolean(name="passIso"), hist.axis.Boolean(name="failOS"),
                  hist.axis.Boolean(name="failSS"), zmass]
    weighting = (("", [] if dataset.is_data else ["nominal_weight"]), ("_raw", []))
    roles = (("minus", "trigMuons", "nonTrigMuons"), ("plus", "nonTrigMuons", "trigMuons"))
    for charge, role, hidden in roles:
        tested = df.Filter(f"{role}_passTrigger0")
        if recoil_helper is not None:
            # The gen recoil proxy uses the visible reco leg and the opposite
            # gen leg. Recompute the calibration with the tested leg first.
            tested = recoil_helper.recoil_Z_muons(tested, [], dataset, first=role, second=hidden)
        loose = "Muon_looseId"
        if max_dz is not None:
            # Apply the same-reference track requirement before finding either
            # sign's minimum mass, so every cut holds for the same companion.
            loose = "zCompLoose"
            tested = tested.Define(loose, f"Muon_looseId && ROOT::VecOps::abs("
                                   f"Muon_dz - double(Muon_dz[{role}][0])) < {max_dz!r}")
        tested = tested.Define("zCompMasses",
            f"wrem::zCompanionMasses({role}_pt0, {role}_eta0, {role}_phi0, {role}_charge0, "
            f"zLegs, Muon_pt, Muon_eta, Muon_phi, Muon_charge, {loose})")
        tested = tested.Define("zCompMass", "zCompMasses[0]")
        tested = tested.Define("zCompFail", "zCompMass >= 0. && zCompMass < 12.")
        tested = tested.Define("zCompFailSS", "zCompMasses[1] >= 0. && zCompMasses[1] < 12.")
        tested = tested.Define("zCompMT",
            f"wrem::get_mt_wlike({role}_pt0, {role}_phi0, {hidden}_pt0, {hidden}_phi0, "
            "MET_corr_rec_pt, MET_corr_rec_phi)")
        joint_cols = ["zCompMT", f"{role}_passIso0", "zCompFail", "zCompFailSS", "mll"]
        for suffix, weights in weighting:
            output.append(tested.HistoBoost(f"zcomp_{charge}_joint{suffix}", joint_axes,
                                            [*joint_cols, *weights], storage=hist.storage.Weight()))

        # The original mass and pT control spectra use an isolated tested leg.
        isolated = tested.Filter(f"{role}_passIso0")
        for observable, axis, column in (("zmass",zmass,"mll"), ("pairmass",pair,"zCompMass"),
                                         ("tagpt",pt,f"{role}_pt0")):
            name = f"zcomp_{charge}_{observable}"
            for suffix, weights in weighting:
                output.append(isolated.HistoBoost(name+suffix,[fail,axis],["zCompFail",column,*weights],
                                                  storage=hist.storage.Weight()))
    return output


def book_z_companion_dz(df, dataset, recoil_helper=None):
    """Measure the smallest dz separation among companions satisfying the mass and cone cuts."""
    declare_companion_helpers()
    df = df.Filter("mll > 60. && mll < 120.").Define("zLegs", "trigMuons || nonTrigMuons")
    iso = hist.axis.Boolean(name="passIso")
    dz_axes = [iso, *(hist.axis.Integer(0, 8, name=f"dz{q}", underflow=False, overflow=False)
                      for q in ("OS","SS"))]
    ref_axes = [iso, hist.axis.Boolean(name="failOS"), hist.axis.Boolean(name="failSS")]
    output = []
    for charge, role in (("minus","trigMuons"), ("plus","nonTrigMuons")):
        leg = df.Filter(f"{role}_passTrigger0")
        pair_args = (f"{role}_pt0, {role}_eta0, {role}_phi0, {role}_charge0, "
                     "zLegs, Muon_pt, Muon_eta, Muon_phi, Muon_charge, Muon_looseId")
        leg = leg.Define("dzBins", f"wrem::zCompanionDzBins({pair_args}, Muon_dz[{role}][0], Muon_dz)")
        leg = leg.Define("refMass", f"wrem::zCompanionMasses({pair_args})")
        for iq, q in enumerate(("OS","SS")):
            leg = leg.Define(f"dz{q}", f"dzBins[{iq}]")
            leg = leg.Define(f"ref{q}", f"refMass[{iq}] >= 0. && refMass[{iq}] < 12.")
        for prefix, axes in (("dz",dz_axes), ("ref",ref_axes)):
            cols = [f"{role}_passIso0", f"{prefix}OS", f"{prefix}SS"]
            for suffix, weights in (("", [] if dataset.is_data else ["nominal_weight"]), ("_raw", [])):
                output.append(leg.HistoBoost(f"zcomp_{charge}_{prefix}{suffix}", axes, [*cols,*weights],
                                             storage=hist.storage.Weight()))
    return output
