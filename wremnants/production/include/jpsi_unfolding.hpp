#ifndef WREMNANTS_JPSI_UNFOLDING_HPP
#define WREMNANTS_JPSI_UNFOLDING_HPP

#include "csVariables.hpp"
#include <algorithm>
#include <cmath>
#include <limits>

namespace jpsi {
constexpr double nan = std::numeric_limits<double>::quiet_NaN();
constexpr double muonMass = 0.1056583755;

struct Candidate {
  int cat = 0, plus = -1, minus = -1;
  double pt = nan, y = nan, mass = nan, costheta = nan, phi = nan;
  double maxAbsDxybs = nan;
};

// Prompt-trigger inclusive J/psi selection:
// HLT_Dimuon20_Jpsi, 2 OS highPurity muons with |eta| < 2.4, pT > 1 GeV,
// |dxybs| < maxAbsDxybs (0.05 cm matching mw_with_mu_eta_pt),
// pT(mumu) >= 20 GeV, |Y(mumu)| < 2.4, 2.9 < m(mumu) < 3.3 GeV.
template <class P, class Q, class B>
Candidate select(const P &pt, const P &eta, const P &phi, const Q &q,
                 const P &dxybs, const B &highPurity, bool hltDimuon20,
                 double maxAbsDxybs = 0.05, bool requireMassWindow = true) {
  Candidate out;
  if (!hltDimuon20)
    return out;
  if (pt.size() != 2 || eta.size() != 2 || phi.size() != 2 || q.size() != 2 ||
      dxybs.size() != 2 || highPurity.size() != 2)
    return out;
  if (std::abs(q[0]) != 1 || q[0] != -q[1])
    return out;
  for (int i = 0; i < 2; ++i) {
    if (!highPurity[i])
      return out;
    if (!(pt[i] > 1.0 && std::abs(eta[i]) < 2.4))
      return out;
    if (!(std::abs(dxybs[i]) < maxAbsDxybs))
      return out;
  }
  out.plus = q[0] > 0 ? 0 : 1;
  out.minus = 1 - out.plus;
  out.maxAbsDxybs = std::max(std::abs(double(dxybs[0])), std::abs(double(dxybs[1])));
  auto p4 = [&](int i) {
    return wrem::PtEtaPhiMVector(pt[i], eta[i], phi[i], muonMass);
  };
  auto plus = p4(out.plus), minus = p4(out.minus);
  auto pair = plus + minus;
  out.mass = pair.M();
  if (requireMassWindow && !(out.mass > 2.9 && out.mass < 3.3))
    return out;
  out.pt = pair.Pt();
  out.y = pair.Rapidity();
  if (!(out.pt >= 20.0 && std::abs(out.y) < 2.4))
    return out;
  out.cat = 1;
  auto angles = wrem::csSineCosThetaPhi(plus, minus);
  out.costheta = angles.costheta;
  out.phi = angles.phi();
  return out;
}

struct Truth {
  int ndecays = 0, angleStatus = 0;
  bool matched = false;
  double pt = nan, y = nan, costheta = nan, phi = nan, mass = nan;
};

// Trace through same-sign muon copies only.
template <class Id, class M>
int firstMuon(int i, int signedId, const Id &id, const M &mother) {
  for (size_t depth = 0; depth < id.size() && i >= 0 && size_t(i) < id.size();
       ++depth) {
    if (id[i] != signedId)
      return -1;
    int m = mother[i];
    if (m < 0 || size_t(m) >= id.size() || id[m] != signedId)
      return i;
    i = m;
  }
  return -1;
}

template <class Id, class M, class P, class F, class G>
Truth truth(const Id &id, const M &mother, const P &pt, const P &eta,
            const P &phi, const P &mass, const F &status, const G &genIdx,
            const Candidate &reco) {
  Truth out;
  int recoGenPlus = -1, recoGenMinus = -1;
  if (reco.cat && genIdx.size() == 2) {
    recoGenPlus = firstMuon(genIdx[reco.plus], -13, id, mother);
    recoGenMinus = firstMuon(genIdx[reco.minus], 13, id, mother);
  }

  int chosenParent = -1, chosenPlus = -1, chosenMinus = -1, chosenAngleStatus = 0;
  double chosenPt = -1.0;
  bool chosenMatched = false;

  for (size_t p = 0; p < id.size(); ++p) {
    if (id[p] != 443)
      continue;
    int pos = -1, neg = -1, prePos = -1, preNeg = -1;
    int stableCount = 0, preCount = 0;
    for (size_t j = 0; j < id.size(); ++j) {
      if (mother[j] != int(p) || std::abs(id[j]) != 13)
        continue;
      if (status[j] == 1) {
        if (id[j] == -13)
          pos = j;
        else
          neg = j;
        ++stableCount;
      } else if (status[j] == 746) {
        if (id[j] == -13)
          prePos = j;
        else
          preNeg = j;
        ++preCount;
      }
    }
    if (stableCount != 2 || pos < 0 || neg < 0)
      continue;
    ++out.ndecays;
    const bool isMatched =
        (reco.cat && recoGenPlus == pos && recoGenMinus == neg);
    const int astat =
        preCount == 0 ? 1 : (preCount == 2 && prePos >= 0 && preNeg >= 0 ? 746 : 0);
    const int usePlus = preCount == 0 ? pos : prePos;
    const int useMinus = preCount == 0 ? neg : preNeg;

    // Prefer the decay matched to the reco candidate; otherwise highest-pT decay.
    if (isMatched || (!chosenMatched && double(pt[p]) > chosenPt)) {
      chosenParent = int(p);
      chosenPlus = usePlus;
      chosenMinus = useMinus;
      chosenAngleStatus = astat;
      chosenPt = double(pt[p]);
      chosenMatched = isMatched;
    }
  }

  if (chosenParent < 0)
    return out;

  out.matched = chosenMatched;
  out.angleStatus = chosenAngleStatus;
  wrem::PtEtaPhiMVector boson(pt[chosenParent], eta[chosenParent],
                              phi[chosenParent], mass[chosenParent]);
  out.pt = boson.Pt();
  out.y = boson.Rapidity();
  out.mass = boson.M();
  if (out.angleStatus) {
    auto mu = [&](int i) {
      return wrem::PtEtaPhiMVector(pt[i], eta[i], phi[i], muonMass);
    };
    auto angles =
        wrem::csSineCosThetaPhiTransported(mu(chosenPlus), mu(chosenMinus), boson);
    out.costheta = angles.costheta;
    out.phi = angles.phi();
  }
  return out;
}
} // namespace jpsi
#endif
