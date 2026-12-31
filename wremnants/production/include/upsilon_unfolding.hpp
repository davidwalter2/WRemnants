#ifndef WREMNANTS_UPSILON_UNFOLDING_HPP
#define WREMNANTS_UPSILON_UNFOLDING_HPP

#include "csVariables.hpp"
#include <algorithm>
#include <cmath>
#include <limits>

namespace upsilon {
constexpr double nan = std::numeric_limits<double>::quiet_NaN();
constexpr double muonMass = 0.1056583755;

struct Candidate {
  int cat = 0, plus = -1, minus = -1;
  double pt = nan, y = nan, mass = nan, costheta = nan, phi = nan;
};

// Arne Reimers' NanoV15 muon_eta routing. Geometry assigns the trigger path.
template <class P, class Q>
Candidate select(const P &pt, const P &eta, const P &phi, const Q &q,
                 bool barrelHLT, bool highHLT, double barrelMaxY = 1.25,
                 bool requireMassWindow = true) {
  Candidate out;
  if (pt.size() != 2 || eta.size() != 2 || phi.size() != 2 || q.size() != 2)
    return out;
  if (std::abs(q[0]) != 1 || q[0] != -q[1])
    return out;
  for (int i = 0; i < 2; ++i)
    if (!(pt[i] > 1 && pt[i] < 100 && std::abs(eta[i]) < 2.4))
      return out;
  out.plus = q[0] > 0 ? 0 : 1;
  out.minus = 1 - out.plus;
  auto p4 = [&](int i) {
    return wrem::PtEtaPhiMVector(pt[i], eta[i], phi[i], muonMass);
  };
  auto plus = p4(out.plus), minus = p4(out.minus);
  auto pair = plus + minus;
  out.mass = pair.M();
  if (requireMassWindow && !(out.mass > 8.8 && out.mass < 10.8))
    return out;
  out.pt = pair.Pt();
  out.y = pair.Rapidity();
  if (std::max(std::abs(eta[0]), std::abs(eta[1])) < 1.4) {
    if (barrelHLT && std::abs(out.y) < barrelMaxY &&
        std::abs(eta[0] - eta[1]) < 1.8 && out.pt >= 13)
      out.cat = 1;
  } else if (highHLT && out.pt > 13 && std::max(pt[0], pt[1]) > 13 &&
             std::min(pt[0], pt[1]) > 6) {
    out.cat = 2;
  }
  if (out.cat) {
    auto angles = wrem::csSineCosThetaPhi(plus, minus);
    out.costheta = angles.costheta;
    out.phi = angles.phi();
  }
  return out;
}

struct Truth {
  int state = 0, ndecays = 0, angleStatus = 0;
  bool matched = false;
  double pt = nan, y = nan, costheta = nan, phi = nan, mass = nan;
};

inline int state(int id) {
  return id == 553 ? 1 : id == 100553 ? 2 : id == 200553 ? 3 : 0;
}

// Trace through same-sign muon copies only. A cascade via another particle
// is not a direct dimuon decay of the proposed parent.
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
            const Candidate &reco, int requiredState = 0) {
  Truth out;
  int parent = -1, plus = -1, minus = -1, stablePlus = -1, stableMinus = -1;
  for (size_t p = 0; p < id.size(); ++p) {
    if (!state(id[p]) || (requiredState && state(id[p]) != requiredState))
      continue;
    int pos = -1, neg = -1, prePos = -1, preNeg = -1, stableCount = 0,
        preCount = 0;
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
    parent = p;
    stablePlus = pos;
    stableMinus = neg;
    // PHOTOS preserves the original muons as status 746 when it changes
    // the decay. For unmodified decays the two stable daughters suffice.
    out.angleStatus =
        preCount == 0 ? 1
                      : (preCount == 2 && prePos >= 0 && preNeg >= 0 ? 746 : 0);
    plus = preCount == 0 ? pos : prePos;
    minus = preCount == 0 ? neg : preNeg;
  }
  if (out.ndecays != 1) {
    out.angleStatus = 0;
    return out;
  }
  out.state = state(id[parent]);
  wrem::PtEtaPhiMVector boson(pt[parent], eta[parent], phi[parent],
                              mass[parent]);
  out.pt = boson.Pt();
  out.y = boson.Rapidity();
  out.mass = boson.M();
  if (reco.cat && genIdx.size() == 2)
    out.matched = firstMuon(genIdx[reco.plus], -13, id, mother) == stablePlus &&
                  firstMuon(genIdx[reco.minus], 13, id, mother) == stableMinus;
  if (out.angleStatus) {
    auto mu = [&](int i) {
      return wrem::PtEtaPhiMVector(pt[i], eta[i], phi[i], muonMass);
    };
    auto angles =
        wrem::csSineCosThetaPhiTransported(mu(plus), mu(minus), boson);
    out.costheta = angles.costheta;
    out.phi = angles.phi();
  }
  return out;
}
} // namespace upsilon
#endif
