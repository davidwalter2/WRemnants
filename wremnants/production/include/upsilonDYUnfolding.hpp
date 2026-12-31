#ifndef WREMNANTS_UPSILON_DY_UNFOLDING_HPP
#define WREMNANTS_UPSILON_DY_UNFOLDING_HPP

#include "theoryTools.hpp"
#include "upsilonWeights.hpp"
#include <array>
#include <fstream>
#include <iomanip>

namespace upsilon {
struct DYTruth {
  int minus = -1, plus = -1, cell = -1;
  double pt = -1., y = 0., mass = -1.;
  wrem::CSVars cs{};
};

// The same status and ancestry preference as wrem::prefsrLeptons. Invalid
// histories are counted and routed to feed-in in a selected event.
template <class I, class S, class F, class M, class V>
DYTruth dyTruth(const I &id, const S &status, const F &flags, const M &mom,
                const V &pt, const V &eta, const V &phi, const V &mass,
                const std::vector<double> &ptEdges,
                const std::vector<double> &yEdges) {
  DYTruth t;
  std::array<int, 2> original{}, hard{};
  int nOrig = 0, nHard = 0;
  for (size_t j = 0; j < id.size(); ++j) {
    if (std::abs(id[j]) != 13)
      continue;
    const int k = mom[j];
    bool fromV = k >= 0 && size_t(k) < id.size() && id[k] == 23;
    bool photos = status[j] == 746 && fromV;
    if (photos) {
      if (nOrig < 2)
        original[nOrig] = j;
      ++nOrig;
    }
    if (photos || ((fromV || status[j] == 23) && (flags[j] & (1 << 8)))) {
      if (nHard < 2)
        hard[nHard] = j;
      ++nHard;
    }
  }
  if (nOrig != 2 && nHard != 2)
    return t;
  const auto &choice = nOrig == 2 ? original : hard;
  if (id[choice[0]] != -id[choice[1]])
    return t;
  t.minus = choice[id[choice[0]] < 0];
  t.plus = choice[id[choice[0]] > 0];
  auto p4 = [&](int j) {
    return wrem::PtEtaPhiMVector(pt[j], eta[j], phi[j],
                                 wrem::get_generator_mass(id[j], mass[j]));
  };
  const auto minus = p4(t.minus), plus = p4(t.plus);
  auto v = wrem::PxPyPzEVector(plus) + wrem::PxPyPzEVector(minus);
  t.pt = v.Pt();
  t.y = v.Rapidity();
  t.mass = v.M();
  if (!(t.mass >= 8. && t.mass < 12. && std::abs(t.y) < yEdges.back()))
    return t;
  auto p = std::upper_bound(ptEdges.begin(), ptEdges.end(), t.pt) -
           ptEdges.begin() - 1;
  auto y = std::upper_bound(yEdges.begin(), yEdges.end(), std::abs(t.y)) -
           yEdges.begin() - 1;
  if (p < 0 || y < 0 || size_t(p) >= ptEdges.size() - 1)
    throw std::range_error("DY truth bin");
  t.cell = p * (yEdges.size() - 1) + y;
  t.cs = wrem::csSineCosThetaPhi(plus, minus);
  return t;
}

template <class I, class M>
bool dyMatched(int stable, int before, const I &id, const M &mom) {
  if (stable < 0 || before < 0 || size_t(stable) >= id.size() ||
      id[stable] != id[before])
    return false;
  // PHOTOS status-746 siblings and stable daughters share a boson; copies
  // along the lepton branch are equivalent. Reject unrelated secondary muons.
  auto root = [&](int j) {
    for (size_t depth = 0; depth < id.size(); ++depth) {
      int k = mom[j];
      if (k < 0 || size_t(k) >= id.size() || id[k] != id[j])
        return j;
      j = k;
    }
    throw std::range_error("Cyclic DY generator ancestry");
  };
  int a = root(stable), b = root(before);
  return a == b || (mom[a] >= 0 && mom[a] == mom[b] && id[mom[a]] == 23);
}

template <class I, class S, class V>
double dyLHEMass(const I &id, const S &status, const V &pt, const V &eta,
                 const V &phi, const V &mass) {
  wrem::PxPyPzEVector v;
  int pos = 0, neg = 0;
  for (size_t j = 0; j < id.size(); ++j) {
    if (status[j] != 1 || std::abs(id[j]) != 13)
      continue;
    pos += id[j] < 0;
    neg += id[j] > 0;
    v += wrem::PxPyPzEVector(
        wrem::PtEtaPhiMVector(pt[j], eta[j], phi[j], mass[j]));
  }
  if (pos != 1 || neg != 1)
    throw std::range_error("Invalid LHE DY pair");
  return v.M();
}

struct DYMoments {
  static constexpr int nvars = 108, nh = 9, size = nh + 4 * nvars, nang = 24;
  std::vector<std::vector<double>> sums, angles;
  int nc;
  DYMoments(int slots, int cells)
      : sums(slots, std::vector<double>(cells * size)),
        angles(slots, std::vector<double>(cells * nang * nang)), nc(cells) {}
  // Book independently per RDF slot; central nine moments and the variation
  // shifts of the four measured moments are evaluated before any reco cuts.
  void fill(unsigned slot, const DYTruth &t, double w,
            const ROOT::RVec<float> &vars) {
    if (vars.size() != nvars || t.cell < 0)
      throw std::range_error("Invalid DY moment inputs");
    const auto m = wrem::csAngularMoments(t.cs, w);
    auto out = &sums.at(slot).at(t.cell * size);
    for (int h = 0; h < nh; ++h)
      out[h] += m(h);
    for (int j = 0; j < nvars; ++j) {
      double delta = double(vars[j]) - 1.;
      for (int h = 0; h < 4; ++h)
        out[nh + 4 * j + h] += delta * m(h);
    }
    const int c =
        std::clamp(int((t.cs.costheta + 1.) * .5 * nang), 0, nang - 1);
    const int p =
        std::clamp(int((t.cs.phi() + M_PI) / (2 * M_PI) * nang), 0, nang - 1);
    angles[slot][(t.cell * nang + c) * nang + p] += w;
  }
  void save(const std::string &base) const {
    auto write = [&](const auto &v, const std::string &name) {
      std::vector<double> out(v.front().size());
      for (const auto &s : v)
        for (size_t i = 0; i < out.size(); ++i)
          out[i] += s[i];
      std::ofstream file(base + name, std::ios::binary);
      file.write(reinterpret_cast<const char *>(out.data()),
                 out.size() * sizeof(double));
      if (!file)
        throw std::runtime_error("Failed to write DY moments");
    };
    write(sums, ".mom");
    write(angles, ".ang");
  }
};
} // namespace upsilon
#endif
