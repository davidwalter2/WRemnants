#ifndef WREMNANTS_RESPONSE_TABLE_HELPERS_H
#define WREMNANTS_RESPONSE_TABLE_HELPERS_H

// Tabulated muon momentum response q = (q/p)_reco / (q/p)_gen for given
// generated (class, pT, eta, charge), as written by
// scripts/corrections/make_response_table_splines.py (format version 1, see
// wremnants/production/response_table.py).
//
// The table has shape [NCLS, NPT, NETA, 2, NQ, 5], float32, with the last axis
// (F, f, fp, g, Gv):
//   F  = CDF of q,  f = F',  fp = f'
//   g  = resolution derivative, so that the resolution-variation weight of a
//        muon is 1 + Delta * g(q) / f(q), Delta = change of the relative
//        sigma^2 of the curvature (as in SmearingUncertaintyHelperParametrized)
//   Gv = integral of g from the lower end of the q grid
// Interpolation: linear in generated pT between the nodes (clamped outside),
// nearest generated-eta bin (clamped), generated-charge index 0 for negative
// and 1 for positive muons, linear in q on the uniform grid. Outside the q grid
// f, fp and g are 0, F is 0 below and 1 above, and Gv is 0 below and its last
// grid value above (so that Gv(hi) - Gv(lo) stays the integral of g over [lo,
// hi]).
//
// The table is copied once in the constructor and shared read-only between
// copies of the helper (and therefore between threads).

#include <ROOT/RVec.hxx>
#include <algorithm>
#include <array>
#include <cmath>
#include <memory>
#include <stdexcept>
#include <utility>
#include <vector>

namespace wrem {

class ResponseTableHelper {
public:
  using out_t = ROOT::VecOps::RVec<std::pair<double, double>>;
  using values_t = std::array<double, 5>; // F, f, fp, g, Gv

  static constexpr std::size_t nval = 5;

  ResponseTableHelper(const ROOT::VecOps::RVec<float> &table,
                      const ROOT::VecOps::RVec<double> &pt_nodes,
                      const ROOT::VecOps::RVec<double> &eta_edges,
                      const double q0, const double dq, const int nq,
                      const int ncls)
      : table_(std::make_shared<const std::vector<float>>(table.begin(),
                                                          table.end())),
        pt_nodes_(pt_nodes.begin(), pt_nodes.end()),
        eta_edges_(eta_edges.begin(), eta_edges.end()), q0_(q0), dq_(dq),
        nq_(nq), ncls_(ncls), npt_(pt_nodes.size()),
        neta_(eta_edges.size() - 1) {
    const std::size_t expected =
        std::size_t(ncls_) * npt_ * neta_ * 2 * std::size_t(nq_) * nval;
    if (table_->size() != expected) {
      throw std::runtime_error("ResponseTableHelper: table size mismatch");
    }
  }

  // nearest generated-eta bin, clamped
  std::size_t eta_index(const double eta) const {
    const auto it = std::upper_bound(eta_edges_.begin(), eta_edges_.end(), eta);
    const long i = long(it - eta_edges_.begin()) - 1;
    return std::size_t(std::clamp(i, 0L, long(neta_) - 1));
  }

  // (F, f, fp, g, Gv) at q
  values_t eval(const int cls, const double genPt, const double genEta,
                const int charge, const double q) const {
    std::size_t ipt0, ipt1;
    double wpt1;
    pt_interp(genPt, ipt0, ipt1, wpt1);
    const std::size_t ieta = eta_index(genEta);
    const std::size_t ich = charge > 0 ? 1 : 0;

    values_t res{0., 0., 0., 0., 0.};
    const double u = (q - q0_) / dq_;
    if (!(u >= 0.)) {
      // below the grid (or nan): everything 0
      return res;
    }
    if (u >= double(nq_ - 1)) {
      // above the grid: F = 1, Gv = last value, densities 0
      res[0] = 1.;
      res[4] = (1. - wpt1) * at(cls, ipt0, ieta, ich, nq_ - 1, 4) +
               wpt1 * at(cls, ipt1, ieta, ich, nq_ - 1, 4);
      return res;
    }
    const std::size_t iq = std::size_t(u);
    const double wq1 = u - double(iq);
    for (std::size_t iv = 0; iv < nval; ++iv) {
      const double v0 = (1. - wq1) * at(cls, ipt0, ieta, ich, iq, iv) +
                        wq1 * at(cls, ipt0, ieta, ich, iq + 1, iv);
      const double v1 = (1. - wq1) * at(cls, ipt1, ieta, ich, iq, iv) +
                        wq1 * at(cls, ipt1, ieta, ich, iq + 1, iv);
      res[iv] = (1. - wpt1) * v0 + wpt1 * v1;
    }
    return res;
  }

  // (F(hi) - F(lo), Gv(hi) - Gv(lo)): probability of q in [q_lo, q_hi] and
  // the integral of g over it
  std::pair<double, double> binprob(const int cls, const double genPt,
                                    const double genEta, const int charge,
                                    const double q_lo,
                                    const double q_hi) const {
    const values_t lo = eval(cls, genPt, genEta, charge, q_lo);
    const values_t hi = eval(cls, genPt, genEta, charge, q_hi);
    return std::make_pair(hi[0] - lo[0], hi[4] - lo[4]);
  }

  // drop-in for one muon with the conventions of
  // SplinesDifferentialWeightsHelper: first = (-fp/f) / qop_gen,
  // second = (g/f) / qop_reco^2
  std::pair<double, double>
  response_weight(const int cls, const float recPt, const float recEta,
                  const int recCharge, const float genPt, const float genEta,
                  const int genCharge) const {
    const double qoprec = recCharge * 1. / (recPt * std::cosh(recEta));
    const double qopgen = genCharge * 1. / (genPt * std::cosh(genEta));
    const double q = qoprec / qopgen;
    const values_t v = eval(cls, genPt, genEta, genCharge, q);
    double dweightdscale = -v[2] / v[1] / qopgen;
    double dweightdsigmasq = v[3] / v[1] / qoprec / qoprec;
    // as in the TFLite model: zero where the density gives no finite weight
    if (!(v[1] > 0.) || !std::isfinite(dweightdscale)) {
      dweightdscale = 0.;
    }
    if (!(v[1] > 0.) || !std::isfinite(dweightdsigmasq)) {
      dweightdsigmasq = 0.;
    }
    return std::make_pair(dweightdscale, dweightdsigmasq);
  }

  // drop-in for SplinesDifferentialWeightsHelper (class 0)
  out_t operator()(const ROOT::VecOps::RVec<float> &recPts,
                   const ROOT::VecOps::RVec<float> &recEtas,
                   const ROOT::VecOps::RVec<int> &recCharges,
                   const ROOT::VecOps::RVec<float> &genPts,
                   const ROOT::VecOps::RVec<float> &genEtas,
                   const ROOT::VecOps::RVec<int> &genCharges) const {
    out_t res;
    res.reserve(recPts.size());
    for (std::size_t i = 0; i < recPts.size(); ++i) {
      res.emplace_back(response_weight(0, recPts[i], recEtas[i], recCharges[i],
                                       genPts[i], genEtas[i], genCharges[i]));
    }
    return res;
  }

  int ncls() const { return ncls_; }

private:
  // linear interpolation weights in generated pT, clamped outside the nodes
  void pt_interp(const double pt, std::size_t &i0, std::size_t &i1,
                 double &w1) const {
    if (npt_ == 1 || !(pt > pt_nodes_.front())) {
      i0 = i1 = 0;
      w1 = 0.;
      return;
    }
    if (pt >= pt_nodes_.back()) {
      i0 = i1 = npt_ - 1;
      w1 = 0.;
      return;
    }
    const auto it = std::upper_bound(pt_nodes_.begin(), pt_nodes_.end(), pt);
    i1 = std::size_t(it - pt_nodes_.begin());
    i0 = i1 - 1;
    w1 = (pt - pt_nodes_[i0]) / (pt_nodes_[i1] - pt_nodes_[i0]);
  }

  double at(const int cls, const std::size_t ipt, const std::size_t ieta,
            const std::size_t ich, const std::size_t iq,
            const std::size_t iv) const {
    const std::size_t idx =
        ((((std::size_t(cls) * npt_ + ipt) * neta_ + ieta) * 2 + ich) * nq_ +
         iq) *
            nval +
        iv;
    return (*table_)[idx];
  }

  std::shared_ptr<const std::vector<float>> table_;
  std::vector<double> pt_nodes_;
  std::vector<double> eta_edges_;
  double q0_;
  double dq_;
  int nq_;
  int ncls_;
  std::size_t npt_;
  std::size_t neta_;
};

} // namespace wrem

#endif
