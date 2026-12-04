#ifndef WREMNANTS_RESPONSE_TABLE_HELPERS_H
#define WREMNANTS_RESPONSE_TABLE_HELPERS_H

// Tabulated muon momentum response q = (q/p)_reco / (q/p)_gen for given
// generated (class, pT, eta, charge), as written by
// scripts/corrections/make_response_table_splines.py (format version 1 or 2,
// see wremnants/production/response_table.py).
//
// The table has shape [NCLS, NPT, NETA, 2, NQ, NVAL], float32, with the last
// axis (F, f, fp, g, Gv) for version 1 (NVAL = 5) and (F, f, fp, g, Gv, fpp)
// for version 2 (NVAL = 6):
//   F  = CDF of q,  f = F',  fp = f'
//   g  = resolution derivative, so that the resolution-variation weight of a
//        muon is 1 + Delta * g(q) / f(q), Delta = change of the relative
//        sigma^2 of the curvature (as in SmearingUncertaintyHelperParametrized)
//   Gv = integral of g from the lower end of the q grid
//   fpp = f'' (version 2 only; 0 otherwise)
// Interpolation: linear in generated pT between the nodes, nearest
// generated-eta bin, generated-charge index 0 for negative
// and 1 for positive muons, linear in q on the uniform grid. Outside the q grid
// f, fp and g are 0, F is 0 below and 1 above, and Gv is 0 below and its last
// grid value above (so that Gv(hi) - Gv(lo) stays the integral of g over [lo,
// hi]).
// Outside the generated-pT node range or the generated-eta edges the muon gets
// no weight (as the TFLite model: weight 1, no bin probability), unless the
// helper is built with clamp = true, in which case the nearest node / bin is
// used.
//
// The table is copied once in the constructor and shared read-only between
// copies of the helper (and therefore between threads).

#include <ROOT/RVec.hxx>
#include <algorithm>
#include <array>
#include <cmath>
#include <eigen3/unsupported/Eigen/CXX11/Tensor>
#include <memory>
#include <stdexcept>
#include <utility>
#include <vector>

namespace wrem {

class ResponseTableHelper {
public:
  using out_t = ROOT::VecOps::RVec<std::pair<double, double>>;
  using values_t = std::array<double, 6>; // F, f, fp, g, Gv, fpp

  ResponseTableHelper(const ROOT::VecOps::RVec<float> &table,
                      const ROOT::VecOps::RVec<double> &pt_nodes,
                      const ROOT::VecOps::RVec<double> &eta_edges,
                      const double q0, const double dq, const int nq,
                      const int ncls, const int nval = 5,
                      const bool clamp = false)
      : table_(std::make_shared<const std::vector<float>>(table.begin(),
                                                          table.end())),
        pt_nodes_(pt_nodes.begin(), pt_nodes.end()),
        eta_edges_(eta_edges.begin(), eta_edges.end()), q0_(q0), dq_(dq),
        nq_(nq), ncls_(ncls), npt_(pt_nodes.size()),
        neta_(eta_edges.size() - 1), nval_(nval), clamp_(clamp) {
    if (nval_ != 5 && nval_ != 6) {
      throw std::runtime_error("ResponseTableHelper: 5 or 6 columns expected");
    }
    const std::size_t expected =
        std::size_t(ncls_) * npt_ * neta_ * 2 * std::size_t(nq_) * nval_;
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

  // whether the generated kinematics is inside the table (always with clamp)
  bool in_range(const double genPt, const double genEta) const {
    return clamp_ ||
           (genPt >= pt_nodes_.front() && genPt <= pt_nodes_.back() &&
            genEta >= eta_edges_.front() && genEta <= eta_edges_.back());
  }

  bool has_fpp() const { return nval_ == 6; }

  // (F, f, fp, g, Gv, fpp) at q (fpp = 0 for 5-column tables); no range check
  values_t eval(const int cls, const double genPt, const double genEta,
                const int charge, const double q) const {
    std::size_t ipt0, ipt1;
    double wpt1;
    pt_interp(genPt, ipt0, ipt1, wpt1);
    const std::size_t ieta = eta_index(genEta);
    const std::size_t ich = charge > 0 ? 1 : 0;

    values_t res{0., 0., 0., 0., 0., 0.};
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
    for (std::size_t iv = 0; iv < nval_; ++iv) {
      const double v0 = (1. - wq1) * at(cls, ipt0, ieta, ich, iq, iv) +
                        wq1 * at(cls, ipt0, ieta, ich, iq + 1, iv);
      const double v1 = (1. - wq1) * at(cls, ipt1, ieta, ich, iq, iv) +
                        wq1 * at(cls, ipt1, ieta, ich, iq + 1, iv);
      res[iv] = (1. - wpt1) * v0 + wpt1 * v1;
    }
    return res;
  }

  // (F(hi) - F(lo), Gv(hi) - Gv(lo)): probability of q in [q_lo, q_hi] and
  // the integral of g over it; (0, 0) outside the table range
  std::pair<double, double> binprob(const int cls, const double genPt,
                                    const double genEta, const int charge,
                                    const double q_lo,
                                    const double q_hi) const {
    if (!in_range(genPt, genEta)) {
      return std::make_pair(0., 0.);
    }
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
    if (!in_range(genPt, genEta)) {
      return std::make_pair(0., 0.);
    }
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
  // linear interpolation weights in generated pT (nearest node outside)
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
            nval_ +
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
  std::size_t nval_;
  bool clamp_;
};

// Resolution parameters of SmearingUncertaintyHelperParametrized: data
// parameters (a, c, b, d) per resolution-eta bin, sigma^2_rel = a + c pT^2 +
// b / (1 + d / pT^2), and their NVar eigenvariations. delta(ieta, k, pT) =
// sigmasqvar_k - sigmasqnom, the change of the relative sigma^2 of the
// curvature.
template <std::size_t NVar> class ResolutionVariations {
public:
  ResolutionVariations(const ROOT::VecOps::RVec<double> &res_eta_edges,
                       const ROOT::VecOps::RVec<double> &pdata,
                       const ROOT::VecOps::RVec<double> &pvar)
      : res_eta_edges_(res_eta_edges.begin(), res_eta_edges.end()),
        pdata_(pdata.begin(), pdata.end()), pvar_(pvar.begin(), pvar.end()) {
    const std::size_t neta = res_eta_edges_.size() - 1;
    if (pdata_.size() != 4 * neta || pvar_.size() != 4 * neta * NVar) {
      throw std::runtime_error("ResolutionVariations: inconsistent inputs");
    }
  }

  // resolution-eta bin, clamped
  std::size_t ieta(const double eta) const {
    const long ie = long(std::upper_bound(res_eta_edges_.begin(),
                                          res_eta_edges_.end(), eta) -
                         res_eta_edges_.begin()) -
                    1;
    return std::size_t(std::clamp(ie, 0L, long(res_eta_edges_.size()) - 2));
  }

  double delta(const std::size_t ie, const std::size_t k,
               const double pt) const {
    auto s2 = [pt](double a, double c, double b, double d) {
      return a + c * pt * pt + b / (1. + d / pt / pt);
    };
    auto P = [&](std::size_t ip) { return pvar_[(4 * ie + ip) * NVar + k]; };
    return s2(P(0), P(1), P(2), P(3)) - s2(pdata_[4 * ie], pdata_[4 * ie + 1],
                                           pdata_[4 * ie + 2],
                                           pdata_[4 * ie + 3]);
  }

  // D_k(q) = delta_k(pT(q)) q^2 with pT(q) = pgen / (q cosh eta_reco): change
  // of the absolute variance of q, and its first two derivatives in q
  // (central differences)
  std::array<double, 3> D(const std::size_t ie, const std::size_t k,
                          const double q, const double pgen,
                          const double coshreco) const {
    const double h = 1e-3 * q;
    auto Dq = [&](double x) {
      return delta(ie, k, pgen / (x * coshreco)) * x * x;
    };
    const double d0 = Dq(q), dp = Dq(q + h), dm = Dq(q - h);
    return {d0, (dp - dm) / (2. * h), (dp - 2. * d0 + dm) / (h * h)};
  }

private:
  std::vector<double> res_eta_edges_;
  std::vector<double> pdata_;
  std::vector<double> pvar_;
};

// Point weights of the 72 resolution variations from a response table, the
// product over the muons times the nominal weight, each muon weight clipped to
// [-10, 10] as in SmearingUncertaintyHelperParametrized.
//   exact = false ("chain"): w = 1 + delta_k(eta_reco, pT_reco) g/f, identical
//     to SplinesDifferentialWeightsHelper +
//     SmearingUncertaintyHelperParametrized with the table in place of the
//     TFLite model
//   exact = true: w = 1 + [D'' f + 2 D' fp + D fpp] / (2 f), the first-order
//     change of the density of q when the absolute variance of q changes by
//     D_k(q) = delta_k(pT(q)) q^2 (needs a 6-column table)
// Muons outside the table range, with f <= 0 or a charge flip get weight 1.
template <std::size_t NVar> class ResponseTableResolutionHelper {
public:
  using out_tensor_t = Eigen::TensorFixedSize<double, Eigen::Sizes<NVar>>;

  ResponseTableResolutionHelper(const ResponseTableHelper &table,
                                const ResolutionVariations<NVar> &res,
                                const int cls, const bool exact)
      : table_(std::make_shared<const ResponseTableHelper>(table)),
        res_(std::make_shared<const ResolutionVariations<NVar>>(res)),
        cls_(cls), exact_(exact) {
    if (exact_ && !table_->has_fpp()) {
      throw std::runtime_error("ResponseTableResolutionHelper: the exact "
                               "convention needs a table with fpp");
    }
  }

  out_tensor_t operator()(const ROOT::VecOps::RVec<float> &recPts,
                          const ROOT::VecOps::RVec<float> &recEtas,
                          const ROOT::VecOps::RVec<int> &recCharges,
                          const ROOT::VecOps::RVec<float> &genPts,
                          const ROOT::VecOps::RVec<float> &genEtas,
                          const ROOT::VecOps::RVec<int> &genCharges,
                          const double nominal_weight = 1.0) const {
    out_tensor_t res;
    res.setConstant(nominal_weight);
    for (std::size_t i = 0; i < recPts.size(); ++i) {
      const double recPt = recPts[i], recEta = recEtas[i];
      const double genPt = genPts[i], genEta = genEtas[i];
      if (recCharges[i] != genCharges[i] || !table_->in_range(genPt, genEta)) {
        continue;
      }
      const double c = std::cosh(recEta);
      const double pgen = genPt * std::cosh(genEta);
      const double q = pgen / (recPt * c);
      const auto v = table_->eval(cls_, genPt, genEta, genCharges[i], q);
      if (!(v[1] > 0.)) {
        continue;
      }
      const std::size_t ie = res_->ieta(recEta);
      for (std::size_t k = 0; k < NVar; ++k) {
        double w;
        if (exact_) {
          const auto d = res_->D(ie, k, q, pgen, c);
          w = 1. + (d[2] * v[1] + 2. * d[1] * v[2] + d[0] * v[5]) / (2. * v[1]);
        } else {
          w = 1. + res_->delta(ie, k, recPt) * v[3] / v[1];
        }
        if (!std::isfinite(w)) {
          w = 1.;
        }
        res(k) *= std::clamp(w, -10., 10.);
      }
    }
    return res;
  }

private:
  std::shared_ptr<const ResponseTableHelper> table_;
  std::shared_ptr<const ResolutionVariations<NVar>> res_;
  int cls_;
  bool exact_;
};

// Folded resolution variation templates. Every selected muon matched to a
// generator muon contributes to EVERY reconstructed-pT bin b of its eta and
// charge bin its expected change under variation k,
//   w_event Delta_k(eta_reco, pT centre of b) [Gv(q_hi,b) - Gv(q_lo,b)],
// with q_lo = p_gen / (pT_hi,b cosh eta_reco), q_hi = p_gen / (pT_lo,b cosh
// eta_reco), instead of a weight in the bin it landed in ("chain" convention,
// Delta_k from ResolutionVariations). With exact = true (6-column tables) the
// contribution is the exact first-order change of the bin probability,
// w_event 1/2 [D' f + D fp](q_hi) - (q_lo), D_k(q) = delta_k(pT(q)) q^2.
//
// With ipw = true the contribution is divided by the probability that the
// reconstructed pT of the muon falls inside the histogram pT range,
// P_window = F(q at the lowest pT edge) - F(q at the highest pT edge), floored
// at pwindow_floor: muons are only selected inside the range, so each selected
// muon stands for 1 / P_window muons with the same generator kinematics
// (inverse-probability weighting). All other reconstructed quantities are
// taken at their realised values, which is an approximation.
template <std::size_t NPt, std::size_t NVar> class FoldedResolutionHelper {
public:
  using out_tensor_t = Eigen::TensorFixedSize<double, Eigen::Sizes<NPt, NVar>>;

  FoldedResolutionHelper(const ResponseTableHelper &table, const int cls,
                         const ROOT::VecOps::RVec<double> &pt_edges,
                         const ResolutionVariations<NVar> &res, const bool ipw,
                         const double pwindow_floor, const bool exact = false)
      : table_(std::make_shared<const ResponseTableHelper>(table)), cls_(cls),
        pt_edges_(pt_edges.begin(), pt_edges.end()),
        res_(std::make_shared<const ResolutionVariations<NVar>>(res)),
        ipw_(ipw), pwindow_floor_(pwindow_floor), exact_(exact) {
    if (pt_edges_.size() != NPt + 1) {
      throw std::runtime_error("FoldedResolutionHelper: inconsistent inputs");
    }
    if (exact_ && !table_->has_fpp()) {
      throw std::runtime_error("FoldedResolutionHelper: the exact convention "
                               "needs a table with fpp");
    }
  }

  // q = qop_reco / qop_gen at reconstructed transverse momentum pt
  static double qat(const double pt, const double pgen, const double coshreco) {
    return pgen / (pt * coshreco);
  }

  out_tensor_t operator()(const float recEta, const int recCharge,
                          const bool matched, const float genPt,
                          const float genEta, const int genCharge,
                          const double weight) const {
    out_tensor_t res;
    res.setZero();
    if (!matched || recCharge != genCharge ||
        !table_->in_range(genPt, genEta)) {
      return res;
    }
    const std::size_t ie = res_->ieta(recEta);
    const double pgen = genPt * std::cosh(genEta);
    const double c = std::cosh(recEta);
    double scale = weight;
    if (ipw_) {
      const double pw = table_
                            ->binprob(cls_, genPt, genEta, genCharge,
                                      qat(pt_edges_.back(), pgen, c),
                                      qat(pt_edges_.front(), pgen, c))
                            .first;
      scale /= std::max(pw, pwindow_floor_);
    }
    if (exact_) {
      // delta P_b = 1/2 [D' f + D fp] at q_hi minus at q_lo; the bin edges are
      // shared, so evaluate 1/2 [D' f + D fp] once per pT edge
      std::array<std::array<double, NVar>, NPt + 1> edge;
      for (std::size_t j = 0; j <= NPt; ++j) {
        const double q = qat(pt_edges_[j], pgen, c);
        const auto v = table_->eval(cls_, genPt, genEta, genCharge, q);
        for (std::size_t k = 0; k < NVar; ++k) {
          const auto d = res_->D(ie, k, q, pgen, c);
          edge[j][k] = 0.5 * (d[1] * v[1] + d[0] * v[2]);
        }
      }
      // q decreases with pT: q_hi at the lower edge b, q_lo at b + 1
      for (std::size_t b = 0; b < NPt; ++b) {
        for (std::size_t k = 0; k < NVar; ++k) {
          res(b, k) = scale * (edge[b][k] - edge[b + 1][k]);
        }
      }
      return res;
    }
    for (std::size_t b = 0; b < NPt; ++b) {
      const double dG = table_
                            ->binprob(cls_, genPt, genEta, genCharge,
                                      qat(pt_edges_[b + 1], pgen, c),
                                      qat(pt_edges_[b], pgen, c))
                            .second;
      const double ptc = 0.5 * (pt_edges_[b] + pt_edges_[b + 1]);
      for (std::size_t k = 0; k < NVar; ++k) {
        res(b, k) = scale * res_->delta(ie, k, ptc) * dG;
      }
    }
    return res;
  }

private:
  std::shared_ptr<const ResponseTableHelper> table_;
  int cls_;
  std::vector<double> pt_edges_;
  std::shared_ptr<const ResolutionVariations<NVar>> res_;
  bool ipw_;
  double pwindow_floor_;
  bool exact_;
};

} // namespace wrem

#endif
