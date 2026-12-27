#ifndef WREMNANTS_MUON_EFFICIENCIES_INSITU_H
#define WREMNANTS_MUON_EFFICIENCIES_INSITU_H

#include <algorithm>
#include <array>
#include <boost/histogram/axis.hpp>
#include <cmath>
#include <eigen3/unsupported/Eigen/CXX11/Tensor>
#include <memory>
#include <sstream>
#include <stdexcept>
#include <vector>

namespace wrem {

// In-situ muon efficiency helper for the W/Z muon analyses.
//
// Floats the ID (idip), HLT (trigger) and Iso efficiency data/MC scale
// factors as Chebyshev polynomials, decorrelated per NEta-bin probe-eta:
//   IDIP    : 1D in pt, charge-dependent  -> NCoeffPt per (eta, q)
//   Trigger : 2D in (pt, ut), charge-dep  -> NCoeffPt*NCoeffUt per (eta, q)
//   Iso     : 2D in (pt, ut), charge-incl -> NCoeffPt*NCoeffUt per (eta)
// matching the SMP-23-002 measurement variables.
//
//   xtilde_pt = 2*(clamp(pt,ptmin,ptmax)-ptmin)/(ptmax-ptmin) - 1
//   xtilde_ut = 2*(clamp(ut,utmin,utmax)-utmin)/(utmax-utmin) - 1
//   P_X = sum_k [, m] theta_{X,etaBin,[q],k[,m]} T_k(x_pt) [T_m(x_ut)]
//
// LINEAR parameterisation: the data/MC scale factor of a PASSING leg is the
// Chebyshev polynomial directly,
//   f_pass = SF = 1 + P_X.
// With the MC efficiency eMC = effMC_X(pt,eta,q[,ut]) (clamped to
// (0, effMC_max] so 1-eMC > 0), the implied data efficiency is eMC*SF and a
// FAILING leg contributes the ratio of fail efficiencies
//   f_fail = (1 - eMC*SF) / (1 - eMC).
// The coefficients are unconstrained, so the fit can reach eMC*SF >= 1, a
// negative fail probability, where little data constrains it. SF is therefore
// capped such that f_fail >= failFloor (see sf_capped). The cap acts on the
// pass and the fail factor alike, so eMC*f_pass + (1-eMC)*f_fail = 1
// everywhere. Below the cap the passing-leg weight does not depend on the MC
// efficiency: the coefficients are a pure data/MC ratio that transfers across
// analyses, and each histmaker uses its own effMC (W effMC for the single-muon
// analysis, Z tag-and-probe effMC for the dilepton). At theta = 0: f_pass =
// f_fail = 1. 1 + P <= 0 throws.
//
// rabbit treats every output-tensor bin as an independent linearised
// (log-normal) nuisance around the nominal. We store per coefficient the
// analytic first-order response:
//   res(c) = w_nom * exp( delta * d lnW / d theta_c )
// with, per step, d ln f / d theta_c = basis_c / SF (pass) or
// -eMC*basis_c / (1 - eMC*SF) (fail), basis_c = T_k(x_pt) [* T_m(x_ut)].
// The fail derivative reaches eMC/((1-eMC)*failFloor), O(1e4), and the template
// of a bin averages exp(delta * derivative) over its events. delta is therefore
// a numerical step that has to be tiny for the log of that average to be linear
// in delta. It does not set the units of the fit parameters: the fit input
// rescales the response to insitu_unit (muon_efficiencies_insitu.py).
//
// category: 0 = nominal, 1 = failIso, 2 = failHLT, 3 = failID.
//
// Two concrete helpers share the same implementation through a common base:
//   - muon_insitu_efficiency_helper          (two-leg, Z dilepton): probe +
//       tag muon variables; the tag leg always passes idip & trigger (the
//       dilepton tag-and-probe topology), iso is never tested on the tag.
//   - muon_insitu_efficiency_helper_singleleg (single-leg, W single muon):
//       only the probe (the single good muon) contributes; there is no tag
//       leg. Use category 0 (nominal) for signal muons that pass idip,
//       trigger and iso.
// Each derived class exposes a single operator() (distinct signatures) so the
// RDF backend dispatches unambiguously.

template <int NEta, int NCoeffPt, int NCoeffUt, typename HIST_IDIP,
          typename HIST_TRIG, typename HIST_ISO>
class muon_insitu_efficiency_helper_base {
public:
  static_assert(NCoeffPt <= 4, "Chebyshev pt order > 3 not implemented");
  static_assert(NCoeffUt <= 4, "Chebyshev ut order > 3 not implemented");

  // flat index layout: [ idip | trigger | iso ]
  static constexpr int NCoeff2D = NCoeffPt * NCoeffUt;
  static constexpr int nID = NEta * 2 * NCoeffPt;  // (eta, q) x pt
  static constexpr int nHLT = NEta * 2 * NCoeff2D; // (eta, q) x pt x ut
  static constexpr int nIso = NEta * NCoeff2D;     // eta x pt x ut
  static constexpr int NSF = nID + nHLT + nIso;

  using tensor_t = Eigen::TensorFixedSize<double, Eigen::Sizes<NSF>>;

  // theta_central (optional, last arg): the accumulated central Chebyshev
  // coefficients for the iterative fit. Empty -> all zero (SF=1, linearise
  // around the nominal == iteration 0). Otherwise the variations are
  // linearised, and the MC reweighted (via central_weight), around
  // f_pass = 1 + P(theta_central).
  //
  // A single effMC triplet: it enters the fail factor of the probe and, for
  // both legs, the cap of the scale factor.
  muon_insitu_efficiency_helper_base(
      HIST_IDIP &&effMC_idip, HIST_TRIG &&effMC_trig, HIST_ISO &&effMC_iso,
      double ptmin, double ptmax, double utmin, double utmax,
      double delta = 1e-6, double effMC_max = 0.9999, double fail_floor = 0.05,
      const std::vector<double> &theta_central = {})
      : effMC_idip_(std::make_shared<const HIST_IDIP>(std::move(effMC_idip))),
        effMC_trig_(std::make_shared<const HIST_TRIG>(std::move(effMC_trig))),
        effMC_iso_(std::make_shared<const HIST_ISO>(std::move(effMC_iso))),
        ptmin_(ptmin), ptmax_(ptmax), utmin_(utmin), utmax_(utmax),
        delta_(delta), effMC_max_(effMC_max), fail_floor_(fail_floor) {
    if (theta_central.empty()) {
      theta_central_.fill(0.0);
    } else {
      for (int i = 0; i < NSF; ++i)
        theta_central_[i] = theta_central[i];
    }
  }

protected:
  enum Step { IDIP = 0, TRIG = 1, ISO = 2 };

  // Shared response computation. WithTag adds the (always-passing idip &
  // trigger) tag leg at compile time; for the single-leg helper it is elided.
  // Nonprompt legs (is_prompt == false) are left untouched (zero gradient,
  // factor 1) so prompt-muon scale factors and fail-factor derivatives are
  // never applied to fake or heavy-flavor muons.
  template <bool WithTag>
  tensor_t compute(float probe_pt, float probe_eta, int probe_charge,
                   float probe_ut, bool probe_is_prompt, float tag_pt,
                   float tag_eta, int tag_charge, float tag_ut,
                   bool tag_is_prompt, int category,
                   double nominal_weight) const {

    tensor_t res;
    res.setConstant(nominal_weight);

    std::array<double, NSF> grad;
    grad.fill(0.0);

    // tag leg always passes idip and trigger (two-leg topology only)
    if constexpr (WithTag) {
      if (tag_is_prompt) {
        accumulate(grad, tag_pt, tag_eta, tag_charge, tag_ut, IDIP, true);
        accumulate(grad, tag_pt, tag_eta, tag_charge, tag_ut, TRIG, true);
      }
    }

    if (probe_is_prompt) {
      switch (category) {
      case 0: // nominal: probe passes idip, trigger, iso
        accumulate(grad, probe_pt, probe_eta, probe_charge, probe_ut, IDIP,
                   true);
        accumulate(grad, probe_pt, probe_eta, probe_charge, probe_ut, TRIG,
                   true);
        accumulate(grad, probe_pt, probe_eta, probe_charge, probe_ut, ISO,
                   true);
        break;
      case 1: // failIso: probe passes idip, trigger, fails iso
        accumulate(grad, probe_pt, probe_eta, probe_charge, probe_ut, IDIP,
                   true);
        accumulate(grad, probe_pt, probe_eta, probe_charge, probe_ut, TRIG,
                   true);
        accumulate(grad, probe_pt, probe_eta, probe_charge, probe_ut, ISO,
                   false);
        break;
      case 2: // failHLT: probe passes idip, fails trigger
        accumulate(grad, probe_pt, probe_eta, probe_charge, probe_ut, IDIP,
                   true);
        accumulate(grad, probe_pt, probe_eta, probe_charge, probe_ut, TRIG,
                   false);
        break;
      case 3: // failID: probe fails idip
        accumulate(grad, probe_pt, probe_eta, probe_charge, probe_ut, IDIP,
                   false);
        break;
      default:
        break;
      }
    }

    // store the per-coefficient log-normal response w_nom * exp(delta*dlnW/dt)
    for (int i = 0; i < NSF; ++i) {
      if (grad[i] != 0.0)
        res(i) = nominal_weight * std::exp(delta_ * grad[i]);
    }
    return res;
  }

  // Evaluate one leg/step: fill ``basis`` with the basis functions, set
  // ``ncoef`` to how many of them this step uses, ``off``
  // to the flat parameter offset of its block, and ``Pval`` to the polynomial
  // value P(theta_central) (the passing SF is 1+Pval). Shared by accumulate
  // (gradient) and central_factor (reweight) so both linearise around the SAME
  // point -> self-consistent fit.
  void eval_leg(float pt, float eta, int charge, float ut, Step step,
                double basis[NCoeff2D], int &ncoef, int &off,
                double &Pval) const {
    double p = pt;
    if (p < ptmin_)
      p = ptmin_;
    if (p > ptmax_)
      p = ptmax_;
    const double xpt = 2.0 * (p - ptmin_) / (ptmax_ - ptmin_) - 1.0;
    double Tpt[4];
    Tpt[0] = 1.0;
    Tpt[1] = xpt;
    Tpt[2] = 2.0 * xpt * xpt - 1.0;
    Tpt[3] = 4.0 * xpt * xpt * xpt - 3.0 * xpt;

    double Tut[4] = {1.0, 0.0, 0.0, 0.0};
    if (step != IDIP) {
      double u = ut;
      if (u < utmin_)
        u = utmin_;
      if (u > utmax_)
        u = utmax_;
      const double xut = 2.0 * (u - utmin_) / (utmax_ - utmin_) - 1.0;
      Tut[1] = xut;
      Tut[2] = 2.0 * xut * xut - 1.0;
      Tut[3] = 4.0 * xut * xut * xut - 3.0 * xut;
    }

    int b = effMC_idip_->template axis<0>().index(eta);
    if (b < 0)
      b = 0;
    if (b >= NEta)
      b = NEta - 1;
    const int qbit = (charge > 0) ? 1 : 0;

    // product basis and block offset
    if (step == IDIP) {
      ncoef = NCoeffPt;
      off = (qbit * NEta + b) * NCoeffPt;
      for (int k = 0; k < NCoeffPt; ++k)
        basis[k] = Tpt[k];
    } else {
      ncoef = NCoeff2D;
      if (step == TRIG) {
        off = nID + (qbit * NEta + b) * NCoeff2D;
      } else { // ISO (charge-inclusive)
        off = nID + nHLT + b * NCoeff2D;
      }
      for (int k = 0; k < NCoeffPt; ++k)
        for (int m = 0; m < NCoeffUt; ++m)
          basis[k * NCoeffUt + m] = Tpt[k] * Tut[m];
    }

    double s = 0.0;
    for (int j = 0; j < ncoef; ++j)
      s += theta_central_[off + j] * basis[j];
    Pval = s;
  }

  // effMC lookup; returns e clamped to (0, effMC_max_], or 0.0 to signal an
  // empty effMC cell (no fail factor and no cap).
  double lookup_effMC(Step step, float pt, float eta, int charge,
                      float ut) const {
    double e = 0.0;
    if (step == IDIP) {
      const int eta_i = effMC_idip_->template axis<0>().index(eta);
      const int pt_i = effMC_idip_->template axis<1>().index(pt);
      const int q_i = effMC_idip_->template axis<2>().index(charge);
      e = effMC_idip_->at(eta_i, pt_i, q_i).value();
    } else if (step == TRIG) {
      const int eta_i = effMC_trig_->template axis<0>().index(eta);
      const int pt_i = effMC_trig_->template axis<1>().index(pt);
      const int q_i = effMC_trig_->template axis<2>().index(charge);
      const int ut_i = effMC_trig_->template axis<3>().index(ut);
      e = effMC_trig_->at(eta_i, pt_i, q_i, ut_i).value();
    } else { // ISO (charge-inclusive)
      const int eta_i = effMC_iso_->template axis<0>().index(eta);
      const int pt_i = effMC_iso_->template axis<1>().index(pt);
      const int ut_i = effMC_iso_->template axis<2>().index(ut);
      e = effMC_iso_->at(eta_i, pt_i, ut_i).value();
    }
    if (!(e > 0.0))
      return 0.0;
    if (e > effMC_max_)
      e = effMC_max_;
    return e;
  }

  // Scale factor at the linearisation point, capped so that the fail factor
  // (1 - e*SF)/(1 - e) stays >= fail_floor_. Pass and fail factors and their
  // derivatives are all taken at this value, which conserves pass + fail.
  // This guards the linearisation point only, it does not constrain the fit:
  // that is the InSituEfficiencyBound penalty of rabbit.
  double sf_capped(double e, double Pval) const {
    const double sf = 1.0 + Pval;
    if (e <= 0.0)
      return sf;
    return std::min(sf, (1.0 - fail_floor_ * (1.0 - e)) / e);
  }

  // Scale factor and MC efficiency of one leg/step. The cap is >= 1, so a
  // passing leg needs the effMC only for P > 0.
  double eval_sf(float pt, float eta, int charge, float ut, Step step,
                 bool pass, double Pval, double &e) const {
    if (1.0 + Pval <= 0.0)
      throw_unphysical(step, pt, eta, Pval);
    e = (!pass || Pval > 0.0) ? lookup_effMC(step, pt, eta, charge, ut) : 0.0;
    return sf_capped(e, Pval);
  }

  // Accumulate the linearised gradient dlnW/dtheta_c at theta_central for one
  // leg/step. With basis_c = T_k(x_pt) [* T_m(x_ut)]:
  //   pass: d ln(SF)/dtheta_c               =  basis_c / SF
  //   fail: d ln[(1-eMC*SF)/(1-eMC)]/dt_c   = -eMC*basis_c / (1 - eMC*SF)
  void accumulate(std::array<double, NSF> &grad, float pt, float eta,
                  int charge, float ut, Step step, bool pass) const {
    double basis[NCoeff2D], Pval, e;
    int ncoef, off;
    eval_leg(pt, eta, charge, ut, step, basis, ncoef, off, Pval);
    const double sf = eval_sf(pt, eta, charge, ut, step, pass, Pval, e);

    double dfac;
    if (pass) {
      dfac = 1.0 / sf;
    } else {
      if (e <= 0.0)
        return; // empty effMC -> no variation for this step
      dfac = -e / (1.0 - e * sf);
    }

    for (int j = 0; j < ncoef; ++j)
      grad[off + j] += basis[j] * dfac;
  }

  // Central per-leg/step factor f_X(theta_central):
  //   f_pass = SF,   f_fail = (1 - eMC*SF) / (1 - eMC).
  // Equals 1 at theta_central = 0.
  double central_factor(float pt, float eta, int charge, float ut, Step step,
                        bool pass) const {
    double basis[NCoeff2D], Pval, e;
    int ncoef, off;
    eval_leg(pt, eta, charge, ut, step, basis, ncoef, off, Pval);
    const double sf = eval_sf(pt, eta, charge, ut, step, pass, Pval, e);
    if (pass)
      return sf;
    if (e <= 0.0)
      return 1.0; // empty effMC -> no reweight
    return (1.0 - e * sf) / (1.0 - e);
  }

  // Central MC reweight W(theta_central) = product of per-leg/step factors over
  // the tested steps of the category. 1.0 at theta_central = 0, and 1.0 for any
  // nonprompt leg (is_prompt == false).
  template <bool WithTag>
  double central_weight(float probe_pt, float probe_eta, int probe_charge,
                        float probe_ut, bool probe_is_prompt, float tag_pt,
                        float tag_eta, int tag_charge, float tag_ut,
                        bool tag_is_prompt, int category) const {
    double W = 1.0;
    if constexpr (WithTag) {
      if (tag_is_prompt) {
        // tag leg always passes
        W *= central_factor(tag_pt, tag_eta, tag_charge, tag_ut, IDIP, true);
        W *= central_factor(tag_pt, tag_eta, tag_charge, tag_ut, TRIG, true);
      }
    }
    if (probe_is_prompt) {
      switch (category) {
      case 0: // nominal
        W *= central_factor(probe_pt, probe_eta, probe_charge, probe_ut, IDIP,
                            true);
        W *= central_factor(probe_pt, probe_eta, probe_charge, probe_ut, TRIG,
                            true);
        W *= central_factor(probe_pt, probe_eta, probe_charge, probe_ut, ISO,
                            true);
        break;
      case 1: // failIso
        W *= central_factor(probe_pt, probe_eta, probe_charge, probe_ut, IDIP,
                            true);
        W *= central_factor(probe_pt, probe_eta, probe_charge, probe_ut, TRIG,
                            true);
        W *= central_factor(probe_pt, probe_eta, probe_charge, probe_ut, ISO,
                            false);
        break;
      case 2: // failHLT
        W *= central_factor(probe_pt, probe_eta, probe_charge, probe_ut, IDIP,
                            true);
        W *= central_factor(probe_pt, probe_eta, probe_charge, probe_ut, TRIG,
                            false);
        break;
      case 3: // failID
        W *= central_factor(probe_pt, probe_eta, probe_charge, probe_ut, IDIP,
                            false);
        break;
      default:
        break;
      }
    }
    // Each factor is checked positive in central_factor (throws otherwise), so
    // the product W stays finite and positive.
    return W;
  }

  // Fail-loudly on an unphysical linearisation point. Builds an informative
  // message and throws; never returns.
  [[noreturn]] void throw_unphysical(Step step, float pt, float eta,
                                     double Pval) const {
    const char *sname = (step == IDIP)   ? "idip"
                        : (step == TRIG) ? "trigger"
                                         : "iso";
    std::ostringstream os;
    os << "muon_insitu_efficiency: scale factor 1+P <= 0 for step " << sname
       << " at pt=" << pt << " eta=" << eta << " P=" << Pval;
    throw std::runtime_error(os.str());
  }

  std::shared_ptr<const HIST_IDIP> effMC_idip_;
  std::shared_ptr<const HIST_TRIG> effMC_trig_;
  std::shared_ptr<const HIST_ISO> effMC_iso_;
  double ptmin_;
  double ptmax_;
  double utmin_;
  double utmax_;
  double delta_;
  double effMC_max_;
  double fail_floor_;
  std::array<double, NSF> theta_central_;
};

// Two-leg helper (Z dilepton tag-and-probe).
template <int NEta, int NCoeffPt, int NCoeffUt, typename HIST_IDIP,
          typename HIST_TRIG, typename HIST_ISO>
class muon_insitu_efficiency_helper
    : public muon_insitu_efficiency_helper_base<
          NEta, NCoeffPt, NCoeffUt, HIST_IDIP, HIST_TRIG, HIST_ISO> {
public:
  using Base =
      muon_insitu_efficiency_helper_base<NEta, NCoeffPt, NCoeffUt, HIST_IDIP,
                                         HIST_TRIG, HIST_ISO>;
  using Base::Base;
  using typename Base::tensor_t;

  tensor_t operator()(float probe_pt, float probe_eta, int probe_charge,
                      float probe_ut, bool probe_is_prompt, float tag_pt,
                      float tag_eta, int tag_charge, float tag_ut,
                      bool tag_is_prompt, int category,
                      double nominal_weight) const {
    return this->template compute<true>(
        probe_pt, probe_eta, probe_charge, probe_ut, probe_is_prompt, tag_pt,
        tag_eta, tag_charge, tag_ut, tag_is_prompt, category, nominal_weight);
  }
};

// Single-leg helper (W single muon): no tag leg.
template <int NEta, int NCoeffPt, int NCoeffUt, typename HIST_IDIP,
          typename HIST_TRIG, typename HIST_ISO>
class muon_insitu_efficiency_helper_singleleg
    : public muon_insitu_efficiency_helper_base<
          NEta, NCoeffPt, NCoeffUt, HIST_IDIP, HIST_TRIG, HIST_ISO> {
public:
  using Base =
      muon_insitu_efficiency_helper_base<NEta, NCoeffPt, NCoeffUt, HIST_IDIP,
                                         HIST_TRIG, HIST_ISO>;
  using Base::Base;
  using typename Base::tensor_t;

  tensor_t operator()(float probe_pt, float probe_eta, int probe_charge,
                      float probe_ut, bool probe_is_prompt, int category,
                      double nominal_weight) const {
    return this->template compute<false>(
        probe_pt, probe_eta, probe_charge, probe_ut, probe_is_prompt, 0.0f,
        0.0f, 0, 0.0f, false, category, nominal_weight);
  }
};

// Central reweight functor (two-leg): returns the scalar W(theta_central) to
// fold into nominal_weight before the templates/tensors are filled. Shares the
// base (effMC + theta_central) with the tensor helper.
template <int NEta, int NCoeffPt, int NCoeffUt, typename HIST_IDIP,
          typename HIST_TRIG, typename HIST_ISO>
class muon_insitu_central_weight_helper
    : public muon_insitu_efficiency_helper_base<
          NEta, NCoeffPt, NCoeffUt, HIST_IDIP, HIST_TRIG, HIST_ISO> {
public:
  using Base =
      muon_insitu_efficiency_helper_base<NEta, NCoeffPt, NCoeffUt, HIST_IDIP,
                                         HIST_TRIG, HIST_ISO>;
  using Base::Base;

  double operator()(float probe_pt, float probe_eta, int probe_charge,
                    float probe_ut, bool probe_is_prompt, float tag_pt,
                    float tag_eta, int tag_charge, float tag_ut,
                    bool tag_is_prompt, int category) const {
    return this->template central_weight<true>(
        probe_pt, probe_eta, probe_charge, probe_ut, probe_is_prompt, tag_pt,
        tag_eta, tag_charge, tag_ut, tag_is_prompt, category);
  }
};

// Central reweight functor (single-leg): no tag leg.
template <int NEta, int NCoeffPt, int NCoeffUt, typename HIST_IDIP,
          typename HIST_TRIG, typename HIST_ISO>
class muon_insitu_central_weight_helper_singleleg
    : public muon_insitu_efficiency_helper_base<
          NEta, NCoeffPt, NCoeffUt, HIST_IDIP, HIST_TRIG, HIST_ISO> {
public:
  using Base =
      muon_insitu_efficiency_helper_base<NEta, NCoeffPt, NCoeffUt, HIST_IDIP,
                                         HIST_TRIG, HIST_ISO>;
  using Base::Base;

  double operator()(float probe_pt, float probe_eta, int probe_charge,
                    float probe_ut, bool probe_is_prompt, int category) const {
    return this->template central_weight<false>(
        probe_pt, probe_eta, probe_charge, probe_ut, probe_is_prompt, 0.0f,
        0.0f, 0, 0.0f, false, category);
  }
};

} // namespace wrem

#endif
