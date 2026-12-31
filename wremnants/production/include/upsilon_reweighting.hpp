#ifndef WREMNANTS_UPSILON_REWEIGHTING_HPP
#define WREMNANTS_UPSILON_REWEIGHTING_HPP

#include "upsilon_unfolding.hpp"
#include <algorithm>
#include <array>
#include <stdexcept>
#include <utility>
#include <vector>

namespace upsilon {

struct UnfoldedWeight {
    double weight = 1.;
    int ptBin = -1;
    int absYBin = -1;
    std::array<double, 4> derivative{};
};

// Weights relate the unconditional dimuon cross sections before the single-
// muon filter. The existing filtered cross section and BR enter exactly once.
class UnfoldedReweighting {
public:
    UnfoldedReweighting(std::vector<double> ptEdges, std::vector<double> yEdges,
                        std::vector<double> unfilteredPb, std::vector<double> helicitiesPb)
        : pt_(std::move(ptEdges)), y_(std::move(yEdges)), source_(std::move(unfilteredPb)),
          helicities_(std::move(helicitiesPb)) {}

    UnfoldedWeight operator()(const Truth &truth) const {
        UnfoldedWeight result;
        if (!truth.ndecays || truth.ndecays > 1 || !truth.angleStatus)
            return result;
        if (!(std::isfinite(truth.pt) && std::isfinite(truth.y) &&
              std::isfinite(truth.costheta) && std::isfinite(truth.phi)))
            throw std::domain_error("Nonfinite pre-FSR Upsilon kinematics");
        double y = std::abs(truth.y);
        if (truth.pt < pt_.front() || truth.pt >= pt_.back() || y < y_.front() || y >= y_.back())
            return result;
        result.ptBin = std::upper_bound(pt_.begin(), pt_.end(), truth.pt) - pt_.begin() - 1;
        result.absYBin = std::upper_bound(y_.begin(), y_.end(), y) - y_.begin() - 1;
        const auto bin = result.ptBin * (y_.size() - 1) + result.absYBin;
        const double c = std::clamp(truth.costheta, -1., 1.);
        const double s2 = 1. - c*c;
        // 4 pi times d sigma / d Omega for unit H_h. The input decay is isotropic.
        result.derivative = {1. + c*c, .5*(1.-3.*c*c), 2.*c*std::sqrt(s2)*std::cos(truth.phi),
                             .5*s2*std::cos(2.*truth.phi)};
        result.weight = 0.;
        for (size_t h = 0; h < result.derivative.size(); ++h) {
            result.derivative[h] *= .75 / source_[bin];
            result.weight += result.derivative[h] * helicities_[4*bin+h];
        }
        return result;
    }
private:
    std::vector<double> pt_, y_, source_, helicities_;
};

} // namespace upsilon
#endif
