#ifndef WREMNANTS_UPSILON_WEIGHTS_HPP
#define WREMNANTS_UPSILON_WEIGHTS_HPP

#include <ROOT/RVec.hxx>
#include <algorithm>
#include <cmath>
#include <stdexcept>

namespace upsilon {

// Store shifted survival probabilities directly to retain events with a zero
// nominal ECAL weight and a nonzero shifted probability.
inline ROOT::VecOps::RVec<float> prefireWeights(
    float ecal, float muon, float ecalDown, float ecalUp, float muonStatDown,
    float muonStatUp, float muonSystDown, float muonSystUp) {
    return {ecalDown * muon, ecalUp * muon, ecal * muonStatDown, ecal * muonStatUp,
            ecal * muonSystDown, ecal * muonSystUp};
}

inline ROOT::VecOps::RVec<float> mappedPrefireWeights(
    float ecal, double muon, float ecalDown, float ecalUp,
    const ROOT::VecOps::RVec<double> &muonVariations) {
    ROOT::VecOps::RVec<float> result = {float(ecalDown * muon), float(ecalUp * muon)};
    result.reserve(2 + muonVariations.size());
    for (double varied : muonVariations) result.emplace_back(ecal * varied);
    return result;
}

inline ROOT::VecOps::RVec<float> withDYWeights(
    ROOT::VecOps::RVec<float> result, float nominal,
    const ROOT::VecOps::RVec<float> &pdf, const ROOT::VecOps::RVec<float> &scale) {
    if (pdf.size() != 103 || scale.size() != 9)
        throw std::runtime_error("Unexpected NNPDF31 Hessian+alphaS or LHE scale vector length");
    if (!std::isfinite(pdf[0]) || !std::isfinite(scale[4]) || pdf[0] == 0.f || scale[4] == 0.f)
        throw std::runtime_error("Invalid central LHE weight for DY variation");

    result.reserve(result.size() + 108);
    // WRemnants truncates pathological theory weights at a magnitude of 10.
    // Recenter ratios on the production weight and keep the fitted nominal unchanged.
    auto ratio = [](float varied, float central) {
        if (!std::isfinite(varied)) throw std::runtime_error("Nonfinite DY variation");
        return std::clamp(varied / central, -10.f, 10.f);
    };
    for (unsigned i = 1; i <= 100; ++i) result.emplace_back(nominal * ratio(pdf[i], pdf[0]));
    // The supplied alphaS endpoints are 0.116 and 0.120; WRemnants uses ±0.0015.
    for (unsigned i : {101u, 102u}) {
        result.emplace_back(nominal * (1.f + .75f * (ratio(pdf[i], pdf[0]) - 1.f)));
    }
    // Seven-point envelope after summing the six shifted detector templates plus nominal.
    for (unsigned i : {0u, 1u, 3u, 5u, 7u, 8u}) result.emplace_back(nominal * ratio(scale[i], scale[4]));
    return result;
}

}
#endif
