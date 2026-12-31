#ifndef WREM_LOWMASS_DY_RECO_DIAGNOSTICS_HPP
#define WREM_LOWMASS_DY_RECO_DIAGNOSTICS_HPP

#include <algorithm>
#include <cmath>
#include <tuple>
#include <vector>

namespace wrem {
namespace lowmass_dy {

// No reconstruction decision below changes the selected-event dataframe.
struct Config {
    double ptCut = 15., staPtCut = 15., etaCut = 2.4, dxyCut = .05;
    int staHits = 1;
};

inline double deltaR(double eta1, double phi1, double eta2, double phi2) {
    const double dphi = std::remainder(phi1 - phi2, 2. * std::acos(-1.));
    return std::hypot(eta1 - eta2, dphi);
}

inline double pairMass(double pt1, double eta1, double phi1,
                       double pt2, double eta2, double phi2) {
    constexpr double mass2 = .1056583755 * .1056583755;
    const double pz1 = pt1 * std::sinh(eta1), pz2 = pt2 * std::sinh(eta2);
    const double e1 = std::sqrt(pt1 * pt1 + pz1 * pz1 + mass2);
    const double e2 = std::sqrt(pt2 * pt2 + pz2 * pz2 + mass2);
    const double m2 = 2. * mass2 + 2. * (e1 * e2 - pz1 * pz2
        - pt1 * pt2 * std::cos(phi1 - phi2));
    return std::sqrt(std::max(0., m2));
}

struct Result {
    int selectedIndex = -1, nSelected = 0;
    int nMuon = 0, nExtra = 0, nExtraTracker = 0, nExtraGlobal = 0, nExtraPF = 0;
    int nExtraRawInAcc = 0, nExtraRawOutEta = 0, nExtraRawLowPt = 0, objectCategory = 0;
    int nExtraDR01 = 0, nExtraDR03 = 0, nClosebyOS = 0, nClosebySS = 0;
    int nClosebyOSPartnerDirect = 0, nClosebyOSOther = 0;
    int nPromptMuon = 0, tagGenIndex = -1, partnerGenIndex = -1;
    int truthStatus = 0, tagMatch = 0, tagChargeFlip = 0;
    int directCount = 0, directIndex = -1, candidateIndex = -1;
    int geoIndex = -1, nearestAnyIndex = -1, geoCount01 = 0, geoCount03 = 0;
    int partnerMatch = 0, candidateChargeFlip = 0, nearestAnyChargeFlip = 0;
    int directCategory = 0, candidateCategory = 0;
    int candidatePassVeto = 0, failureMask = 0;
    int cvhLeak = 0, cvhLeakIndex = -1, candidateIsCvhLeak = 0;
    int failRawPt = 0, failCorrectedPt = 0, failCorrectedCharge = 0;
    int failCorrectedEta = 0, failLooseId = 0, failDxy = 0;
    int failGlobal = 0, failHighPurity = 0, failStaPt = 0;
    int failStaHits = 0, failStaDR = 0, failRecoCategory = 0;
    double partnerPt = -1., partnerEta = -99., pairDR = -1., genPairMass = -1.;
    double tagGenPt = -1., tagRecoPtOverGen = -1.;
    double candidatePt = -1., candidateCorrectedPt = -1., candidateStaPt = -1.;
    double candidateEta = -99., candidateDR = -1., candidateRelPt = -1.;
    double geoDR = -1., geoRelPt = -1., nearestAnyDR = -1.;
    double closebyOSMinMass = -1., closebyOSMinDR = -1.;
};

// A tuple keeps input vector element types generic (Nano versions differ).
// The ordered inputs are named explicitly here and in the Python booking code.
template <class Inputs>
Result analyze(const Inputs &inputs, const Config &cfg) {
    const auto &good = std::get<0>(inputs);
    const auto &pt = std::get<1>(inputs);
    const auto &eta = std::get<2>(inputs);
    const auto &phi = std::get<3>(inputs);
    const auto &charge = std::get<4>(inputs);
    const auto &cpt = std::get<5>(inputs);
    const auto &ceta = std::get<6>(inputs);
    const auto &cphi = std::get<7>(inputs);
    const auto &ccharge = std::get<8>(inputs);
    const auto &genidx = std::get<9>(inputs);
    const auto &loose = std::get<10>(inputs);
    const auto &global = std::get<11>(inputs);
    const auto &tracker = std::get<12>(inputs);
    const auto &pf = std::get<13>(inputs);
    const auto &hp = std::get<14>(inputs);
    const auto &dxy = std::get<15>(inputs);
    const auto &spt = std::get<16>(inputs);
    const auto &seta = std::get<17>(inputs);
    const auto &sphi = std::get<18>(inputs);
    const auto &shits = std::get<19>(inputs);
    const auto &pre2 = std::get<20>(inputs);
    const auto &recoCategory = std::get<21>(inputs);
    const auto &gpt = std::get<22>(inputs);
    const auto &geta = std::get<23>(inputs);
    const auto &gphi = std::get<24>(inputs);
    const auto &pdg = std::get<25>(inputs);
    const auto &status = std::get<26>(inputs);
    const auto &flags = std::get<27>(inputs);
    const int leakIndex = std::get<28>(inputs);

    Result r;
    r.nMuon = pt.size();
    r.cvhLeakIndex = leakIndex;
    r.cvhLeak = leakIndex >= 0;
    for (int i = 0; i < r.nMuon; ++i) {
        if (!good[i]) continue;
        ++r.nSelected;
        if (r.selectedIndex < 0) r.selectedIndex = i;
    }
    if (r.selectedIndex < 0) return r;
    const int tag = r.selectedIndex;
    for (int i = 0; i < r.nMuon; ++i) {
        if (i == tag) continue;
        ++r.nExtra;
        // These three raw-acceptance counters are exclusive: eta has priority.
        if (std::abs(eta[i]) >= cfg.etaCut) ++r.nExtraRawOutEta;
        else if (pt[i] <= cfg.ptCut) ++r.nExtraRawLowPt;
        else ++r.nExtraRawInAcc;
        r.nExtraTracker += bool(tracker[i]);
        r.nExtraGlobal += bool(global[i]);
        r.nExtraPF += bool(pf[i]);
        const double dr = deltaR(eta[tag], phi[tag], eta[i], phi[i]);
        r.nExtraDR01 += dr < .1;
        r.nExtraDR03 += dr < .3;
        if (!(tracker[i] || global[i])) continue;
        const double mass = pairMass(pt[tag], eta[tag], phi[tag], pt[i], eta[i], phi[i]);
        if (mass >= 12.) continue;
        if (charge[tag] * charge[i] < 0) {
            ++r.nClosebyOS;
            if (r.closebyOSMinMass < 0 || mass < r.closebyOSMinMass) r.closebyOSMinMass = mass;
            if (r.closebyOSMinDR < 0 || dr < r.closebyOSMinDR) r.closebyOSMinDR = dr;
        } else if (charge[tag] * charge[i] > 0) {
            ++r.nClosebySS;
        }
    }
    r.objectCategory = r.nExtra == 0 ? 0 : (r.nExtraRawInAcc > 0 ? 1 : 2);

    std::vector<int> prompt;
    for (unsigned i = 0; i < gpt.size(); ++i) {
        if (std::abs(int(pdg[i])) == 13 && status[i] == 1 && (int(flags[i]) & 1))
            prompt.push_back(i);
    }
    r.nPromptMuon = prompt.size();
    const int directTag = genidx[tag];
    if (std::find(prompt.begin(), prompt.end(), directTag) != prompt.end()) {
        r.tagGenIndex = directTag;
        r.tagMatch = 1;
    } else {
        // Match the selected object first, then exclude it from partner matching.
        double bestDR = .3;
        for (const int i : prompt) {
            if (charge[tag] * pdg[i] >= 0 || gpt[i] <= 0) continue;
            const double dr = deltaR(eta[tag], phi[tag], geta[i], gphi[i]);
            const double relpt = std::abs(pt[tag] / gpt[i] - 1.);
            if (dr < bestDR && relpt < .5) {
                bestDR = dr;
                r.tagGenIndex = i;
            }
        }
        if (r.tagGenIndex >= 0) r.tagMatch = bestDR < .1 ? 2 : 3;
    }
    if (r.tagGenIndex < 0) {
        r.truthStatus = 1;
        r.directCategory = r.candidateCategory = 0;
        return r;
    }
    r.tagChargeFlip = charge[tag] * pdg[r.tagGenIndex] > 0;
    r.tagGenPt = gpt[r.tagGenIndex];
    r.tagRecoPtOverGen = r.tagGenPt > 0 ? pt[tag] / r.tagGenPt : -1.;
    // Exactly two prompt stable muons prevents an arbitrary partner assignment.
    if (prompt.size() != 2) {
        r.truthStatus = 2;
        r.directCategory = r.candidateCategory = 1;
        return r;
    }
    for (const int i : prompt) {
        if (i != r.tagGenIndex && pdg[i] * pdg[r.tagGenIndex] < 0) r.partnerGenIndex = i;
    }
    if (r.partnerGenIndex < 0) {
        r.truthStatus = 3;
        r.directCategory = r.candidateCategory = 1;
        return r;
    }
    r.truthStatus = 3 + r.tagMatch;
    const int partner = r.partnerGenIndex;
    r.partnerPt = gpt[partner];
    r.partnerEta = geta[partner];
    r.pairDR = deltaR(geta[r.tagGenIndex], gphi[r.tagGenIndex], geta[partner], gphi[partner]);
    r.genPairMass = pairMass(gpt[r.tagGenIndex], geta[r.tagGenIndex], gphi[r.tagGenIndex],
                             gpt[partner], geta[partner], gphi[partner]);

    double bestDirectDR = 1.e9, bestGeoDR = .3, bestAnyDR = 1.e9;
    for (int i = 0; i < r.nMuon; ++i) {
        if (i == tag) continue; // one-to-one with the already assigned selected tag
        const double dr = deltaR(eta[i], phi[i], geta[partner], gphi[partner]);
        if (dr < bestAnyDR) {
            bestAnyDR = dr;
            r.nearestAnyIndex = i;
        }
        if (genidx[i] == partner) {
            ++r.directCount;
            if (dr < bestDirectDR) {
                bestDirectDR = dr;
                r.directIndex = i;
            }
            if ((tracker[i] || global[i]) && charge[tag] * charge[i] < 0 &&
                pairMass(pt[tag], eta[tag], phi[tag], pt[i], eta[i], phi[i]) < 12.)
                ++r.nClosebyOSPartnerDirect;
        }
        if (charge[i] * pdg[partner] >= 0) continue;
        r.geoCount01 += dr < .1;
        r.geoCount03 += dr < .3;
        if (dr < bestGeoDR) {
            bestGeoDR = dr;
            r.geoIndex = i;
        }
    }
    r.nClosebyOSOther = r.nClosebyOS - r.nClosebyOSPartnerDirect;
    if (r.nearestAnyIndex >= 0) {
        r.nearestAnyDR = bestAnyDR;
        r.nearestAnyChargeFlip = charge[r.nearestAnyIndex] * pdg[partner] > 0;
    }
    if (r.geoIndex >= 0) {
        r.geoDR = bestGeoDR;
        r.geoRelPt = r.partnerPt > 0 ? std::abs(pt[r.geoIndex] / r.partnerPt - 1.) : -1.;
    }
    if (r.directCount) {
        r.candidateIndex = r.directIndex;
        r.partnerMatch = r.directCount == 1 ? 1 : 2;
    } else if (r.geoIndex >= 0) {
        r.candidateIndex = r.geoIndex;
        const bool ptCompatible = r.geoRelPt >= 0 && r.geoRelPt < .5;
        r.partnerMatch = r.geoDR < .1 ? (ptCompatible ? 3 : 4) : (ptCompatible ? 5 : 6);
    }

    auto passesVeto = [&](int i) {
        // pre2 is the original ID/category selection, before the CVH leak drop.
        return bool(pre2[i]) && cpt[i] > cfg.ptCut && std::abs(ceta[i]) < cfg.etaCut;
    };
    auto category = [&](int i) {
        if (r.directCount > 1) return 2;
        if (i >= 0) {
            if (passesVeto(i)) return 3;
            if (std::abs(eta[i]) >= cfg.etaCut) return 6;
            if (pt[i] <= cfg.ptCut) return 5;
            return 4;
        }
        if (std::abs(r.partnerEta) >= cfg.etaCut) return 10;
        if (r.partnerPt < 3.) return 7;
        if (r.partnerPt <= cfg.ptCut) return 8;
        return 9;
    };
    r.directCategory = category(r.directIndex);
    r.candidateCategory = category(r.candidateIndex);
    if (r.candidateIndex < 0) return r;
    const int j = r.candidateIndex;
    r.candidatePt = pt[j];
    r.candidateCorrectedPt = cpt[j];
    r.candidateStaPt = spt[j];
    r.candidateEta = eta[j];
    r.candidateDR = deltaR(eta[j], phi[j], geta[partner], gphi[partner]);
    r.candidateRelPt = r.partnerPt > 0 ? std::abs(pt[j] / r.partnerPt - 1.) : -1.;
    r.candidateChargeFlip = charge[j] * pdg[partner] > 0;
    r.candidateIsCvhLeak = j == leakIndex;
    r.candidatePassVeto = passesVeto(j);
    r.failRawPt = !(pt[j] > cfg.ptCut);
    r.failCorrectedPt = !(cpt[j] > cfg.ptCut);
    r.failCorrectedCharge = ccharge[j] == -99;
    r.failCorrectedEta = !(std::abs(ceta[j]) < cfg.etaCut);
    r.failLooseId = !loose[j];
    r.failDxy = !(std::abs(dxy[j]) < cfg.dxyCut);
    r.failGlobal = !global[j];
    r.failHighPurity = !hp[j];
    r.failStaPt = !(spt[j] > cfg.staPtCut);
    r.failStaHits = !(shits[j] >= cfg.staHits);
    r.failStaDR = !(deltaR(seta[j], sphi[j], ceta[j], cphi[j]) < .3);
    r.failRecoCategory = !recoCategory[j];
    const int failures[] = {r.failRawPt, r.failCorrectedPt, r.failCorrectedCharge,
        r.failCorrectedEta, r.failLooseId, r.failDxy, r.failGlobal, r.failHighPurity,
        r.failStaPt, r.failStaHits, r.failStaDR, r.failRecoCategory};
    for (int k = 0; k < 12; ++k) if (failures[k]) r.failureMask |= 1 << k;
    return r;
}

} // namespace lowmass_dy
} // namespace wrem
#endif
