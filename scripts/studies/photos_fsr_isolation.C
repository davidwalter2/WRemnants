// Run inside CMSSW/FWLite. Input is a MiniAODSIM filename or @list (one path per line).
// In a CMSSW_10_6_26 ROOT session, load libFWCoreFWLite, call FWLiteEnabler::enable(),
// then load libDataFormatsFWLite, libDataFormatsPatCandidates and libSimDataFormatsGeneratorProducts.
// .L photos_fsr_isolation.C+
// photos_fsr_isolation("/path/to/MiniAOD.root", "counts.tsv", 40000);
// Count selected legs before and after the 2016 post-VFP W isolated trigger.
// There is no event-level Z veto or mT requirement.
// Match packed photons to PF photons geometrically, competing with ALL stable photons.
#include "DataFormats/FWLite/interface/Event.h"
#include "DataFormats/FWLite/interface/Handle.h"
#include "DataFormats/Common/interface/TriggerResults.h"
#include "DataFormats/Math/interface/deltaR.h"
#include "DataFormats/PatCandidates/interface/Muon.h"
#include "DataFormats/PatCandidates/interface/PackedCandidate.h"
#include "DataFormats/PatCandidates/interface/PackedGenParticle.h"
#include "DataFormats/PatCandidates/interface/TriggerObjectStandAlone.h"
#include "FWCore/Common/interface/TriggerNames.h"
#include "SimDataFormats/GeneratorProducts/interface/GenEventInfoProduct.h"
#include "TFile.h"

#include <algorithm>
#include <cmath>
#include <fstream>
#include <iostream>
#include <map>
#include <memory>
#include <set>
#include <stdexcept>
#include <string>
#include <tuple>
#include <vector>

namespace photos_iso {
using Gen = pat::PackedGenParticle;
using PF = pat::PackedCandidate;
using Particle = reco::Candidate;
using Candidates = std::vector<PF>;
using GenParticles = std::vector<Gen>;

const Particle* parent(const Particle* p) {
    return p && p->numberOfMothers() ? p->mother(0) : nullptr;
}

const Particle* oldestCopy(const Particle* p) {
    for (int i = 0; p && i < 100; ++i) {
        auto prev = parent(p);
        if (!prev || prev->pdgId() != p->pdgId() || prev == p) break;
        p = prev;
    }
    return p;
}

// A surviving intermediate photon can be a virtual neutral-current boson
// if it has muon daughters. Final-state photon copies are skipped separately.
bool neutralCurrent(const Particle* p) {
    if (!p) return false;
    if (p->pdgId() == 23) return true;
    if (p->pdgId() != 22 || p->status() == 1) return false;
    for (size_t i = 0; i < p->numberOfDaughters(); ++i)
        if (std::abs(p->daughter(i)->pdgId()) == 13) return true;
    return false;
}

struct Leg {
    const Gen* particle;
    const Particle* muonLine;
    const Particle* boson;
};

std::vector<Leg> findLegs(const GenParticles& particles) {
    std::vector<Leg> legs;
    for (const auto& p : particles) {
        if (std::abs(p.pdgId()) != 13 || !p.isPromptFinalState()) continue;
        const auto ref = p.motherRef();
        if (ref.isNull()) continue;
        const Particle* source = ref.get();
        const Particle* line = nullptr;
        if (source->pdgId() == p.pdgId()) {
            line = oldestCopy(source);
            source = parent(line);
        }
        if (neutralCurrent(source)) legs.push_back({&p, line, oldestCopy(source)});
    }
    return legs;
}

struct Origin {
    int leg = -1;
    bool direct = false;
};

Origin photonOrigin(const Gen& photon, const std::vector<Leg>& legs) {
    const auto ref = photon.motherRef();
    if (ref.isNull()) return {};
    const Particle* p = ref.get();
    for (int i = 0; p && p->pdgId() == 22 && !neutralCurrent(p) && i < 100; ++i)
        p = parent(p);
    if (!p) return {};
    if (std::abs(p->pdgId()) == 13) {
        const Particle* line = oldestCopy(p);
        const Particle* boson = parent(line);
        for (size_t i = 0; i < legs.size(); ++i) {
            if (legs[i].muonLine == line ||
                (!legs[i].muonLine && legs[i].particle->pdgId() == line->pdgId() &&
                 neutralCurrent(boson) && legs[i].boson == oldestCopy(boson)))
                return {int(i), false};
        }
    }
    if (!neutralCurrent(p)) return {};
    const auto boson = oldestCopy(p);
    double best = 1e10;
    int target = -1;
    for (size_t i = 0; i < legs.size(); ++i) {
        if (legs[i].boson != boson) continue;
        double d2 = reco::deltaR2(photon, *legs[i].particle);
        if (d2 < best) { target = i; best = d2; }
    }
    return {target, true};
}

bool fiducial(const pat::Muon& mu) {
    if (mu.pt() <= 26 || mu.pt() >= 56 || std::abs(mu.eta()) >= 2.4) return false;
    if (!mu.isGlobalMuon() || !mu.passed(reco::Muon::CutBasedIdMedium) ||
        std::abs(mu.dB(pat::Muon::BS2D)) >= 0.05) return false;
    const auto inner = mu.innerTrack();
    const auto sta = mu.standAloneMuon();
    return inner.isNonnull() && inner->quality(reco::Track::highPurity) &&
           sta.isNonnull() && sta->pt() > 15 && sta->numberOfValidHits() >= 1 &&
           reco::deltaR2(mu, *sta) < 0.09;
}

// Translate the NanoV9 2016 muon object selection and filter bits 16 and 32
// back to MiniAOD. WRemnants requires the OR of the paths and a match to
// either final isolation filter within deltaR < 0.3 of the selected leg.
using TrigObject = pat::TriggerObjectStandAlone;
using PathCache = std::map<edm::ParameterSetID, std::vector<unsigned int>>;
struct TriggerStages { bool preEcal = false, postEcal = false, final = false; };
struct FilteredMuon { TrigObject object; TriggerStages stages; };
std::vector<FilteredMuon> isolatedTriggers(fwlite::Event& ev, PathCache& cache) {
    fwlite::Handle<edm::TriggerResults> results;
    results.getByLabel(ev, "TriggerResults", "", "HLT");
    const auto& names = ev.triggerNames(*results);
    auto found = cache.find(results->parameterSetID());
    if (found == cache.end()) {
        std::vector<unsigned int> indices;
        for (unsigned int i = 0; i < names.size(); ++i) {
            const auto& path = names.triggerName(i);
            if (path.find("HLT_IsoMu24_v") == 0 || path.find("HLT_IsoTkMu24_v") == 0)
                indices.push_back(i);
        }
        if (indices.empty()) throw std::runtime_error("No 2016 isolated muon HLT path in input");
        found = cache.emplace(results->parameterSetID(), indices).first;
    }
    const auto& indices = found->second;
    const bool accepted = std::any_of(indices.begin(), indices.end(),
                                      [&](unsigned int i) { return results->accept(i); });
    fwlite::Handle<std::vector<TrigObject>> objects;
    objects.getByLabel(ev, "slimmedPatTrigger");
    std::vector<FilteredMuon> selected;
    for (auto obj : *objects) {
        if (!obj.type(83) || obj.pt() <= 5 ||
            !(obj.coll("hlt*L3MuonCandidates") || obj.coll("hlt*TkMuonCands") ||
              obj.coll("hlt*TrkMuonCands"))) continue;
        obj.unpackFilterLabels(ev, *results);
        TriggerStages stages;
        // The two 2016 paths each save their 24 GeV prefilter, then the
        // ECAL PF-cluster isolation decision before HCAL and tracker isolation.
        stages.preEcal = obj.hasFilterLabel("hltL3fL1sMu22L1f0L2f10QL3Filtered24Q") ||
                         obj.hasFilterLabel("hltL3fL1sMu22f0TkFiltered24Q");
        stages.postEcal = obj.hasFilterLabel("hltL3fL1sMu22L1f0L2f10QL3Filtered24QL3pfecalIsoRhoFilteredEB0p11EE0p08") ||
                          obj.hasFilterLabel("hltL3fL1sMu22f0TkFiltered24QL3pfecalIsoRhoFilteredEB0p11EE0p08");
        stages.final = accepted && (obj.hasFilterLabel("hltL3crIsoL1sMu22L1f0L2f10QL3f24QL3trkIsoFiltered0p09") ||
                                    obj.hasFilterLabel("hltL3fL1sMu22L1f0Tkf24QL3trkIsoFiltered0p09"));
        if (stages.preEcal || stages.postEcal || stages.final)
            selected.push_back({std::move(obj), stages});
    }
    return selected;
}

using Pair = std::tuple<double, size_t, size_t>;

std::vector<std::pair<size_t, size_t>> uniquePairs(std::vector<Pair>& edges) {
    std::sort(edges.begin(), edges.end());
    std::set<size_t> assignedFirst, assignedSecond;
    std::vector<std::pair<size_t, size_t>> result;
    for (auto edge : edges) {
        const size_t a = std::get<1>(edge), b = std::get<2>(edge);
        if (assignedFirst.count(a) || assignedSecond.count(b)) continue;
        assignedFirst.insert(a);
        assignedSecond.insert(b);
        result.emplace_back(a, b);
    }
    return result;
}

struct Cut { const char* name; double dr, relativePt; };
const Cut cuts[] = {{"tight", 0.02, 0.25}, {"nominal", 0.05, 0.50}, {"loose", 0.10, 1.0}};

struct Counter { long long n = 0, sumSign = 0; };
using Counters = std::map<std::string, Counter>;
void add(Counters& c, const std::string& name, int sign, bool condition = true) {
    auto& count = c[name];
    if (condition) { ++count.n; count.sumSign += sign; }
}

void measure(const pat::Muon& mu, size_t leg, const std::vector<Leg>& legs,
             const Candidates& pf, const GenParticles& gen, Counters& c, int sign,
             const TriggerStages& trigger) {
    double charged = 0, pileup = 0, packedPhotonEt = 0;
    std::vector<size_t> inCone;
    for (size_t i = 0; i < pf.size(); ++i) {
        const auto& p = pf[i];
        const int id = std::abs(p.pdgId());
        if (id == 11 || id == 13) continue;
        const double dr2 = reco::deltaR2(mu, p);
        if (dr2 > 0.16) continue;
        if (p.charge()) {
            if (std::abs(mu.vz() - p.vz()) < 0.2) {
                if (dr2 >= 1.e-8) charged += p.pt();
            } else if (dr2 >= 1.e-4 && p.pt() > 0.5) pileup += p.pt();
        } else if (id == 22 && dr2 >= 1.e-4 && p.et() > 0.5) {
            inCone.push_back(i);
            packedPhotonEt += p.et();
        }
    }
    const auto& iso = mu.pfIsolationR04();
    const double stored = iso.sumPhotonEt;
    const auto fails = [&](double removed) {
        const double remaining = std::max(0., stored - removed);
        return (charged + std::max(0., remaining + iso.sumNeutralHadronEt - 0.5*pileup))
                   / mu.pt() >= 0.15;
    };
    const bool failed = fails(0);
    add(c, "legs", sign);
    add(c, "isoFail", sign, failed);
    add(c, "allStoredPhotonsFlip", sign, failed && !fails(stored));
    add(c, "triggered_legs", sign, trigger.final);
    add(c, "triggered_isoFail", sign, trigger.final && failed);
    add(c, "triggered_allStoredPhotonsFlip", sign, trigger.final && failed && !fails(stored));
    const auto countStages = [&](const std::string& sample, bool qualifies) {
        add(c, "preEcal_"+sample, sign, qualifies && trigger.preEcal);
        add(c, "postEcal_"+sample, sign, qualifies && trigger.postEcal);
        add(c, "postWithoutPreEcal_"+sample, sign, qualifies && trigger.postEcal && !trigger.preEcal);
        add(c, "finalWithoutPostEcal_"+sample, sign, qualifies && trigger.final && !trigger.postEcal);
    };
    countStages("legs", true);
    countStages("allStoredPhotonsFlip", failed && !fails(stored));
    add(c, "storedVsPackedPhotonEt_agreeWithin0p1GeV", sign, std::abs(stored-packedPhotonEt) < 0.1);
    add(c, "storedVsPackedPhotonEt_agreeWithin0p1GeV_inAllFlips", sign,
        failed && !fails(stored) && std::abs(stored-packedPhotonEt) < 0.1);

    // Use exactly the same isolation and muon pT before and after removal.
    // Bin by generator ancestry and compare matching choices; direct boson photons
    // have no unique emitting leg, and are assigned to the nearer truth leg.
    std::vector<size_t> photons;
    std::vector<Origin> origins;
    for (size_t i = 0; i < gen.size(); ++i) {
        const auto& g = gen[i];
        if (g.pdgId() != 22 || g.status() != 1 || g.pt() <= 0 ||
            reco::deltaR2(g, mu) > 0.250001) continue;
        photons.push_back(i);
        origins.push_back(g.isPromptFinalState() ? photonOrigin(g, legs) : Origin{});
    }
    for (const Cut& cut : cuts) {
        std::vector<Pair> edges;
        for (size_t a : inCone) {
            for (size_t j = 0; j < photons.size(); ++j) {
                const auto& g = gen[photons[j]];
                double d2 = reco::deltaR2(pf[a], g);
                double relPt = std::abs(pf[a].pt() / g.pt() - 1.);
                if (d2 < cut.dr*cut.dr && relPt < cut.relativePt)
                    edges.emplace_back(d2, a, j);
            }
        }
        double muonLineEt = 0, directEt = 0;
        for (const auto& match : uniquePairs(edges)) {
            const auto& origin = origins[match.second];
            if (origin.leg != int(leg)) continue;
            if (origin.direct) directEt += pf[match.first].et();
            else muonLineEt += pf[match.first].et();
        }
        const std::string key(cut.name);
        add(c, key+"_muonLineMatched", sign, muonLineEt > 0);
        add(c, key+"_bosonDirectMatched", sign, directEt > 0);
        add(c, key+"_eitherMatched", sign, muonLineEt + directEt > 0);
        add(c, key+"_eitherMatchedAndIsoFail", sign, failed && muonLineEt + directEt > 0);
        add(c, key+"_muonLineFlip", sign, failed && !fails(muonLineEt));
        add(c, key+"_bosonDirectFlip", sign, failed && !fails(directEt));
        add(c, key+"_eitherFlip", sign, failed && !fails(muonLineEt + directEt));
        add(c, "triggered_"+key+"_eitherFlip", sign, trigger.final && failed && !fails(muonLineEt + directEt));
        if (key == "nominal") countStages("nominal_eitherFlip", failed && !fails(muonLineEt + directEt));
        add(c, key+"_eitherFlipWithConsistentPhotonSum", sign,
            failed && !fails(muonLineEt + directEt) && std::abs(stored-packedPhotonEt)<0.1);
        // If the packed sum exceeds the stored isolation, assign the shortfall
        // to matched photons first. This tests ambiguity in their contribution.
        const double matchedEt = muonLineEt + directEt;
        const double reduction = std::max(0., packedPhotonEt - stored);
        add(c, key+"_eitherFlipAfterShortfall", sign,
            failed && !fails(std::max(0., matchedEt - reduction)));
        add(c, key+"_eitherFlipStoredLarger", sign,
            failed && !fails(matchedEt) && stored-packedPhotonEt >= 0.1);
        add(c, key+"_eitherFlipPackedLarger", sign,
            failed && !fails(matchedEt) && packedPhotonEt-stored >= 0.1);
    }
}
}  // namespace photos_iso

void photos_fsr_isolation(const char* input, const char* output, Long64_t maxEvents = -1) {
    using namespace photos_iso;
    std::vector<std::string> files;
    if (*input == '@') {
        std::ifstream ls(input+1);
        if (!ls) throw std::runtime_error("Cannot open input list");
        for (std::string line; std::getline(ls, line);)
            if (!line.empty() && line[0] != '#') files.push_back(line);
    } else files.emplace_back(input);
    if (files.empty()) throw std::runtime_error("Empty input list");

    Counters c;
    PathCache pathCache;
    Long64_t seen = 0;
    for (const auto& filename : files) {
        if (maxEvents >= 0 && seen >= maxEvents) break;
        std::unique_ptr<TFile> f(TFile::Open(filename.c_str()));
        if (!f || f->IsZombie()) throw std::runtime_error("Cannot open " + filename);
        fwlite::Event ev(f.get());
        for (ev.toBegin(); !ev.atEnd() && (maxEvents < 0 || seen < maxEvents); ++ev) {
            ++seen;
            fwlite::Handle<GenEventInfoProduct> generator;
            generator.getByLabel(ev, "generator");
            int sign = (generator->weight() > 0) - (generator->weight() < 0);
            add(c,"events",sign);
            fwlite::Handle<std::vector<pat::Muon>> muons;
            muons.getByLabel(ev,"slimmedMuons");
            std::vector<size_t> probes;
            for (size_t i = 0; i < muons->size(); ++i)
                if (fiducial((*muons)[i])) probes.push_back(i);
            if (probes.empty()) continue;
            fwlite::Handle<GenParticles> gen;
            gen.getByLabel(ev,"packedGenParticles");
            const auto legs = findLegs(*gen);
            std::vector<Pair> edges;
            for (size_t i : probes) {
                for (size_t j = 0; j < legs.size(); ++j) {
                    const auto& mu = (*muons)[i];
                    const auto& g = *legs[j].particle;
                    double d2 = reco::deltaR2(mu,g);
                    if (mu.charge() == g.charge() && d2 < 0.01 && std::abs(mu.pt()/g.pt()-1.) < 0.5)
                        edges.emplace_back(d2,i,j);
                }
            }
            const auto matches = uniquePairs(edges);
            if (matches.empty()) continue;
            const auto triggerObjects = isolatedTriggers(ev, pathCache);
            fwlite::Handle<Candidates> pf;
            pf.getByLabel(ev,"packedPFCandidates");
            Counters eventCounts;
            for (const auto& entry : matches) {
                const auto& mu = (*muons)[entry.first];
                TriggerStages matched;
                for (const auto& trig : triggerObjects) {
                    if (reco::deltaR2(mu, trig.object) >= 0.09) continue;
                    matched.preEcal |= trig.stages.preEcal;
                    matched.postEcal |= trig.stages.postEcal;
                    matched.final |= trig.stages.final;
                }
                measure(mu,entry.second,legs,*pf,*gen,eventCounts,sign,matched);
            }
            for (const auto& item : eventCounts) {
                c[item.first].n += item.second.n;
                c[item.first].sumSign += item.second.sumSign;
            }
            // Sum event-level moments for the ratio uncertainty, allowing two
            // correlated probes and using the square of the generator sign.
            const auto denominator = eventCounts.at("legs").n;
            c["moment_legsSquared"].n += denominator*denominator*sign*sign;
            const auto triggeredLegs = eventCounts.at("triggered_legs").n;
            c["moment_triggered_legsSquared"].n += triggeredLegs*triggeredLegs*sign*sign;
            for (const auto& item : eventCounts) {
                if (item.first.find("Flip") == std::string::npos) continue;
                const auto numerator = item.second.n;
                c["moment_"+item.first+"_squared"].n += numerator*numerator*sign*sign;
                c["moment_"+item.first+"_timesLegs"].n += numerator*denominator*sign*sign;
                if (item.first.find("triggered_") == 0)
                    c["moment_"+item.first+"_timesTriggeredLegs"].n += numerator*triggeredLegs*sign*sign;
            }
        }
    }
    std::ofstream out(output);
    if (!out) throw std::runtime_error(std::string("Cannot open output ")+output);
    out << "counter\tn\tsumSign\n";
    for (const auto& item : c)
        out << item.first << '\t' << item.second.n << '\t' << item.second.sumSign << '\n';
    out.close();
    if (!out) throw std::runtime_error(std::string("Failed writing ")+output);
    std::cout << "Processed " << seen << " events into " << output << std::endl;
}
