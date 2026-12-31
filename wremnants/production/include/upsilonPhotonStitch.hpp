#ifndef WREMNANTS_UPSILON_PHOTON_STITCH_HPP
#define WREMNANTS_UPSILON_PHOTON_STITCH_HPP

#include <cmath>

namespace upsilon {

// A strict subset of each CMS generator filter. The filter accepts any
// status-1 muon pT>15, |eta|<2.6 after the generator, including ExternalDecays.
// Requiring a prompt final hard-process muon also excludes secondary particles.
// Count first-copy hard leptons to distinguish forced mu decays from tau/e.
template <class I, class F, class S, class P>
bool photonInterior(const I &id, const F &flags, const S &status,
                    const P &pt, const P &eta, bool charged) {
    int muPlus = 0;
    int muMinus = 0;
    bool promptPassing = false;
    for (unsigned i = 0; i < id.size(); ++i) {
        const auto f = flags[i];
        if ((f & (1 << 7)) && (f & (1 << 12))) {
            if (std::abs(id[i]) == 11 || std::abs(id[i]) == 15) return false;
            muPlus += id[i] == -13;
            muMinus += id[i] == 13;
        }
        if (std::abs(id[i]) == 13 && status[i] == 1 && (f & 1) && (f & (1 << 8)) &&
            pt[i] > 16 && std::abs(eta[i]) < 2.5)
            promptPassing = true;
    }
    const bool hardMuonChannel = charged ? muPlus + muMinus == 1 : muPlus == 1 && muMinus == 1;
    return promptPassing && hardMuonChannel;
}
}
#endif
