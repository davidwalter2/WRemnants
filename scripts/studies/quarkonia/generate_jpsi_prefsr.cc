// Unfiltered pre-FSR reference for UL16 JPsiToMuMu_Pt8toInf-pythia8 (and Pt0to8).
// Run in CMSSW_10_6_30_patch1 (Pythia 8.240 / CP5). Records both the unfiltered
// pre-FSR J/psi -> mu+ mu- decays (pT >= 15 GeV) and the exact event-level
// oniafilter * mumugenfilter pass sums so numerator and denominator share the
// identical Pythia8 cross section.
#include "Pythia8/Pythia.h"
#include <cmath>
#include <fstream>
#include <iomanip>
#include <iostream>
#include <vector>

using Pythia8::Pythia;
using Pythia8::Vec4;

Vec4 unit(Vec4 v) { return v / v.pAbs(); }

int main(int argc, char **argv) {
  if (argc != 7) {
    std::cerr << "Usage: generate_jpsi_prefsr settings output.csv seed nEvents pTHatMin pTHatMax\n";
    return 1;
  }
  std::string output = argv[2];
  int n = std::stoi(argv[4]);
  Pythia p;
  if (!p.readFile(argv[1])) return 2;
  for (const std::string &setting : std::vector<std::string>{
           "Random:setSeed = on", std::string("Random:seed = ") + argv[3],
           std::string("PhaseSpace:pTHatMin = ") + argv[5],
           std::string("PhaseSpace:pTHatMax = ") + argv[6],
           "Next:numberCount = 0", "Next:numberShowEvent = 0"}) {
    if (!p.readString(setting)) return 2;
  }
  if (!p.init()) return 3;

  std::ofstream f(output);
  f << std::setprecision(12) << "event,pt,y,costheta,phi,weight\n";
  unsigned long decays = 0, decays_written = 0;
  double pass_pt8toInf_sumw = 0.0;
  double pass_pt0to8_sumw = 0.0;

  for (int i = 0; i < n; ++i) {
    if (!p.next()) continue;
    const double w = p.info.weight();

    // Evaluate McM generator filters: oniafilter (status 2 J/psi) + mumugenfilter.
    bool has_jpsi_pt8 = false;
    bool has_jpsi_pt0to8 = false;
    std::vector<int> mu_plus, mu_minus;

    for (int j = 0; j < p.event.size(); ++j) {
      const auto &part = p.event[j];
      if (part.id() == 443 && !part.isFinal()) {
        // Status-2 decayed J/psi (check that daughters are not another 443 copy)
        auto dlist = part.daughterList();
        bool is_copy = false;
        for (int idx : dlist) {
          if (p.event[idx].id() == 443) is_copy = true;
        }
        if (!is_copy) {
          if (part.pT() >= 8.0) has_jpsi_pt8 = true;
          if (part.pT() >= 0.0 && part.pT() < 8.0) has_jpsi_pt0to8 = true;
          if (dlist.size() == 2) {
            const auto &a = p.event[dlist[0]], &b = p.event[dlist[1]];
            if (std::abs(a.id()) == 13 && a.id() == -b.id()) {
              ++decays;
              if (part.pT() >= 15.0) {
                Vec4 negative = a.id() == 13 ? a.p() : b.p();
                negative.bstback(part.p());
                const double z = std::copysign(
                    std::sqrt(6500. * 6500. - 0.93827208816 * 0.93827208816),
                    part.pz());
                Vec4 beam1(0., 0., z, 6500.), beam2(0., 0., -z, 6500.);
                beam1.bstback(part.p());
                beam2.bstback(part.p());
                auto axisZ = unit(unit(beam1) - unit(beam2));
                auto axisY = unit(cross3(beam1, -beam2));
                auto axisX = cross3(axisY, axisZ);
                f << i << ',' << part.pT() << ',' << part.y() << ','
                  << dot3(unit(negative), axisZ) << ','
                  << std::atan2(dot3(negative, axisY), dot3(negative, axisX))
                  << ',' << w << '\n';
                ++decays_written;
              }
            }
          }
        }
      } else if (part.isFinal() && std::abs(part.id()) == 13) {
        if (part.pT() > 0.5 && std::abs(part.eta()) < 2.6) {
          if (part.id() == -13) mu_plus.push_back(j);
          else mu_minus.push_back(j);
        }
      }
    }

    bool pass_mumu = false;
    if (has_jpsi_pt8 || has_jpsi_pt0to8) {
      for (int ip : mu_plus) {
        for (int im : mu_minus) {
          double m = (p.event[ip].p() + p.event[im].p()).mCalc();
          if (m > 2.0 && m < 4.0) {
            pass_mumu = true;
            break;
          }
        }
        if (pass_mumu) break;
      }
    }
    if (has_jpsi_pt8 && pass_mumu) pass_pt8toInf_sumw += w;
    if (has_jpsi_pt0to8 && pass_mumu) pass_pt0to8_sumw += w;
  }

  f.close();
  if (!f || p.info.nAccepted() < 0.99 * n) return 4;
  std::ofstream meta(output + ".json");
  meta << std::setprecision(15)
       << "{\"seed\":" << argv[3]
       << ",\"accepted\":" << p.info.nAccepted()
       << ",\"decays\":" << decays
       << ",\"decays_written\":" << decays_written
       << ",\"sumw\":" << p.info.weightSum()
       << ",\"pass_pt8toInf_sumw\":" << pass_pt8toInf_sumw
       << ",\"pass_pt0to8_sumw\":" << pass_pt0to8_sumw
       << ",\"sigma_pb\":" << p.info.sigmaGen() * 1e9
       << ",\"sigma_err_pb\":" << p.info.sigmaErr() * 1e9
       << ",\"pthat\":[" << argv[5] << "," << argv[6] << "]}\n";
  return meta ? 0 : 5;
}
