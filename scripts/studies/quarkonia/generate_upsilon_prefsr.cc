// Unfiltered pre-FSR reference for the three UL16 MultiResonanceFilter samples.
// Run in their GEN release. Only the external PHOTOS and event filters are
// omitted; dimuon angles and parent momenta are taken before these steps.
#include "Pythia8/Pythia.h"
#include <cmath>
#include <fstream>
#include <iomanip>
#include <iostream>
#include <stdexcept>

using Pythia8::Pythia;
using Pythia8::Vec4;

Vec4 unit(Vec4 v) { return v / v.pAbs(); }

int main(int argc, char **argv) {
  if (argc != 7) {
    std::cerr << "Usage: generate_upsilon_prefsr settings output.csv seed nEvents pTHatMin pTHatMax\n";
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
  f << std::setprecision(12) << "event,state,pt,y,costheta,phi,weight\n";
  unsigned decays = 0;
  for (int i=0; i<n; ++i) {
    if (!p.next()) continue;
    for (int j=0; j<p.event.size(); ++j) {
      const auto &parent = p.event[j];
      int state = parent.id()==553 ? 1 : parent.id()==100553 ? 2 : parent.id()==200553 ? 3 : 0;
      if (!state) continue;
      auto daughters = parent.daughterList();
      if (daughters.size()!=2) continue;
      const auto &a=p.event[daughters[0]], &b=p.event[daughters[1]];
      if (std::abs(a.id())!=13 || a.id()!=-b.id()) continue;
      Vec4 negative = a.id()==13 ? a.p() : b.p();
      negative.bstback(parent.p());
      const double z = std::copysign(std::sqrt(6500.*6500.-0.93827208816*0.93827208816),parent.pz());
      Vec4 beam1(0.,0.,z,6500.),beam2(0.,0.,-z,6500.);
      beam1.bstback(parent.p()); beam2.bstback(parent.p());
      auto axisZ = unit(unit(beam1)-unit(beam2));
      auto axisY = unit(cross3(beam1,-beam2));
      auto axisX = cross3(axisY,axisZ);
      f << i << ',' << state << ',' << parent.pT() << ',' << parent.y() << ','
        << dot3(unit(negative),axisZ) << ',' << std::atan2(dot3(negative,axisY),dot3(negative,axisX))
        << ',' << p.info.weight() << '\n';
      ++decays;
    }
  }
  f.close();
  if (!f || !decays || p.info.nAccepted()<0.99*n) return 4;
  std::ofstream meta(output+".json");
  meta << std::setprecision(15) << "{\"seed\":" << argv[3] << ",\"accepted\":" << p.info.nAccepted()
       << ",\"decays\":" << decays << ",\"sumw\":" << p.info.weightSum()
       << ",\"sigma_pb\":" << p.info.sigmaGen()*1e9 << ",\"sigma_err_pb\":" << p.info.sigmaErr()*1e9
       << ",\"pthat\":[" << argv[5] << "," << argv[6] << "]}\n";
  return meta ? 0 : 5;
}
