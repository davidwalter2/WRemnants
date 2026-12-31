"""Trigger and isolation efficiency of the muons with pT > 26 GeV vs what happens to the second muon.

Same probe as mw_with_mu_eta_pt.py --makeInsituEffMC (exactly one good global muon with pT > 26 GeV,
matched to a prompt generator muon), but with the uncalibrated KF muons and only the sign of the
generator weight. The trigger efficiency is split with the non-isolated single-muon paths
(HLT_Mu24_eta2p1 || HLT_TkMu24_eta2p1, |eta| < 2.1). The offline isolation is split in its components.
"""

import argparse
import glob
import random

import hist
import h5py
import narf  # noqa: F401
import ROOT
from wums import ioutils, logging, output_tools

import wremnants.production.muon_selections  # noqa: F401 (loads the C++ helpers)

BASE = "/scratch/submit/cms/wmass/NanoAOD"
SAMPLES = {
    "Wplus": "WplusJetsToMuNu_H2ErratumFix_PDFExt_TuneCP5_13TeV*",
    "Wminus": "WminusJetsToMuNu_H2ErratumFix_PDFExt_TuneCP5_13TeV*",
    "DY50": "DYJetsToMuMu_H2ErratumFix_PDFExt_TuneCP5_13TeV*",
    "DY10to50": "DYJetsToMuMu_M-10to50_H2ErratumFix_TuneCP5_13TeV*",
    "DY2to10": "DYJetsToMuMu_M-2to10_BornPt-10_largePtScales*",
    "DY0p2to2": "DYJetsToMuMu_M-0p2to2_BornPt-10_largePtScales*",
}

ROOT.gInterpreter.Declare("""
namespace secondmu {
using ROOT::VecOps::RVec;
// index of the prompt generator muon of the wanted charge closest to (eta, phi), or the leading one
// if maxdr < 0
int genMuon(const RVec<bool> &sel, const RVec<int> &pdg, const RVec<float> &pt, const RVec<float> &eta,
            const RVec<float> &phi, int charge, float e, float p, float maxdr) {
  int best = -1;
  float val = maxdr < 0 ? -1.f : maxdr;
  for (size_t i = 0; i < pt.size(); i++) {
    if (!sel[i] || pdg[i] != -13 * charge) continue;
    if (maxdr < 0) { if (pt[i] > val) { val = pt[i]; best = i; } }
    else { float dr = ROOT::VecOps::DeltaR(e, eta[i], p, phi[i]); if (dr < val) { val = dr; best = i; } }
  }
  return best;
}
// 0: PF muon with loose ID, 1: other muon in the NanoAOD, 2: no muon although pT > 3 GeV, |eta| < 2.4,
// 3: pT < 3 GeV (NanoAOD threshold) or |eta| > 2.4, 4: no second generator muon (W)
int partner(int ip, int probe, int charge, const RVec<float> &gpt, const RVec<float> &geta, const RVec<float> &gphi,
            const RVec<float> &pt, const RVec<float> &eta, const RVec<float> &phi, const RVec<int> &q, const RVec<bool> &loose) {
  if (ip < 0) return 4;
  int res = -1;
  for (size_t i = 0; i < pt.size(); i++) {
    if ((int)i == probe || q[i] != -charge) continue;
    if (ROOT::VecOps::DeltaR(eta[i], geta[ip], phi[i], gphi[ip]) > 0.1) continue;
    float r = pt[i] / gpt[ip];
    if (r < 0.5 || r > 2) continue;
    if (loose[i]) return 0;
    res = 1;
  }
  if (res == 1) return 1;
  return (gpt[ip] > 3 && std::abs(geta[ip]) < 2.4) ? 2 : 3;
}
// pT sum of the prompt generator photons in lo < dR < hi
float photons(const RVec<bool> &sel, const RVec<float> &pt, const RVec<float> &eta, const RVec<float> &phi,
              float e, float p, float lo, float hi) {
  float s = 0;
  for (size_t i = 0; i < pt.size(); i++) {
    if (!sel[i]) continue;
    float dr = ROOT::VecOps::DeltaR(e, eta[i], p, phi[i]);
    if (dr > lo && dr < hi) s += pt[i];
  }
  return s;
}
}
""")


def build(files):
    d = ROOT.ROOT.RDataFrame("Events", files)
    d = d.Define("w", "std::copysign(1.0, genWeight)")
    d = d.Define(
        "probes",
        "Muon_isGlobal && Muon_highPurity && Muon_standalonePt > 15 && Muon_standaloneNumberOfValidHits > 0"
        " && wrem::vectDeltaR2(Muon_standaloneEta, Muon_standalonePhi, Muon_eta, Muon_phi) < 0.09"
        " && Muon_pt > 26 && abs(Muon_eta) < 2.4",
    )
    d = d.Filter("Sum(probes) == 1").Define("ip", "(int)ROOT::VecOps::ArgMax(probes)")
    for v in ("pt", "eta", "phi", "charge"):
        d = d.Define(f"mu_{v}", f"Muon_{v}[ip]")
    d = d.Filter("mu_pt < 65")
    d = d.Define("genMu", "ROOT::VecOps::RVec<bool>(GenPart_status == 1 && (GenPart_statusFlags & 1) && abs(GenPart_pdgId) == 13)")
    d = d.Define("genPh", "ROOT::VecOps::RVec<bool>(GenPart_status == 1 && (GenPart_statusFlags & 1) && GenPart_pdgId == 22)")
    g = "genMu, GenPart_pdgId, GenPart_pt, GenPart_eta, GenPart_phi"
    d = d.Filter(f"secondmu::genMuon({g}, mu_charge, mu_eta, mu_phi, 0.3) >= 0")
    d = d.Define("ig2", f"secondmu::genMuon({g}, -mu_charge, 0, 0, -1)")
    d = d.Define(
        "cat",
        "secondmu::partner(ig2, ip, mu_charge, GenPart_pt, GenPart_eta, GenPart_phi, Muon_pt, Muon_eta, Muon_phi,"
        " Muon_charge, ROOT::VecOps::RVec<bool>(Muon_looseId))",
    )
    d = d.Define("dr2", "ig2 < 0 ? 9.f : (float)ROOT::VecOps::DeltaR(mu_eta, GenPart_eta[ig2], mu_phi, GenPart_phi[ig2])")
    d = d.Define("ratio2", "ig2 < 0 ? 0.f : GenPart_pt[ig2] / mu_pt")
    # boson = all prompt leptons and photons
    d = d.Define("bos", "GenPart_status == 1 && (GenPart_statusFlags & 1) && (GenPart_pdgId == 22 || (abs(GenPart_pdgId) >= 11 && abs(GenPart_pdgId) <= 16))")
    d = d.Define("bx", "Sum(GenPart_pt[bos] * cos(GenPart_phi[bos]))").Define("by", "Sum(GenPart_pt[bos] * sin(GenPart_phi[bos]))")
    d = d.Define("ut", "std::clamp((float)wrem::zqtproj0_boson(mu_pt, mu_phi, (float)std::hypot(bx, by), (float)std::atan2(by, bx)), -29.99f, 99.99f)")
    d = d.Define("fsr", "secondmu::photons(genPh, GenPart_pt, GenPart_eta, GenPart_phi, mu_eta, mu_phi, 0.05, 0.3) / mu_pt")
    d = d.Define("id", "(bool)(Muon_mediumId[ip] && abs(Muon_dxybs[ip]) < 0.05)").Filter("id")
    d = d.Define("noniso", "(bool)(HLT_Mu24_eta2p1 || HLT_TkMu24_eta2p1)")
    d = d.Define("trg", "(bool)((HLT_IsoMu24 || HLT_IsoTkMu24) && wrem::hasTriggerMatch(mu_eta, mu_phi, TrigObj_eta[wrem::goodMuonTriggerCandidate<wrem::Era::Era_2016PostVFP>(TrigObj_id, TrigObj_filterBits)], TrigObj_phi[wrem::goodMuonTriggerCandidate<wrem::Era::Era_2016PostVFP>(TrigObj_id, TrigObj_filterBits)]))")
    for c in ("chg", "neu", "pho", "pu", "all"):
        d = d.Define(f"i{c}", f"Muon_vtxAgnPfRelIso04_{c}[ip]")
    d = d.Define("iso", "iall < 0.15f")
    d = d.Define("iNoPho", "ichg + std::max(0.f, ineu - 0.5f * ipu)")
    d = d.Define("aeta", "abs(mu_eta)")
    return d


def histograms(d):
    B, V, I = hist.axis.Boolean, hist.axis.Variable, hist.axis.Integer
    status = [B(name="noniso"), B(name="trg"), B(name="iso")]
    eta = hist.axis.Regular(48, -2.4, 2.4, name="eta")
    pt = V([*range(26, 39), 40, 42, 45, 50, 65], name="pt", overflow=False)
    ut = V([-30, -10, -5, 0, 5, 10, 20, 40, 100], name="ut", underflow=False, overflow=False)
    cat = I(0, 5, name="cat", underflow=False, overflow=False)
    aeta = V([0, 0.9, 1.2, 2.1, 2.4], name="aeta", underflow=False)
    cpt = V([26, 30, 35, 42, 65], name="pt", underflow=False)
    dr = V([0, 0.01, 0.05, 0.1, 0.2, 0.3, 0.4, 0.5], name="dr", underflow=False)
    ratio = V([0, 0.05, 0.09, 0.15, 0.3, 0.6], name="ratio", underflow=False)
    fsr = V([0, 1e-6, 0.03, 0.1], name="fsr", underflow=True)
    st = ["noniso", "trg", "iso"]
    fine = d.HistoBoost(
        "fine", [eta, pt, hist.axis.Regular(2, -2, 2, name="charge"), ut, cat, *status],
        ["mu_eta", "mu_pt", "mu_charge", "ut", "cat", *st, "w"])
    part = d.HistoBoost(
        "partner", [aeta, cpt, ut, cat, dr, ratio, fsr, *status],
        ["aeta", "mu_pt", "ut", "cat", "dr2", "ratio2", "fsr", *st, "w"])
    out = [fine, part]
    p = d.Filter("trg")
    for c in ("iall", "iNoPho", "ichg", "ipho"):
        out.append(p.HistoBoost(
            f"iso_{c}", [aeta, cpt, ut, cat, fsr, hist.axis.Regular(100, 0, 0.5, name="riso", underflow=False)],
            ["aeta", "mu_pt", "ut", "cat", "fsr", c, "w"]))
    return out


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--sample", choices=SAMPLES, required=True)
    parser.add_argument("--maxFiles", type=int, default=100)
    parser.add_argument("-j", "--threads", type=int, default=32)
    parser.add_argument("-o", "--output", required=True)
    args = parser.parse_args()
    logger = logging.setup_logger(__file__, 3)
    files = sorted(glob.glob(f"{BASE}/{SAMPLES[args.sample]}/NanoV9MCPostVFP_TrackFitV722_NanoProdv6/**/*.root", recursive=True))
    random.Random(1).shuffle(files)
    logger.info(f"{args.sample}: {len(files)} files, using {min(args.maxFiles, len(files))}")
    ROOT.ROOT.EnableImplicitMT(args.threads)
    d = build(files[: args.maxFiles])
    hs = histograms(d)
    with h5py.File(args.output, "w") as f:
        for h in hs:
            ioutils.pickle_dump_h5py(h.GetName() if hasattr(h, "GetName") else h.name, h.GetValue(), f)
        ioutils.pickle_dump_h5py("meta", {"files": files[: args.maxFiles], "args": vars(args)}, f)
    logger.info(f"wrote {args.output}, sum fine {hs[0].GetValue().sum()}")
