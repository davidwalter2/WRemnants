#!/usr/bin/env python3
"""Measure fine-binned (0.25-0.5 GeV) HLT_IsoMu24/IsoTkMu24 trigger, Iso, and ID
efficiencies and Data/MC scale factors down to pT = 23 GeV using Z -> mumu
tag-and-probe on 2016PostVFP NanoV9 Data and DYJetsToMuMu MC.
"""

import glob
import os
import pickle

import numpy as np
import ROOT

ROOT.EnableImplicitMT(16)

BASE = "/scratch/submit/cms/wmass/NanoAOD"
OUT_PKL = (
    "/home/submit/david_w/.gemini/antigravity-cli/brain/"
    "4df9df7c-7230-4b02-99ac-d01251da7113/scratch/hlt_turnon_24gev.pkl"
)

PT_EDGES = np.array(
    [
        23.0, 23.5, 24.0, 24.25, 24.5, 24.75, 25.0, 25.25, 25.5, 25.75,
        26.0, 26.5, 27.0, 27.5, 28.0, 29.0, 30.0, 32.0, 34.0, 38.0, 44.0, 55.0,
    ],
    dtype=np.float64,
)
ETA_EDGES = np.array([0.0, 0.9, 1.2, 1.6, 2.1, 2.4], dtype=np.float64)

ROOT.gInterpreter.Declare(r"""
#include <ROOT/RVec.hxx>
#include <cmath>
using ROOT::VecOps::RVec;

struct TnPRes {
    RVec<float> pt;
    RVec<float> abseta;
    RVec<int> charge;
    RVec<int> pass_hlt;
    RVec<int> pass_iso;
    RVec<int> pass_id;
};

static inline float dR2(float e1, float p1, float e2, float p2) {
    float de = e1 - e2;
    float dp = std::remainder(p1 - p2, 2.0f * float(M_PI));
    return de * de + dp * dp;
}

TnPRes extract_probes(
    const RVec<float>& pt, const RVec<float>& eta, const RVec<float>& phi,
    const RVec<int>& charge, const RVec<bool>& medId, const RVec<float>& iso,
    const RVec<float>& dxybs, const RVec<bool>& isGlobal,
    const RVec<int>& to_id, const RVec<int>& to_bits,
    const RVec<float>& to_eta, const RVec<float>& to_phi,
    bool is_mc, const RVec<UChar_t>& genFlav
) {
    TnPRes out;
    const size_t n = pt.size();
    if (n < 2) return out;

    // Collect good HLT_IsoMu24 || HLT_IsoTkMu24 trigger objects (bits 16 or 32)
    RVec<float> te, tp;
    for (size_t k = 0; k < to_id.size(); ++k) {
        if (to_id[k] == 13 && ((to_bits[k] & 16) || (to_bits[k] & 32))) {
            te.push_back(to_eta[k]);
            tp.push_back(to_phi[k]);
        }
    }
    if (te.empty()) return out;

    auto trig_match = [&](size_t i) {
        for (size_t k = 0; k < te.size(); ++k) {
            if (dR2(eta[i], phi[i], te[k], tp[k]) < 0.09f) return true;
        }
        return false;
    };

    for (size_t i = 0; i < n; ++i) {
        if (pt[i] < 26.0f || std::abs(eta[i]) > 2.4f) continue;
        if (!medId[i] || iso[i] >= 0.15f || std::abs(dxybs[i]) >= 0.05f) continue;
        if (is_mc && genFlav[i] != 1 && genFlav[i] != 15) continue;
        if (!trig_match(i)) continue;

        for (size_t j = 0; j < n; ++j) {
            if (j == i) continue;
            if (charge[i] * charge[j] >= 0) continue;
            if (pt[j] < 23.0f || pt[j] >= 55.0f || std::abs(eta[j]) >= 2.4f) continue;
            if (!isGlobal[j]) continue;
            if (is_mc && genFlav[j] != 1 && genFlav[j] != 15) continue;

            // Z mass window 75-105 GeV
            float px = pt[i]*std::cos(phi[i]) + pt[j]*std::cos(phi[j]);
            float py = pt[i]*std::sin(phi[i]) + pt[j]*std::sin(phi[j]);
            float pz = pt[i]*std::sinh(eta[i]) + pt[j]*std::sinh(eta[j]);
            float e1 = pt[i]*std::cosh(eta[i]);
            float e2 = pt[j]*std::cosh(eta[j]);
            float m2 = (e1+e2)*(e1+e2) - (px*px + py*py + pz*pz);
            if (m2 < 75.0f*75.0f || m2 > 105.0f*105.0f) continue;

            int pid = (medId[j] && std::abs(dxybs[j]) < 0.05f) ? 1 : 0;
            int piso = (pid && iso[j] < 0.15f) ? 1 : 0;
            int phlt = (piso && trig_match(j)) ? 1 : 0;

            out.pt.push_back(pt[j]);
            out.abseta.push_back(std::abs(eta[j]));
            out.charge.push_back(charge[j]);
            out.pass_id.push_back(pid);
            out.pass_iso.push_back(piso);
            out.pass_hlt.push_back(phlt);
        }
    }
    return out;
}
""")


def run_sample(files, is_mc, max_files=200):
    files = sorted(files)[:max_files]
    print(f"Processing {len(files)} files (is_mc={is_mc})...")
    df = ROOT.RDataFrame("Events", files)
    df = df.Filter("HLT_IsoMu24 || HLT_IsoTkMu24")
    if is_mc:
        df = df.Define(
            "tnp",
            "extract_probes(Muon_pt, Muon_eta, Muon_phi, Muon_charge, Muon_mediumId, "
            "Muon_pfRelIso04_all, Muon_dxybs, Muon_isGlobal, "
            "TrigObj_id, TrigObj_filterBits, TrigObj_eta, TrigObj_phi, true, Muon_genPartFlav)",
        )
        df = df.Define("w_ev", "genWeight > 0 ? 1.0 : -1.0")
    else:
        df = df.Define("dummy_flav", "ROOT::VecOps::RVec<UChar_t>(Muon_pt.size(), 1)")
        df = df.Define(
            "tnp",
            "extract_probes(Muon_pt, Muon_eta, Muon_phi, Muon_charge, Muon_mediumId, "
            "Muon_pfRelIso04_all, Muon_dxybs, Muon_isGlobal, "
            "TrigObj_id, TrigObj_filterBits, TrigObj_eta, TrigObj_phi, false, dummy_flav)",
        )
        df = df.Define("w_ev", "1.0")

    df = df.Filter("tnp.pt.size() > 0")
    df = (
        df.Define("p_pt", "tnp.pt")
        .Define("p_abseta", "tnp.abseta")
        .Define("p_w_all", "ROOT::VecOps::RVec<double>(tnp.pt.size(), w_ev)")
        .Define("p_w_id", "ROOT::VecOps::RVec<double>(tnp.pass_id) * w_ev")
        .Define("p_w_iso", "ROOT::VecOps::RVec<double>(tnp.pass_iso) * w_ev")
        .Define("p_w_hlt", "ROOT::VecOps::RVec<double>(tnp.pass_hlt) * w_ev")
    )

    m_pt = (len(PT_EDGES) - 1, PT_EDGES)
    m_eta = (len(ETA_EDGES) - 1, ETA_EDGES)
    h_all = df.Histo2D(("h_all", "", m_eta[0], m_eta[1], m_pt[0], m_pt[1]), "p_abseta", "p_pt", "p_w_all")
    h_id = df.Histo2D(("h_id", "", m_eta[0], m_eta[1], m_pt[0], m_pt[1]), "p_abseta", "p_pt", "p_w_id")
    h_iso = df.Histo2D(("h_iso", "", m_eta[0], m_eta[1], m_pt[0], m_pt[1]), "p_abseta", "p_pt", "p_w_iso")
    h_hlt = df.Histo2D(("h_hlt", "", m_eta[0], m_eta[1], m_pt[0], m_pt[1]), "p_abseta", "p_pt", "p_w_hlt")

    def to_np(h):
        hh = h.GetValue()
        ne, np_ = len(ETA_EDGES) - 1, len(PT_EDGES) - 1
        vals = np.zeros((ne, np_))
        errs2 = np.zeros((ne, np_))
        for ie in range(ne):
            for ip in range(np_):
                vals[ie, ip] = hh.GetBinContent(ie + 1, ip + 1)
                errs2[ie, ip] = hh.GetBinError(ie + 1, ip + 1) ** 2
        return vals, errs2

    return {
        "all": to_np(h_all),
        "id": to_np(h_id),
        "iso": to_np(h_iso),
        "hlt": to_np(h_hlt),
    }


def main():
    data_files = []
    for run in ["Run2016FDataPostVFP", "Run2016GDataPostVFP", "Run2016HDataPostVFP"]:
        data_files.extend(
            glob.glob(f"{BASE}/SingleMuon/NanoV9{run}_TrackFitV722_NanoProdv6/**/*.root", recursive=True)
        )
    mc_files = glob.glob(
        f"{BASE}/DYJetsToMuMu_H2ErratumFix_TuneCP5_13TeV-powhegMiNNLO-pythia8-photos/"
        f"NanoV9MCPostVFP_TrackFitV722_NanoProdv6/**/*.root",
        recursive=True,
    )
    if not mc_files:
        mc_files = glob.glob(
            f"{BASE}/DYJetsToMuMu_H2ErratumFix_PDFExt_TuneCP5_13TeV-powhegMiNNLO-pythia8-photos/"
            f"NanoV9MCPostVFP_TrackFitV722_NanoProdv6/**/*.root",
            recursive=True,
        )
    print(f"Found {len(data_files)} Data files, {len(mc_files)} DY MC files")
    res_data = run_sample(data_files, is_mc=False, max_files=300)
    res_mc = run_sample(mc_files, is_mc=True, max_files=200)

    with open(OUT_PKL, "wb") as fp:
        pickle.dump({"pt_edges": PT_EDGES, "eta_edges": ETA_EDGES, "data": res_data, "mc": res_mc}, fp)

    # Print HLT turn-on table (pass_hlt / pass_iso) per |eta| region
    for ie in range(len(ETA_EDGES) - 1):
        print(f"\n=== HLT (IsoMu24||IsoTkMu24) given ID+Iso | |eta| in [{ETA_EDGES[ie]:.1f}, {ETA_EDGES[ie+1]:.1f}) ===")
        print(f"{'pT [GeV]':<14s} {'N_data':>9s} {'eff_Data':>9s} {'eff_MC':>9s} {'SF_HLT':>9s} {'err_SF':>8s}")
        for ip in range(len(PT_EDGES) - 1):
            nd_den = res_data["iso"][0][ie, ip]
            nd_num = res_data["hlt"][0][ie, ip]
            nm_den = res_mc["iso"][0][ie, ip]
            nm_num = res_mc["hlt"][0][ie, ip]
            ed = nd_num / max(nd_den, 1.0)
            em = nm_num / max(nm_den, 1.0)
            # Binomial stat err
            ed_e = np.sqrt(max(ed * (1 - ed), 0.0) / max(nd_den, 1.0))
            em_e = np.sqrt(max(em * (1 - em), 0.0) / max(nm_den, 1.0))
            sf = ed / max(em, 1e-9)
            sf_e = sf * np.sqrt((ed_e / max(ed, 1e-9)) ** 2 + (em_e / max(em, 1e-9)) ** 2)
            print(f"[{PT_EDGES[ip]:5.2f},{PT_EDGES[ip+1]:5.2f}) {nd_den:9.0f} {ed:9.4f} {em:9.4f} {sf:9.4f} {sf_e:8.4f}")

    # Event gain summary for pT > 26 vs 25 vs 24 GeV
    n_pass_26 = res_data["hlt"][0][:, PT_EDGES[:-1] >= 26.0].sum()
    n_pass_25 = res_data["hlt"][0][:, PT_EDGES[:-1] >= 25.0].sum()
    n_pass_24 = res_data["hlt"][0][:, PT_EDGES[:-1] >= 24.0].sum()
    print(f"\nData HLT+ID+Iso probe yield: pT>=26: {n_pass_26:.0f} | pT>=25: {n_pass_25:.0f} (+{100*(n_pass_25/n_pass_26-1):.2f}%) | pT>=24: {n_pass_24:.0f} (+{100*(n_pass_24/n_pass_26-1):.2f}%)")


if __name__ == "__main__":
    main()
