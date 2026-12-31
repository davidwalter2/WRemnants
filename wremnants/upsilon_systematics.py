"""Reconstructed-event weight factors for the 2016 post-VFP Υ background skims.

All factors multiply the existing pre-prefire signed event weight, including the
10–50 GeV DY large-pT-scale correction when applicable. Keep the independent
generator normalization and the production PDF central value.
"""

from pathlib import Path


PREFIRE_NAMES = [
    "ecalL1PrefireDown", "ecalL1PrefireUp", "muonL1PrefireStatDown",
    "muonL1PrefireStatUp", "muonL1PrefireSystDown", "muonL1PrefireSystUp",
]
PDF_NAMES = [f"DYpdfNNPDF31_{i:03d}Up" for i in range(1, 101)]
ALPHAS_NAMES = ["DYalphaSDown", "DYalphaSUp"]
SCALE_NAMES = [
    "DYscaleMuR0p5MuF0p5", "DYscaleMuR0p5MuF1", "DYscaleMuR1MuF0p5",
    "DYscaleMuR1MuF2", "DYscaleMuR2MuF1", "DYscaleMuR2MuF2",
]
PREFIRE_BRANCHES = [
    "L1PreFiringWeight_ECAL_Nom", "L1PreFiringWeight_Muon_Nom",
    "L1PreFiringWeight_ECAL_Dn", "L1PreFiringWeight_ECAL_Up",
    "L1PreFiringWeight_Muon_StatDn", "L1PreFiringWeight_Muon_StatUp",
    "L1PreFiringWeight_Muon_SystDn", "L1PreFiringWeight_Muon_SystUp",
]


def define_event_weights(df, sample, *, mapped_muon=False):
    """Add prefireNom and systWeights, returning their dataframe and ordered variation names."""
    import ROOT

    dy = sample in ("dy2to10", "dy10to50")
    ecal, muon, ecal_down, ecal_up = PREFIRE_BRANCHES[:4]
    if mapped_muon:
        from wremnants.upsilon_prefiring import define_muon_map_weights

        columns = ["Muon_eta", "Muon_pt", "Muon_phi", "Muon_charge", "Muon_looseId"]
        df, muon_names = define_muon_map_weights(df, columns)
        muon = "mappedMuonNom"
        branches = [ecal, ecal_down, ecal_up]
        prefiring = f"upsilon::mappedPrefireWeights({ecal}, {muon}, {ecal_down}, {ecal_up}, mappedMuonWeights)"
        names = [*PREFIRE_NAMES[:2], *muon_names]
    else:
        branches = list(PREFIRE_BRANCHES)
        prefiring = f"upsilon::prefireWeights({', '.join(branches)})"
        names = PREFIRE_NAMES
    if dy:
        branches += ["LHEPdfWeight", "LHEScaleWeight"]
    missing = set(branches).difference(str(c) for c in df.GetColumnNames())
    if missing:
        raise ValueError(f"{sample} is missing required weight branches {sorted(missing)}")

    path = Path(__file__).resolve().parent / "production/include/upsilonWeights.hpp"
    if not ROOT.gInterpreter.Declare(f'#include "{path}"'):
        raise RuntimeError("Could not load Υ systematic weight helpers")
    df = df.Define("prefireNom", f"double({ecal})*double({muon})")
    if dy:
        prefiring = f"upsilon::withDYWeights({prefiring}, prefireNom, LHEPdfWeight, LHEScaleWeight)"
        names = names + PDF_NAMES + ALPHAS_NAMES + SCALE_NAMES
    df = df.Define("systWeights", prefiring)
    return df, names
