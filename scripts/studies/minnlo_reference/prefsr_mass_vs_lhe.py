"""Pre-FSR dilepton mass versus the LHE boson mass, event by event (WRemnants PR #750).

Pythia preserves the invariant mass of the hard system: the intrinsic kT and the ISR recoil are boosts of the boson,
which change the Collins-Soper angles but not the mass. The pre-FSR dilepton mass therefore has to reproduce the mass
of the LHE boson if the pre-FSR four-vectors are built correctly. GenPart stores pt, eta and phi of the massive
leptons but mass 0, so the mass is either taken from the PDG (PR #750) or left at 0 (before). The pre-FSR leptons are
selected with the analysis definition (generator_level_definitions.define_prefsr_vars of the PR #750 branch).
LHEPart is stored with a 13-bit mantissa: the LHE masses are truncated by up to 2^-13 of the value (8 MeV at 91 GeV).
"""

import argparse
import glob
import json

import numpy as np
import ROOT

from wremnants.production import generator_level_definitions as gld

ROOT.EnableImplicitMT(1)


def lepton_vector(idx, mass):
    return f"ROOT::Math::PtEtaPhiMVector(GenPart_pt[prefsrLeps[{idx}]], GenPart_eta[prefsrLeps[{idx}]], GenPart_phi[prefsrLeps[{idx}]], {mass})"


def run(files, nmax):
    df = ROOT.RDataFrame("Events", files)
    if nmax:
        df = df.Range(nmax)
    df = df.Define("isEvenEvent", "event % 2 == 0")  # as in the histmakers
    df = gld.define_prefsr_vars(df)  # massVgen with PDG lepton masses
    df = df.Define(
        "massVgen0", f"({lepton_vector(0, 0.)} + {lepton_vector(1, 0.)}).mass()"
    )
    df = df.Define(
        "lheZ",
        "ROOT::VecOps::RVec<int> idx; for (std::size_t i = 0; i < LHEPart_pdgId.size(); ++i) "
        "if (LHEPart_pdgId[i] == 23 && LHEPart_status[i] == 2) idx.push_back(i); return idx;",
    )
    df = df.Filter("lheZ.size() == 1")
    df = df.Define("massLHE", "LHEPart_mass[lheZ[0]]")
    df = df.Define(
        "lheLeps",
        "ROOT::VecOps::Nonzero(LHEPart_status == 1 && abs(LHEPart_pdgId) >= 11 && abs(LHEPart_pdgId) <= 16)",
    )
    df = df.Define("lheLepMass", "ROOT::VecOps::Take(LHEPart_mass, lheLeps)")
    df = df.Define("lheLepPdg", "ROOT::VecOps::Take(LHEPart_pdgId, lheLeps)")
    df = df.Define("prefsrPdg", "GenPart_pdgId[prefsrLeps[0]]")
    cols = ["massVgen", "massVgen0", "massLHE", "prefsrPdg"]
    a = df.AsNumpy(cols + ["lheLepMass", "lheLepPdg"])
    return a


def summary(a):
    d1 = a["massVgen"] - a["massLHE"]
    d0 = a["massVgen0"] - a["massLHE"]
    lhem = np.concatenate([np.asarray(x) for x in a["lheLepMass"]])
    q = [1, 16, 50, 84, 99]
    ulp = 2.0 ** (
        np.floor(np.log2(a["massLHE"])) - 13
    )  # LHEPart_mass resolution (13-bit mantissa, truncated)
    within = np.mean((d1 >= -1e-4) & (d1 <= ulp + 1e-4))
    return {
        "events": int(len(d1)),
        "prefsr_lepton": int(np.abs(a["prefsrPdg"]).max()),
        "lhe_lepton_mass_GeV": {
            str(v): int(c)
            for v, c in zip(*np.unique(np.round(lhem, 5), return_counts=True))
        },
        "pdg_masses_minus_lhe_GeV_quantiles": dict(
            zip(map(str, q), np.percentile(d1, q).round(6).tolist())
        ),
        "massless_minus_lhe_GeV_quantiles": dict(
            zip(map(str, q), np.percentile(d0, q).round(6).tolist())
        ),
        "pdg_masses_within_lhe_resolution": float(within),
        "massless_within_lhe_resolution": float(
            np.mean((d0 >= -1e-4) & (d0 <= ulp + 1e-4))
        ),
        "mean_shift_massless_minus_pdg_GeV": float(np.mean(d0 - d1)),
    }


def main():
    p = argparse.ArgumentParser()
    p.add_argument(
        "--sample", action="append", nargs=2, metavar=("NAME", "GLOB"), required=True
    )
    p.add_argument("--nfiles", type=int, default=2)
    p.add_argument("--nmax", type=int, default=0)
    p.add_argument("--out", default=None)
    args = p.parse_args()
    res = {}
    for name, pattern in args.sample:
        files = sorted(glob.glob(pattern))[: args.nfiles]
        res[name] = dict(files=files, **summary(run(files, args.nmax)))
        print(
            name,
            json.dumps({k: v for k, v in res[name].items() if k != "files"}, indent=1),
        )
    if args.out:
        with open(args.out, "w") as f:
            json.dump(res, f, indent=1)


if __name__ == "__main__":
    main()
