"""Masses of the generator leptons stored in MiniAOD (prunedGenParticles), by Pythia status code.

NanoAOD stores GenPart_mass = 0 for leptons; MiniAOD keeps the mass of every generator particle. Status 746 are the
pre-FSR copies written by PHOTOS (the pre-FSR leptons of the analysis), status 2 decayed taus, status 1 final state.
Reads the split leaves with uproot, so no CMSSW dictionaries are needed. Copy the files locally first, e.g. with
ROOT.TFile.Cp("root://cms-xrd-global.cern.ch//store/mc/...", "local.root").
"""

import argparse

import awkward as ak
import numpy as np
import uproot

P = "recoGenParticles_prunedGenParticles__PAT.obj"


def leaf(tree, suffix):
    key = next(k for k in tree.keys() if P in k and k.endswith(suffix))
    return tree[key].array()


def main():
    p = argparse.ArgumentParser()
    p.add_argument(
        "--file", action="append", nargs=2, metavar=("PDGID", "FILE"), required=True
    )
    args = p.parse_args()
    for lep, fname in args.file:
        lep = int(lep)
        t = uproot.open(fname)["Events"]
        pdg, st = leaf(t, "m_state.pdgId_"), leaf(t, "m_state.status_")
        m = leaf(t, "p4Polar_.fCoordinates.fM")
        sel = abs(pdg) == lep
        print(f"== {fname}: {t.num_entries} events, |pdgId| {lep} by status")
        for s in np.unique(ak.to_numpy(ak.flatten(st[sel]))):
            mm = ak.to_numpy(ak.flatten(m[sel & (st == s)]))
            u, c = np.unique(np.round(mm, 6), return_counts=True)
            print(
                f"   status {s}: {len(mm)}, masses "
                + ", ".join(f"{x:.6f} x{k}" for x, k in zip(u, c))
            )


if __name__ == "__main__":
    main()
