"""Run with python scripts/tests/test_low_mass_dimuon_veto.py in the analysis environment."""
import math
import unittest

import ROOT

from wremnants.production.muon_selections import apply_low_mass_dimuon_veto


class TestLowMassDimuonVeto(unittest.TestCase):
    def test_event_selection(self):
        mass = 0.1056583745
        candidate = dict(pt=4., eta=0., phi=0., mass=mass, charge=-1, looseId=1, dz=0.)
        # With a 40 GeV tag, these pair masses straddle 12 GeV inside the cone.
        def at_mass(mll):
            cos_phi = (math.hypot(40., mass) * math.hypot(9., mass)
                       + mass**2 - mll**2 / 2) / (40. * 9.)
            return dict(pt=9., phi=math.acos(cos_phi))

        # Tested-leg direction and dz, then overrides for each additional KF muon.
        cases = [
            ("tag only", False, 0., 0., 0., []),
            ("nearby loose OS", True, 0., 0., 0., [{}]),
            ("pT boundary", False, 0., 0., 0., [dict(pt=3.)]),
            ("eta boundary", False, 1.8, 0., 0., [dict(eta=2.4)]),
            ("negative eta outside acceptance", False, -1.8, 0., 0., [dict(eta=-2.5)]),
            ("same sign", False, 0., 0., 0., [dict(charge=1)]),
            ("fails loose ID", False, 0., 0., 0., [dict(looseId=0)]),
            ("cone boundary", False, 0., 0., 0., [dict(eta=1.)]),
            ("dz boundary", False, 0., 0., 0., [dict(dz=0.2)]),
            ("signed dz", False, 0., 0., 0.15, [dict(dz=-0.1)]),
            ("inside dz", True, 0., 0., -0.35, [dict(dz=-0.151)]),
            ("wrapped phi", True, 0., 3.13, 0., [dict(phi=-3.13)]),
            ("below mass threshold", True, 0., 0., 0., [at_mass(11.999)]),
            ("above mass threshold", False, 0., 0., 0., [at_mass(12.001)]),
            ("KF mass branch", False, 0., 0., 0., [dict(mass=8.)]),
            ("split mass and dz", False, 0., 0., 0., [dict(dz=1.), dict(mass=8.)]),
            ("later passing candidate", True, 0., 0., 0., [dict(dz=1.), {}]),
        ]

        muons = []
        for _, _, eta, phi, dz, companions in cases:
            # The last muon is the tag; its KF charge disagrees with the analysis
            # charge, so failing to exclude its original index produces a veto.
            tag = candidate | dict(pt=40., eta=eta, phi=phi, dz=dz)
            muons.append([candidate | changes for changes in companions] + [tag])

        def array(values):
            return "{" + ",".join(map(str, values)) + "}"

        df = ROOT.RDataFrame(len(cases)).Define("goodMuons_pt0", "40.")
        df = df.Define("goodMuons_charge0", "1")
        for index, field in ((2, "eta"), (3, "phi")):
            values = array(case[index] for case in cases)
            df = df.Define(f"goodMuons_{field}0", f"std::vector<double>{values}[rdfentry_]")
        for field in (*candidate, "goodMuons"):
            dtype = {"charge": "int", "looseId": "bool", "goodMuons": "int"}.get(field, "float")
            if field == "goodMuons":
                rows = [[0] * (len(event) - 1) + [1] for event in muons]
                name = field
            else:
                rows = [[mu[field] for mu in event] for event in muons]
                name = f"Muon_{field}"
            values = array(array(row) for row in rows)
            df = df.Define(name, f"std::vector<ROOT::RVec<{dtype}>>{values}[rdfentry_]")

        negative_tag = df.Redefine("goodMuons_charge0", "-1").Redefine("Muon_charge", "-Muon_charge")
        for charge, events in ((1, df), (-1, negative_tag)):
            for invert in (False, True):
                with self.subTest(charge=charge, invert=invert):
                    selected = apply_low_mass_dimuon_veto(events, invert=invert)
                    entries = selected.Take["ULong64_t"]("rdfentry_").GetValue()
                    self.assertEqual({cases[i][0] for i in entries},
                                     {name for name, fails, *_ in cases if fails == invert})


if __name__ == "__main__":
    unittest.main()
