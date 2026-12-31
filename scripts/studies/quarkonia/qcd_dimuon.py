"""Split selected QCD events by dimuon source without changing the MC denominator."""

import hist

from wremnants.production.generator_level_definitions import onia_3S1_pdgIds


def book_sources(df, results, axes, cols):
    # A photon alone is not an overlap. Demand opposite-sign daughters of
    # the same particle, irrespective of promptness. Inspect the first muon
    # copies at the vertex so that later muon radiation cannot hide the pair.
    parents = [*onia_3S1_pdgIds, 22, 23]
    matches = " || ".join(f"id == {p}" for p in parents)
    df = df.Define(
        "qcdDimuonParent",
        f"""
        const auto &pdg = GenPart_pdgId;
        const auto &mother = GenPart_genPartIdxMother;
        for (size_t i = 0; i < pdg.size(); ++i) {{
            if (pdg[i] != 13) continue;
            const int m = mother[i];
            if (m < 0 || size_t(m) >= pdg.size()) continue;
            const int id = std::abs(pdg[m]);
            if (!({matches})) continue;
            for (size_t j = 0; j < pdg.size(); ++j)
                if (pdg[j] == -13 && mother[j] == m) return id;
        }}
        return 0;
        """,
    )
    source = hist.axis.IntCategory([0, *parents], name="dimuonParent", overflow=False)
    results.append(
        df.HistoBoost(
            "lowMassDimuonMllBySource",
            [*axes, source],
            [*cols, "qcdDimuonParent", "nominal_weight"],
        )
    )
