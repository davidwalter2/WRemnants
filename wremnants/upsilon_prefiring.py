"""2016 post-VFP mW muon L1 prefiring weights for dimuon event skims."""

from pathlib import Path

MAP_PATH = (Path(__file__).resolve().parents[1] / "wremnants-data/data/muonSF"
            / "L1MuonPrefiringParametriations_histograms.root")


def muon_map_weight_names(nregions=12):
    return [f"muonL1PrefireStatEtaPhiRegion{region}{side}"
            for region in range(nregions) for side in ("Down", "Up")] + [
                "muonL1PrefireSystDown", "muonL1PrefireSystUp"]


def define_muon_map_weights(df, columns, prefix="mappedMuon"):
    """Define the survival weight and vector of absolute varied survival weights.

    The input columns are the muons' Kalman eta, pT, phi, charge and loose-ID
    mask. The statistical tensor has an independent coordinate in each map
    region, including the dedicated 2016 hotspot. The last two columns are
    the coherent plateau systematic, in the direction used by the mW fit.
    """
    import ROOT
    ROOT.gInterpreter.AddIncludePath(str(Path(__file__).parent / "production/include"))
    from wremnants.production.muon_prefiring import make_muon_prefiring_helpers

    nominal, stat, syst = make_muon_prefiring_helpers(str(MAP_PATH), era="2016PostVFP")
    nregions = int(stat.NVar)
    names = muon_map_weight_names(nregions)
    if names != muon_map_weight_names():
        raise ValueError(f"Unexpected number of post-VFP muon prefiring regions: {nregions}")
    weight = prefix + "Nom"
    # The mW helper returns absolute varied event weights when called with
    # the central weight (which includes the nominal muon survival factor).
    df = df.Define(weight, nominal, list(columns))
    df = df.Define(prefix + "Stat", stat, [*columns, weight])
    df = df.Define(prefix + "Syst", syst, [*columns, weight])
    # Tensor indices have a known order; Eigen's storage layout need not agree.
    df = df.Define(prefix + "Weights", f"""
        ROOT::VecOps::RVec<double> out({len(names)});
        for (int region=0; region<{nregions}; ++region)
            for (int side=0; side<2; ++side)
                out[2*region+side] = {prefix}Stat(region,side);
        for (int side=0; side<2; ++side)
            out[2*{nregions}+side] = {prefix}Syst(side);
        return out;
    """)
    return df, names
