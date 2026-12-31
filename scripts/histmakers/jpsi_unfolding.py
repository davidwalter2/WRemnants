"""Select inclusive prompt-trigger J/psi -> mu+ mu- candidates and retain response coordinates.

Run in the WRemnants ROOT container with PYTHONPATH pointing at the checkout.
One invocation processes a disjoint file shard and writes a compact Events TTree.
"""

import argparse
import hashlib
import json
from pathlib import Path

import ROOT
from wremnants.jpsi_samples import DEFAULT_BASE, SAMPLES, discover

BASE = Path(__file__).resolve().parents[2]


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("sample", choices=SAMPLES)
    parser.add_argument("outdir", type=Path)
    parser.add_argument("--base", type=Path, default=DEFAULT_BASE)
    parser.add_argument("--shards", type=int, default=1)
    parser.add_argument("--shard", type=int, default=0)
    parser.add_argument("--threads", type=int, default=1)
    parser.add_argument(
        "--max-dxybs",
        type=float,
        default=0.05,
        help="Maximum |Muon_dxybs| in cm on both muons (default 0.05, matching mw)",
    )
    parser.add_argument(
        "--muon-prefiring-map",
        action="store_true",
        help="Apply the mW post-VFP muon prefiring map to both selected ALCARECO tracks",
    )
    args = parser.parse_args()
    if args.muon_prefiring_map and args.sample == "data":
        parser.error("Prefiring weights require MC")

    files = discover(args.sample, args.base)
    if not 0 <= args.shard < args.shards <= len(files) or args.threads < 1:
        parser.error("require 0 <= shard < shards <= file count and threads >= 1")
    files = files[args.shard :: args.shards]

    args.outdir.mkdir(parents=True, exist_ok=True)
    path = args.outdir / f"{args.sample}_{args.shard:03d}of{args.shards:03d}.root"
    tmp = path.with_suffix(".part.root")

    ROOT.EnableImplicitMT(args.threads)
    ROOT.gInterpreter.AddIncludePath(str(BASE / "wremnants/production/include"))
    if not ROOT.gInterpreter.Declare('#include "jpsi_unfolding.hpp"'):
        raise RuntimeError("could not load J/psi helpers")

    df = ROOT.RDataFrame("Events", files)
    ninput = df.Count()
    data = args.sample == "data"

    if data:
        golden = json.loads(
            (
                BASE
                / "wremnants-data/data/Cert_271036-284044_13TeV_Legacy2016_Collisions16_JSON.txt"
            ).read_text()
        )
        ranges = ",".join(
            "{%s,{%s}}" % (r, ",".join("{%d,%d}" % tuple(v) for v in spans))
            for r, spans in golden.items()
        )
        if not ROOT.gInterpreter.Declare(
            """
            #include <map>
            const std::map<unsigned,std::vector<std::pair<unsigned,unsigned>>> jpsiLumis = {
            """
            + ranges
            + """};
            bool certifiedJpsi(unsigned run, unsigned ls) {
                auto it=jpsiLumis.find(run);
                if (it==jpsiLumis.end()) return false;
                for(auto [lo,hi]: it->second) if(ls>=lo && ls<=hi) return true;
                return false;
            }"""
        ):
            raise RuntimeError("could not load certified lumis")
        df = df.Filter("certifiedJpsi(run,luminosityBlock)")

    # Fast prefilter before building 4-vectors (keeps only HLT_Dimuon20_Jpsi candidates).
    df = df.Filter("HLT_Dimuon20_Jpsi && nMuon == 2")

    select_expr = (
        f"jpsi::select(Muon_pt, Muon_eta, Muon_phi, Muon_charge, "
        f"Muon_dxybs, Muon_highPurity, HLT_Dimuon20_Jpsi, {args.max_dxybs:.6g}, true)"
    )
    df = df.Define("cand", select_expr).Filter("cand.cat > 0")

    gen_expr = (
        "jpsi::Truth{}"
        if data
        else (
            "jpsi::truth(GenPart_pdgId, GenPart_genPartIdxMother, GenPart_pt, GenPart_eta,"
            " GenPart_phi, GenPart_mass, GenPart_status, Muon_genPartIdx, cand)"
        )
    )
    df = df.Define("truth", gen_expr).Define("weight", "1." if data else "double(genWeight)")

    columns = ["run", "luminosityBlock", "event", "weight"]
    variation_names = []
    prefiring_info = {}
    if args.muon_prefiring_map:
        from wremnants.upsilon_prefiring import MAP_PATH, define_muon_map_weights

        df = df.Define(
            "jpsiPrefiringLegs",
            "ROOT::VecOps::RVec<bool>(Muon_pt.size(), cand.cat != 0)",
        )
        df, variation_names = define_muon_map_weights(
            df, ["Muon_eta", "Muon_pt", "Muon_phi", "Muon_charge", "jpsiPrefiringLegs"]
        )
        df = df.Alias("prefireNom", "mappedMuonNom").Alias(
            "systWeights", "mappedMuonWeights"
        )
        columns += ["prefireNom", "systWeights"]
        prefiring_info["signal_muon_prefiring"] = dict(
            era="2016PostVFP",
            sha256=hashlib.sha256(MAP_PATH.read_bytes()).hexdigest(),
            input_muons="both selected ALCARECO tracks",
            map=MAP_PATH.name,
        )

    for name in ("cat", "pt", "y", "mass", "costheta", "phi", "maxAbsDxybs"):
        df = df.Define(name, f"cand.{name}")
        columns.append(name)

    if not data:
        for field in ("ndecays", "angleStatus", "matched", "pt", "y", "costheta", "phi"):
            name = field if field in ("matched", "ndecays", "angleStatus") else "gen" + field
            df = df.Define(name, f"truth.{field}")
            columns.append(name)

    saved = df.Count()
    df.Snapshot("Events", str(tmp), columns)
    with ROOT.TFile.Open(str(tmp), "UPDATE") as out:
        meta = dict(
            files=files,
            muon_collection="Muon_pt/eta/phi/charge",
            trigger="HLT_Dimuon20_Jpsi",
            require_high_purity=True,
            max_abs_dxybs_cm=args.max_dxybs,
            minimum_reco_pt_GeV=20.0,
            mass_window_GeV=[2.9, 3.3],
            max_abs_y=2.4,
            input_entries=int(ninput.GetValue()),
            rows=int(saved.GetValue()),
            syst_weight_names=variation_names,
            **prefiring_info,
        )
        out.WriteObject(ROOT.TObjString(json.dumps(meta)), "metadata")
    tmp.replace(path)
    print(path, meta["input_entries"], meta["rows"], flush=True)


if __name__ == "__main__":
    main()
