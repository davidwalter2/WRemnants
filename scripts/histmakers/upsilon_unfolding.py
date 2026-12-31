"""Select Arne's two exclusive Upsilon channels and retain event-level response coordinates.

Run in the WRemnants ROOT container with PYTHONPATH pointing at the checkout.
One invocation processes a disjoint file shard. Use the joint histogram script
on its compact Events trees to change the binning without rescanning NanoAOD.
"""

import argparse
import hashlib
import json
from pathlib import Path

import ROOT
from wremnants.upsilon_samples import discover, SAMPLES, DEFAULT_BASE
from wremnants.upsilon_systematics import PREFIRE_BRANCHES, define_event_weights

BASE = Path(__file__).resolve().parents[2]


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("sample", choices=SAMPLES)
    parser.add_argument("outdir", type=Path)
    parser.add_argument("--base", type=Path, default=DEFAULT_BASE)
    parser.add_argument("--shards", type=int, default=1)
    parser.add_argument("--shard", type=int, default=0)
    parser.add_argument("--threads", type=int, default=1)
    parser.add_argument("--store-track-response", action="store_true",
                        help="Save the selected Kalman leg momenta and matched post-FSR muon pT for calibration studies")
    prefiring = parser.add_mutually_exclusive_group()
    prefiring.add_argument("--native-prefiring", action="store_true",
                        help="Read the native muon and ECAL survival weights for signal response. "
                             "Requires complete L1PreFiringWeight columns in the input.")
    prefiring.add_argument("--muon-prefiring-map", action="store_true",
                           help="Apply the mW post-VFP muon map to both selected ALCARECO tracks")
    parser.add_argument("--barrel-only-absy", type=float, metavar="MAX",
                        help="Keep selected barrel candidates with |Y_reco| < MAX")
    parser.add_argument("--mass-sidebands-of", type=Path, metavar="SKIMDIR",
                        help="Supplement an existing signal skim with the same selected pairs "
                             "outside its original mass window for detector migrations")
    args = parser.parse_args()
    if (args.native_prefiring or args.muon_prefiring_map) and args.sample == "data":
        parser.error("Prefiring weights require MC")
    if args.barrel_only_absy is not None and not 0 < args.barrel_only_absy <= 1.4:
        parser.error("Barrel rapidity bound must be in (0,1.4]")
    files = discover(args.sample, args.base)
    if not 0 <= args.shard < args.shards <= len(files) or args.threads < 1:
        parser.error("require 0 <= shard < shards <= file count and threads >= 1")
    files = files[args.shard :: args.shards]
    if args.native_prefiring:
        for filename in files:
            with ROOT.TFile.Open(filename) as fin:
                tree = fin.Get("Events")
                missing = [b for b in PREFIRE_BRANCHES if not tree or not tree.GetBranch(b)]
                if missing:
                    raise ValueError(f"Native signal prefiring unavailable in {filename}: {missing}")
    args.outdir.mkdir(parents=True, exist_ok=True)
    path = args.outdir / f"{args.sample}_{args.shard:03d}of{args.shards:03d}.root"
    require_high_purity = True
    if args.mass_sidebands_of is not None:
        original = args.mass_sidebands_of / path.name
        if args.sample == "data" or original.resolve() == path.resolve():
            parser.error("The signal mass-sideband supplement requires a separate output directory")
        with ROOT.TFile.Open(str(original)) as root:
            source = json.loads(root.Get("metadata").GetString().Data())
        if (files != source["files"] or args.barrel_only_absy != source["barrel_only_absy"]
                or args.muon_prefiring_map != bool(source.get("signal_muon_prefiring"))
                or args.native_prefiring != source.get("native_prefiring", False)
                or "mass_sidebands_of" in source):
            parser.error("Sideband inputs, categories and weights must match the original signal skim")
        require_high_purity = source.get("require_high_purity", False)
    tmp = path.with_suffix(".part.root")
    ROOT.EnableImplicitMT(args.threads)
    ROOT.gInterpreter.AddIncludePath(str(BASE / "wremnants/production/include"))
    if not ROOT.gInterpreter.Declare('#include "upsilon_unfolding.hpp"'):
        raise RuntimeError("could not load Upsilon helpers")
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
            const std::map<unsigned,std::vector<std::pair<unsigned,unsigned>>> upsilonLumis = {
            """
            + ranges
            + """};
            bool certifiedUpsilon(unsigned run, unsigned ls) {
                auto it=upsilonLumis.find(run);
                if (it==upsilonLumis.end()) return false;
                for(auto [lo,hi]: it->second) if(ls>=lo && ls<=hi) return true;
                return false;
            }"""
        ):
            raise RuntimeError("could not load certified lumis")
        df = df.Filter("certifiedUpsilon(run,luminosityBlock)")
    reco = "Muon_pt, Muon_eta, Muon_phi, Muon_charge"
    select = (f"upsilon::select({reco}, HLT_Dimuon8_Upsilon_Barrel, HLT_Dimuon13_Upsilon, "
              f"{args.barrel_only_absy or 1.25}, {'true' if args.mass_sidebands_of is None else 'false'})")
    # In the ordinary signal skim a pair failing quality may still enter the truth denominator.
    if require_high_purity:
        select = f"All(Muon_highPurity) ? {select} : upsilon::Candidate{{}}"
    df = df.Define("cand", select)
    if args.mass_sidebands_of is not None:
        df = df.Filter("cand.cat && !(cand.mass > 8.8 && cand.mass < 10.8)")
    if args.barrel_only_absy is not None:
        df = df.Filter("cand.cat == 1")
    gen = (
        "upsilon::Truth{}"
        if data
        else (
            "upsilon::truth(GenPart_pdgId, GenPart_genPartIdxMother, GenPart_pt, GenPart_eta,"
            " GenPart_phi, GenPart_mass, GenPart_status, Muon_genPartIdx, cand)"
        )
    )
    df = df.Define("truth", gen).Define("weight", "1." if data else "double(genWeight)")
    df = df.Filter("cand.cat || truth.ndecays")
    columns = ["run", "luminosityBlock", "event", "weight"]
    if args.store_track_response:
        for charge, index in (("Plus", "plus"), ("Minus", "minus")):
            for suffix, branch in (("Pt", "pt"), ("Eta", "eta"), ("Phi", "phi")):
                field = f"reco{charge}{suffix}"
                df = df.Define(field, f"cand.cat ? Muon_{branch}[cand.{index}] : float(NAN)")
                columns.append(field)
            if not data:
                field = f"gen{charge}Pt"
                df = df.Define(field, f"truth.matched ? GenPart_pt[Muon_genPartIdx[cand.{index}]] : float(NAN)")
                columns.append(field)
    variation_names = []
    prefiring_info = {}
    if args.native_prefiring:
        df, variation_names = define_event_weights(df, args.sample)
        columns += ["prefireNom", "systWeights"]
    elif args.muon_prefiring_map:
        from wremnants.upsilon_prefiring import MAP_PATH, define_muon_map_weights
        # The v15 track collection has no loose ID. Both legs of the selected
        # ALCARECO candidate are counted. Truth-only rows get a unit survival.
        df = df.Define("upsilonPrefiringLegs", "ROOT::VecOps::RVec<bool>(Muon_pt.size(),cand.cat != 0)")
        df, variation_names = define_muon_map_weights(
            df, ["Muon_eta", "Muon_pt", "Muon_phi", "Muon_charge", "upsilonPrefiringLegs"])
        df = df.Alias("prefireNom", "mappedMuonNom").Alias("systWeights", "mappedMuonWeights")
        columns += ["prefireNom", "systWeights"]
        prefiring_info["signal_muon_prefiring"] = dict(
            era="2016PostVFP", sha256=hashlib.sha256(MAP_PATH.read_bytes()).hexdigest(),
            input_muons="both selected ALCARECO tracks, assumed loose", map=MAP_PATH.name)
    for name in ("cat", "pt", "y", "mass", "costheta", "phi"):
        df = df.Define(name, f"cand.{name}")
        columns.append(name)
    for field in (
        "state",
        "ndecays",
        "angleStatus",
        "matched",
        "pt",
        "y",
        "costheta",
        "phi",
    ):
        name = (
            field
            if field in ("state", "matched", "ndecays", "angleStatus")
            else "gen" + field
        )
        df = df.Define(name, f"truth.{field}")
        columns.append(name)
    saved = df.Count()
    df.Snapshot("Events", str(tmp), columns)
    with ROOT.TFile.Open(str(tmp), "UPDATE") as out:
        meta = dict(
            files=files,
            muon_collection="Muon_pt/eta/phi/charge",
            require_high_purity=require_high_purity,
            **({"mass_sidebands_of": str(original.resolve())} if args.mass_sidebands_of is not None else {}),
            minimum_reco_pt_GeV=13,
            barrel_only_absy=args.barrel_only_absy,
            input_entries=int(ninput.GetValue()),
            rows=int(saved.GetValue()),
            syst_weight_names=variation_names,
            native_prefiring=args.native_prefiring,
            **prefiring_info,
        )
        out.WriteObject(ROOT.TObjString(json.dumps(meta)), "metadata")
    tmp.replace(path)
    print(path, meta["input_entries"], meta["rows"], flush=True)


if __name__ == "__main__":
    main()
