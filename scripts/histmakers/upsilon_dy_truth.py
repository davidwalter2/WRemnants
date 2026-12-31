"""Pre-FSR DY moments before selection and a truth friend for each frozen Υ DY reco skim."""

import argparse
import json
from pathlib import Path

import h5py
import numpy as np
import ROOT
import uproot

from upsilon_dy import KEY, REPO, select_dy_candidates
from wremnants.vacuum_polarization import load_vacuum_polarization


def scan(args):
    ROOT.gInterpreter.ProcessLine(".O2")
    ROOT.EnableImplicitMT(args.threads)
    with uproot.open(args.source / args.name) as compact:
        meta = json.loads(str(compact["metadata"]))
    df = ROOT.RDataFrame("Events", meta["files"])
    ROOT.gInterpreter.AddIncludePath(str(REPO / "wremnants/production/include"))
    if not ROOT.gInterpreter.Declare('#include "upsilonDYUnfolding.hpp"'):
        raise RuntimeError("Unable to compile pre-FSR DY helper")
    vp = load_vacuum_polarization()
    base = args.outdir / args.name.removesuffix(".root")
    with h5py.File(args.baseline) as f:
        pt = f["gen_pt_edges"][:]
        y = f["gen_absy_edges"][:]

    def cpp_vector(edges):
        return (
            "{"
            + ",".join(str(v) if np.isfinite(v) else "INFINITY" for v in edges)
            + "}"
        )

    definitions = f"namespace upsilon {{ const std::vector<double> dyPtEdges{cpp_vector(pt)}, dyYEdges{cpp_vector(y)}; }}"
    if not ROOT.gInterpreter.Declare(definitions):
        raise RuntimeError("Unable to compile generator bin edges")
    count = df.Count()
    df = df.Define("dySign", "std::copysign(1.,genWeight)")
    den = df.Sum("dySign")
    df = df.Define(
        "dyTruthFields",
        "upsilon::dyTruth(GenPart_pdgId, GenPart_status, GenPart_statusFlags, GenPart_genPartIdxMother,"
        "GenPart_pt,GenPart_eta,GenPart_phi,GenPart_mass,upsilon::dyPtEdges,upsilon::dyYEdges)",
    )
    failed = df.Filter("dyTruthFields.minus<0").Count()
    selected = select_dy_candidates(df, meta.get("barrel_only_absy"),
                                    require_high_purity=meta.get("require_high_purity", False))
    selected = selected.Define(
        "truthMatched",
        "upsilon::dyMatched(Muon_genPartIdx[cand.minus],dyTruthFields.minus,GenPart_pdgId,GenPart_genPartIdxMother)"
        " && upsilon::dyMatched(Muon_genPartIdx[cand.plus],dyTruthFields.plus,GenPart_pdgId,GenPart_genPartIdxMother)",
    )
    for k, expr in {
        "recoMass": "cand.mass",
        "truthMass": "dyTruthFields.mass",
        "truthY": "dyTruthFields.y",
        "truthPt": "dyTruthFields.pt",
        "truthCell": "dyTruthFields.cell",
        "truthCos": "dyTruthFields.cs.costheta",
        "truthPhi": "dyTruthFields.cs.phi()",
    }.items():
        selected = selected.Define(k, expr)
    opt = ROOT.RDF.RSnapshotOptions()
    opt.fLazy = True
    reco = selected.Snapshot(
        "Events",
        str(base) + ".part.root",
        [
            *KEY,
            "recoMass",
            "truthMass",
            "truthPt",
            "truthY",
            "truthCos",
            "truthPhi",
            "truthMatched",
            "truthCell",
        ],
        opt,
    )
    fid = df.Filter("dyTruthFields.cell>=0").Define(
        "lheMass",
        "upsilon::dyLHEMass(LHEPart_pdgId,LHEPart_status,LHEPart_pt,LHEPart_eta,LHEPart_phi,LHEPart_mass)",
    )
    fid = fid.Define("vpTruth", vp.rdf_helper(), ["lheMass"])
    w = "dySign*vpTruth"
    if meta["sample"] == "dy10to50":
        w += "*MEParamWeightAltSet3.at(0)"
    fid = fid.Define("truthWeight", w).Define(
        "dyVariations", "upsilon::withDYWeights({},1.f,LHEPdfWeight,LHEScaleWeight)"
    )
    if not ROOT.gInterpreter.Declare(
        f"namespace upsilon {{ DYMoments accum({ROOT.GetThreadPoolSize()},{(len(pt)-1)*(len(y)-1)}); }}"
    ):
        raise RuntimeError("Unable to allocate moment accumulator")
    counter = (
        fid.Define(
            "accumulated",
            "upsilon::accum.fill(rdfslot_, dyTruthFields,truthWeight,dyVariations); return true;",
        )
        .Filter("accumulated")
        .Count()
    )
    counter.GetValue()
    ROOT.upsilon.accum.save(str(base) + ".part")
    reco.GetValue()
    if count.GetValue() != meta["input_entries"] or den.GetValue() != meta["sign_sum"]:
        raise ValueError(
            "Generator file inventory or signs differ from input DY production"
        )
    with uproot.open(str(base) + ".part.root") as f:
        if f["Events"].num_entries != meta["rows"]:
            raise ValueError("Reco event count differs from input DY production")
    for ext in ("ang", "mom", "root"):
        Path(str(base) + ".part." + ext).replace(str(base) + "." + ext)
    stat = dict(
        input_entries=int(count.GetValue()),
        sign_sum=float(den.GetValue()),
        missing_truth=int(failed.GetValue()),
        selected_rows=meta["rows"],
        vp_sha256=vp.sha256,
    )
    base.with_suffix(".json").write_text(json.dumps(stat) + "\n")
    print(base, stat, flush=True)


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("name")
    p.add_argument("--source", type=Path, default=Path(".upsilon_barrel/prefire_bkg"))
    p.add_argument(
        "--baseline",
        type=Path,
        default=Path(".upsilon_barrel/prefire_lumi/barrel_response.hdf5"),
    )
    p.add_argument(
        "--outdir", type=Path, default=Path(".upsilon_barrel/dy_unfolded/truth")
    )
    p.add_argument("--threads", type=int, default=1)
    args = p.parse_args()
    args.outdir.mkdir(exist_ok=True, parents=True)
    scan(args)
