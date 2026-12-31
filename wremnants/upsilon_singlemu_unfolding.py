"""Pre-FSR quantities and preselection DY moments for the single-muon analysis."""

from pathlib import Path

from wremnants.upsilon_reweighting import STATES


def book_truth(df, results, dataset, args):
    """Call before reco filters, on the same dataframe used for the sign-weight sum."""
    import ROOT
    import hist

    inc = Path(__file__).resolve().parent / "production/include"
    name = dataset.name
    if name in STATES:
        if not ROOT.gInterpreter.Declare(f'#include "{inc / "upsilon_unfolding.hpp"}"'):
            raise RuntimeError("Could not compile the Upsilon pre-FSR helper")
        df = df.Define(
            "singleMuDecay",
            "upsilon::truth(GenPart_pdgId,GenPart_genPartIdxMother,GenPart_pt,GenPart_eta,"
            "GenPart_phi,GenPart_mass,GenPart_status,ROOT::VecOps::RVec<int>{},"
            f"upsilon::Candidate{{}}, {STATES.index(name)+1})",
        )
        fields = dict(Pt="pt", AbsY="std::abs(singleMuDecay.y)", Mass="mass",
                      Cos="costheta", Phi="phi",
                      Valid="singleMuDecay.ndecays == 1 && singleMuDecay.angleStatus != 0")
    elif name.startswith(("Zmumu2to10", "Zmumu10to50")):
        from wremnants.vacuum_polarization import load_vacuum_polarization

        if not ROOT.gInterpreter.Declare(f'#include "{inc / "upsilonDYUnfolding.hpp"}"'):
            raise RuntimeError("Could not compile the DY pre-FSR helper")
        if args.pdfs or args.theoryCorr or not args.dyVacuumPolarization:
            raise ValueError("DY unfolding requires the production PDF, no central QCD correction and a VP table")
        if name.startswith("Zmumu10to50") and not args.largePtScales:
            raise ValueError("The 10–50 GeV DY sample requires --largePtScales")
        df = df.Define(
            "singleMuDecay",
            "upsilon::dyTruth(GenPart_pdgId,GenPart_status,GenPart_statusFlags,"
            "GenPart_genPartIdxMother,GenPart_pt,GenPart_eta,GenPart_phi,GenPart_mass,"
            "{0.,std::numeric_limits<double>::infinity()},{0.,0.55,1.25,2.4})",
        ).Define("singleMuDYVariations", "upsilon::withDYWeights({},1.f,LHEPdfWeight,LHEScaleWeight)")
        fields = dict(Pt="pt", AbsY="std::abs(singleMuDecay.y)", Mass="mass",
                      Cos="cs.costheta", Phi="cs.phi()", Valid="singleMuDecay.cell >= 0")
    else:
        return df

    for field, expr in fields.items():
        if field not in ("AbsY", "Valid"):
            expr = f"singleMuDecay.{expr}"
        df = df.Define("singleMuTruth"+field, expr)
    if name in STATES:
        return df

    fid = df.Filter("singleMuTruthValid")
    fid = fid.Define("singleMuLHEMass", "upsilon::dyLHEMass(LHEPart_pdgId,LHEPart_status,"
                     "LHEPart_pt,LHEPart_eta,LHEPart_phi,LHEPart_mass)")
    fid = fid.Define("singleMuTruthVP", load_vacuum_polarization(args.dyVacuumPolarization).rdf_helper(),
                     ["singleMuLHEMass"])
    w = "weight*singleMuTruthVP"
    if name.startswith("Zmumu10to50"):
        w += "*MEParamWeightAltSet3.at(0)"
    fid = fid.Define("singleMuMomentTensor", f"""
        const auto m = wrem::csAngularMoments(singleMuDecay.cs, {w});
        Eigen::TensorFixedSize<double,Eigen::Sizes<441>> out;
        for (int i=0; i<9; ++i) out(i) = m(i);
        for (int k=0; k<108; ++k)
            for (int i=0; i<4; ++i) out(9+4*k+i) = (double(singleMuDYVariations[k])-1.)*m(i);
        return out;
    """)
    results.append(fid.HistoBoost(
        "singleMuDYGenMoments",
        [hist.axis.Regular(600, 0, 300, name="pt", underflow=False, overflow=True),
         hist.axis.Variable([0., .55, 1.25, 2.4], name="absY", flow=False)],
        ["singleMuTruthPt", "singleMuTruthAbsY", "singleMuMomentTensor"],
        tensor_axes=[hist.axis.Integer(0, 441, name="moment", flow=False)], storage=hist.storage.Double(),
    ))
    return df
