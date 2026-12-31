"""Record actual competing veto decisions on a one-tag W selection."""
import os
import sys
from pathlib import Path
import run_companion_scan as scan

snapshots = []
study = Path(__file__).resolve().parent


def book(df, dataset, axes, cols, args):
    import ROOT
    import hist
    if not ROOT.gInterpreter.Declare(f'#include "{study}/w_companion_origin.hpp"'):
        raise RuntimeError("wcomp failed to compile")
    df, results, weights = scan.nominal_and_regions(df,dataset,axes,cols,args)
    df = df.Filter("companion_region==2").Define("tagIndex","int(ROOT::VecOps::ArgMax(goodMuons))")
    df = df.Define("standard","Sum(vetoMuons)>1").Define("lowMass",
        "wrem::hasLowMassDimuon(goodMuons_pt0,goodMuons_eta0,goodMuons_phi0,goodMuons_charge0,"
        "tagIndex,Muon_pt,Muon_eta,Muon_phi,Muon_mass,Muon_charge,Muon_looseId,Muon_dz)")
    df = df.Define("decisions","int(standard)+2*int(lowMass)")
    df = df.Define("pileupBin","std::clamp(int(Pileup_nTrueInt/5),0,11)")
    df = df.Define("tagCount","int(Sum(tagPool))")
    df = df.Define("multipleTags","tagCount>1")
    for suffix, w in (("",weights),("_raw",[])):
        results.append(df.HistoBoost("decisions"+suffix,
            [hist.axis.Integer(0,4,name="mask",flow=False),hist.axis.Integer(0,12,name="pu",flow=False),
             hist.axis.Boolean(name="multi")],["decisions","pileupBin","multipleTags",*w],storage=hist.storage.Weight()))
    df = df.Filter("Muon_pt.size()>1").Define("pairsW",
        "wcomp::pairs(tagIndex,goodMuons_pt0,goodMuons_eta0,goodMuons_phi0,goodMuons_charge0,"
        "vetoMuons,Muon_pt,Muon_eta,Muon_phi,Muon_mass,Muon_charge,Muon_looseId,Muon_dz,Muon_dzErr,"
        "Muon_dxybs,Muon_vtxAgnPfRelIso04_all,Muon_genPartIdx,Muon_genPartFlav,GenPart_pdgId,"
        "GenPart_genPartIdxMother,GenPart_statusFlags,GenPart_status)")
    df = df.Filter("pairsW.pt.size()>0 || decisions!=0").Define("checkMask","pairsW.mask")
    cols = ["nominal_weight","pileupBin","Pileup_nTrueInt","decisions","checkMask","tagCount",
            "goodMuons_pt0","goodMuons_eta0","goodMuons_charge0","transverseMass"]
    for var in "pt eta iso dz dxy dzsig dr mass os veto low origin flav mother flags sibling".split():
        df=df.Define("c_"+var,"pairsW."+var)
        cols.append("c_"+var)
    opts=ROOT.RDF.RSnapshotOptions()
    opts.fLazy=True
    path=Path(os.environ["WCOMP_OUT"])/(dataset.name+".root")
    snapshots.append(df.Snapshot("Events",str(path),cols,opts))
    return results


def main():
    maker=Path(os.environ["WREM_BASE"])/"scripts/histmakers/mw_with_mu_eta_pt.py"
    src=maker.read_text()
    # Keep the nominal CVH weight on the selected tag, without simulating
    # disappearance of one of two real veto muons in the pre-veto denominator.
    replacements = [
      ('cvhVetoLeak = args.cvhBadModules == "sf" and not dataset.is_data','cvhVetoLeak = False'),
      ('nMuons=-1 if args.makeInsituEffMC or cvhVetoLeak else 1,','nMuons=-1,'),
      ('template_maxpt,\n        nMuons=1,','template_maxpt,\n        nMuons=-1,'),
      ('    df = muon_calibration.define_corrected_reco_muon_kinematics(df)', '''
    df = df.Define("tagTrigObjs",f"wrem::goodMuonTriggerCandidate<wrem::Era::Era_{era}>(TrigObj_id,TrigObj_filterBits)")
    df = df.Define("tagPool", f"goodMuons && {isoBranch}<0.15 && wrem::hasTriggerMatch(Muon_correctedEta,Muon_correctedPhi,TrigObj_eta[tagTrigObjs],TrigObj_phi[tagTrigObjs])")
    df = df.Filter("Sum(tagPool)>0").Redefine("goodMuons","wrem::nth_by_pt(tagPool,Muon_correctedPt,0)")
    df = muon_calibration.define_corrected_reco_muon_kinematics(df)'''),
      (scan.NOMINAL_BOOKING, '    return book(df,dataset,axes,cols,args), weightsum\n'+scan.NOMINAL_BOOKING)]
    for old,new in replacements:
        if src.count(old)!=1:
            raise RuntimeError(f"Expected a unique occurrence of {old}")
        src=src.replace(old,new)
    sys.argv=[str(maker),*sys.argv[1:],"--noLowMassDimuonVeto","--noVetoSF"]
    exec(compile(src,str(maker),"exec"),{"__file__":str(maker),"__name__":"__main__","book":book})


if __name__=="__main__":
    main()
