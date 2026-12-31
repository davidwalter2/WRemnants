"""Extract slim NanoV9 Z muon records with nominal pixel leg assignment.

Run in the v72 WRemnants environment after sourcing setup.sh. SOURCE is the
NanoV9MCPostVFP PDFExt DY directory. Four extraction threads share the
calibration helpers. Files 4–35 calibrate the Z posterior and files 36–67
provide the first test; extend to file 99 for the independent score check.
"""
import argparse
from pathlib import Path
from tempfile import TemporaryDirectory
from types import SimpleNamespace

import awkward as ak
import numpy as np
import ROOT
import uproot

from muon_flow_resolution_inputs import muon_graph
from wremnants.production import muon_calibration as cal, muon_selections as sel


def extract(source, dest, cvh, smear):
    with uproot.open(source) as f:
        uid, nentries = str(f.file.uuid), f["Events"].num_entries
    output = dest / (source.stem + "_" + uid + ".npz")
    if output.exists():
        return
    df, matched = muon_graph(source, cvh, smear)
    df = df.Define("pixEntry","rdfentry_").Define("pixHLT",sel.hlt_string()).Define("isEvenEvent","event % 2 == 0")
    df = df.Define("pixTriggers","wrem::goodMuonTriggerCandidate<wrem::Era::Era_2016PostVFP>(TrigObj_id,TrigObj_filterBits)")
    df = df.Define("pixMatched","wrem::hasTriggerMatch(Muon_correctedEta,Muon_correctedPhi,TrigObj_eta[pixTriggers],TrigObj_phi[pixTriggers])")
    df = sel.select_veto_muons(df,nMuons=-1)
    df = sel.select_good_muons(df,26.,60.,"Zmumu",nMuons=-1,use_isolation=True,isoBranch="Muon_pfRelIso04_all")
    selected = dict(pt="Muon_correctedPt",eta="Muon_correctedEta",phi="Muon_correctedPhi",
                    charge="Muon_correctedCharge",n_pixel_hits="Muon_cvhidealNValidPixelHits",
                    hlt_matched="pixMatched",good="goodMuons",loose="flowLoose")
    for k, v in selected.items():
        df=df.Define("pix_"+k,f"{v}[{matched}]")
    for k in ("pt","eta","phi","charge"):
        df=df.Define("pix_gen_"+k,f"{matched}_gen{k.capitalize()}")
    df=df.Define("pix_index",f"ROOT::VecOps::Nonzero({matched})")
    columns=["pixEntry","event","pixHLT","genWeight","pix_index"]+["pix_"+k for k in selected]+["pix_gen_"+k for k in ("pt","eta","phi","charge")]
    # Require the standard quality, HLT, opposite-charge, mass and charge-assigned trigger-object match.
    z=df.Filter("Sum(vetoMuons)==2 && Sum(goodMuons)==2 && pixHLT")
    z=sel.define_trigger_muons(z)
    z=sel.select_z_candidate(z,60.,120.)
    ds=SimpleNamespace(name="Zmumu_2016PostVFP",is_data=False)
    z=sel.select_standalone_muons(z,ds,muons="trigMuons")
    z=sel.select_standalone_muons(z,ds,muons="nonTrigMuons")
    z=z.Filter("Sum(trigMuons && pixMatched) > 0")
    z=z.Define("tag","int(ROOT::VecOps::ArgMax(trigMuons))").Define("probe","int(ROOT::VecOps::ArgMax(nonTrigMuons))")
    with TemporaryDirectory(dir=dest) as tmp:
        tmp=Path(tmp)
        opts=ROOT.RDF.RSnapshotOptions()
        opts.fOutputFormat=ROOT.RDF.ESnapshotOutputFormat.kTTree
        opts.fLazy=True
        selected_pairs=z.Snapshot("Pairs",str(tmp/"pairs.root"),["pixEntry","tag","probe"],opts)
        snap=df.Snapshot("Muons",str(tmp/"muons.root"),columns,opts)
        ROOT.RDF.RunGraphs([snap,selected_pairs])
        with uproot.open(tmp/"muons.root") as f:
            mu=f["Muons"].arrays(library="ak")
        with uproot.open(tmp/"pairs.root") as f:
            zz=f["Pairs"].arrays(library="np")
        mu=mu[np.argsort(ak.to_numpy(mu.pixEntry))]
        np.testing.assert_array_equal(ak.to_numpy(mu.pixEntry),np.arange(nentries))
        counts=ak.to_numpy(ak.num(mu.pix_index))
        data={k.removeprefix("pix_"):ak.to_numpy(ak.flatten(mu[k])) for k in columns if k.startswith("pix_")}
        for k, v in (("event","event"),("entry","pixEntry"),("hlt","pixHLT"),("gen_weight","genWeight")):
            data[k]=np.repeat(ak.to_numpy(mu[v]),counts)
        # Encode selected sample only when both legs have a flow-compatible generator match.
        tag=np.full(nentries,-1); probe=tag.copy()
        tag[zz["pixEntry"]]=zz["tag"]; probe[zz["pixEntry"]]=zz["probe"]
        t=tag[data["entry"]] == data["index"]; p=probe[data["entry"]] == data["index"]
        pair=np.flatnonzero(np.bincount(data["entry"][t|p].astype(int),minlength=nentries)==2)
        data["in_pair"]=np.isin(data["entry"],pair)&(t|p)
        data["trig_cat"]=data["charge"]==np.where(data["event"]%2==0,-1,1)
        assert np.array_equal(data["trig_cat"][data["in_pair"]],t[data["in_pair"]])
        assert np.all(data["hlt_matched"][data["in_pair"] & t])
        np.savez(tmp/"slim.npz",**data, source_uuid=uid,source_entries=nentries,source_path=str(source),
                 reco_pairs=len(zz["tag"]))
        (tmp/"slim.npz").replace(output)
    print(source.name,len(data["pt"]),len(pair),flush=True)


def main():
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument("source",type=Path,help="NanoV9 directory with the numbered DY PDFExt Z files")
    p.add_argument("output",type=Path)
    p.add_argument("--first",type=int,default=4); p.add_argument("--last",type=int,default=67)
    args=p.parse_args(); args.output.mkdir(parents=True,exist_ok=True)
    ROOT.EnableImplicitMT(4)
    cvh,_,_=cal.make_muon_calibration_helpers(SimpleNamespace(muonCorrMC="idealMC_lbltruth"))
    smear,_=cal.make_muon_smearing_helpers(scale_var_method="smearingWeightsSplines")
    for i in range(args.first,args.last+1):
        extract(args.source/f"NanoV9MCPostVFP_{i}.root",args.output,cvh,smear)

if __name__=="__main__":
    main()
