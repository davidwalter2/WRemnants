#!/usr/bin/env python3
"""Unit-weight single-muon QCD selection for the mW ABCD closure study."""
import argparse
import hashlib
import json
from pathlib import Path
import shlex
import subprocess
import sys
import time

import numpy as np
import ROOT
import narf
from wremnants.production import generator_level_definitions as gen
from wremnants.production import muon_calibration as calib
from wremnants.production import muon_selections as sel
from wremnants.production import recoil_tools
from wremnants.production.datasets.dataset_tools import getDatasets
from wremnants.utilities import common

SAMPLE = "QCDmuEnrichPt15_2016PostVFP"
PROMPT = ["Wplusmunu_2016PostVFP", "Wminusmunu_2016PostVFP"]

# Selected leg only. Store the parent and first open-heavy hadrons on
# that leg, independently of the event-level dimuon removal below.
ORIGIN_CODE = r"""
const auto &id=GenPart_pdgId;
const auto &mom=GenPart_genPartIdxMother;
const int n=int(id.size());
auto stableMu=[&](int i){
    return 0<=i && i<n && abs(id[i])==13 && GenPart_status[i]==1;
};
auto dist=[&](int i){
    return wrem::deltaR2(goodMuons_eta0,goodMuons_phi0,GenPart_eta[i],GenPart_phi[i]);
};
// Exclude quarks, diquarks, hidden flavour and nuclei.
auto openHF=[](int p,int f){
    if (p<100 || p>=1000000000 || (p/10)%10==0) return false;
    const int q1=(p/1000)%10, q2=(p/100)%10, q3=(p/10)%10;
    return (q1==0 && q2==f && q3!=f) || (q1==f && q2!=0);
};
int closest=-1;
double minDR2=0.01;
for(int i=0;i<n;++i){
    if(!stableMu(i) || id[i]*goodMuons_charge0>=0 || GenPart_pt[i]<=0) continue;
    if(abs(goodMuons_pt0/GenPart_pt[i]-1.)>=0.5) continue;
    const double dr2=dist(i);
    if(dr2<minDR2){ closest=i; minDR2=dr2; }
}
auto trace=[&](int i){
    ROOT::VecOps::RVec<int> result(6,0);
    result[5]=-1;
    if(!stableMu(i)) return result;
    result[0]=-1;
    for(int j=mom[i],k=0; j>=0 && j<n && k<n; j=mom[j],++k){
        int pid=abs(id[j]);
        if(pid==13) continue;
        if(result[0]<0){
            result[0]=pid;
            result[5]=j;
            if(openHF(pid,5) || openHF(pid,4)){
                for(int s=0;s<n;++s) if(mom[s]==j && abs(id[s])==14 && id[s]*id[i]<0)
                    result[3]=1;
            }
        }
        if(!result[1] && openHF(pid,5)) result[1]=pid;
        if(!result[2] && openHF(pid,4)) result[2]=pid;
        if(pid==15) result[4]=1;
    }
    return result;
};
auto result=trace(goodGen);
auto other=trace(closest);
result.push_back(other[0]);
result.push_back(other[1]);
return result;
"""

# One bit per dimuon source, with a second set for pairs that match the
# selected reco muon. Keep the event and leg definitions separately.
PAIR_CODE = r"""
unsigned int bits = 0;
const auto &id = GenPart_pdgId;
const auto &mom = GenPart_genPartIdxMother;
const int n = int(id.size());
auto origin = [&](int i) {
    for (int k = 0; k < n && mom[i] >= 0 && mom[i] < n; ++k) {
        if (id[mom[i]] != id[i]) return int(mom[i]);
        i = mom[i];
    }
    return -1;
};
auto match = [&](int i) {
    return wrem::deltaR2(GenPart_eta[i], GenPart_phi[i], goodMuons_eta0, goodMuons_phi0) < 0.09;
};
for (int i=0; i<n; ++i) {
    if (id[i] != 13 || GenPart_status[i] != 1) continue;
    const int m = origin(i);
    if (m < 0) continue;
    const int p = abs(id[m]);
    int code = 0;
    ONIA
    if (p == 22 || p == 23) code = 6;
    // In this Pythia sample the shower photon can be pruned. Its
    // two prompt daughters then point to the same radiating parton.
    if ((p >= 1 && p <= 5) || p == 21) code = 7;
    if (!code) continue;
    for (int j=0; j<n; ++j) {
        if (id[j] != -13 || GenPart_status[j] != 1 || origin(j) != m) continue;
        if (code >= 6) {
            if (code == 7 && !(GenPart_statusFlags[i] & GenPart_statusFlags[j] & 1)) continue;
            auto v = [&](int k) { return ROOT::Math::PtEtaPhiMVector(
                GenPart_pt[k], GenPart_eta[k], GenPart_phi[k], wrem::muon_mass); };
            if ((v(i)+v(j)).M() >= 50.) continue;
        }
        bits |= 1u << (code-1);
        if (match(i) || match(j)) bits |= 1u << (code+7);
        if (goodGen == i || goodGen == j) bits |= 1u << (code+15);
        if (code <= 5) {
            for (int k=mom[m], t=0; k>=0 && k<n && t<n; k=mom[k], ++t) {
                const int a=abs(id[k]);
                if ((a/100)%10 == 5 || (a/1000)%10 == 5) bits |= (1u<<24);
            }
        }
    }
}
return bits;
""".replace("ONIA", "\n".join(
    f"if (p == {p}) code = {i+1};" for i,p in enumerate(gen.onia_3S1_pdgIds)
))


def select(df, ds, include_fail_id=False, roc_prompt=False):
    narf.clingutils.Declare('#include "utils.hpp"')
    df = df.Filter(sel.hlt_string("2016PostVFP"))
    # For the ROC, use the same ordinary tracks and resolution smearing
    # for the W and QCD samples. No W-only CVH or recoil adjustments.
    smear, _ = calib.make_muon_smearing_helpers(scale_var_method="smearingWeightsGaus")
    df = calib.define_corrected_muons(df, None, None, argparse.Namespace(muonCorrMC="none"), ds, smear)
    # Keep the companion veto at 0.05 even for displaced candidates.
    # Prefer the nominal candidate in every nominal single-veto-muon event.
    df = sel.select_veto_muons(df, nMuons=-1, dxybsCut=0.30)
    df = df.Define("tightVeto", "vetoMuons && abs(Muon_dxybs) < 0.05")
    df = df.Define("nTight", "Sum(tightVeto)").Filter("nTight <= 1")
    df = df.Redefine("vetoMuons", "nTight == 1 ? tightVeto : vetoMuons")
    if include_fail_id:
        # Retain the original candidate whenever present. Only use a
        # failing leg in events without any passing candidate.
        df = sel.select_good_muons(df, 26., 56., nMuons=-1, dxybsCut=0.30, requireID=False)
        df = df.Define("mediumLegs", "goodMuons && Muon_mediumId")
        df = df.Redefine("goodMuons", "Sum(mediumLegs) ? mediumLegs : goodMuons")
        df = df.Filter("Sum(goodMuons)==1")
    else:
        df = sel.select_good_muons(df, 26., 56., dxybsCut=0.30)
    df = calib.define_corrected_reco_muon_kinematics(df)
    df = sel.select_standalone_muons(df, ds)
    df = sel.veto_electrons(df)
    df = sel.apply_met_filters(df)
    df = sel.apply_triggermatching_muon(df, ds, "goodMuons")
    df = gen.define_postfsr_vars(df)
    # For QCD the recoil helper uses XY-corrected DeepMET, with no
    # boson recoil calibration or lepton momentum shift.
    _, xy = recoil_tools.METXYCorrectionHelper(
        f"{common.data_dir}/recoil/highPU_DeepMETPVRobust/met_xy_mu.json"
    )
    assert xy is not None
    df = df.Define("npv", "int(PV_npvsGood)")
    df = df.Define("metXY", xy, ["DeepMETPVRobust_pt", "DeepMETPVRobust_phi", "npv"])
    df = df.Define("goodGen", "int(Muon_genPartIdx[goodMuons][0])")
    df = df.Define("legOrigin", ORIGIN_CODE)
    df = sel.select_good_secondary_vertices(df)
    cols = {
        "pt": "float(goodMuons_pt0)", "eta": "float(goodMuons_eta0)",
        "q": "int(goodMuons_charge0)",
        "iso": sel.getIsoBranch()+"[goodMuons][0]",
        "fold": "int(event%2)",
        "medium": "int(Muon_mediumId[goodMuons][0])",
        "dxy": "abs(Muon_dxybs[goodMuons][0])",
        "pvDxy": "abs(Muon_dxy[goodMuons][0])",
        # The association is set before the SV table's decay length cut.
        # Never dereference this key in the filtered SV collection.
        "svIdx": "int(Muon_svIdx[goodMuons][0])",
        "svCount": "int(SV_eta.size())",
        "svNear": "int(wrem::hasMatchDR2(goodMuons_eta0,goodMuons_phi0,SV_eta[goodSV],SV_phi[goodSV],0.01))",
        "sip3d": "float(Muon_sip3d[goodMuons][0])",
        "mt": "float(wrem::mt_2(goodMuons_pt0,goodMuons_phi0,metXY[0],metXY[1]))",
        "ptW": "float(wrem::pt_2(goodMuons_pt0,goodMuons_phi0,metXY[0],metXY[1]))",
        "reco": """int(wrem::hasLowMassDimuon(goodMuons_pt0, goodMuons_eta0, goodMuons_phi0,
                   goodMuons_charge0, ROOT::VecOps::ArgMax(goodMuons), Muon_pt, Muon_eta,
                   Muon_phi, Muon_mass, Muon_charge, Muon_looseId, Muon_dz))""",
        "prompt": """int(wrem::hasMatchDR2(goodMuons_eta0,goodMuons_phi0,
                    GenPart_eta[postfsrMuons],GenPart_phi[postfsrMuons],0.09))""",
        "pairs": PAIR_CODE,
        "flav": "int(Muon_genPartFlav[goodMuons][0])",
        "mother": "legOrigin[0]",
        "bHadron": "legOrigin[1]",
        "cHadron": "legOrigin[2]",
        "muNu": "legOrigin[3]",
        "tau": "legOrigin[4]",
        "motherPt": "legOrigin[5]>=0 ? float(GenPart_pt[legOrigin[5]]) : -1.f",
        "motherEta": "legOrigin[5]>=0 ? float(GenPart_eta[legOrigin[5]]) : -99.f",
        "nearMother": "legOrigin[6]",
        "nearB": "legOrigin[7]",
        "genDR": "legOrigin[0] ? float(sqrt(wrem::deltaR2(goodMuons_eta0,goodMuons_phi0,GenPart_eta[goodGen],GenPart_phi[goodGen]))) : -1.f",
        "genR": "legOrigin[0] && GenPart_pt[goodGen]>0 ? float(goodMuons_pt0/GenPart_pt[goodGen]) : -1.f",
        "genQ": "legOrigin[0] ? int(-GenPart_pdgId[goodGen]/13) : 0",
    }
    for radius in ("03", "04"):
        for component in ("chg", "neu", "pho", "pu"):
            cols[component+radius] = f"Muon_vtxAgnPfRelIso{radius}_{component}[goodMuons][0]"
    for key in ("pt", "dxyErr", "dz", "dzErr", "jetPtRelv2", "segmentComp", "trkKink"):
        cols["rawPt" if key=="pt" else key] = f"float(Muon_{key}[goodMuons][0])"
    cols["iso03"] = "Muon_vtxAgnPfRelIso03_all[goodMuons][0]"
    if roc_prompt:
        df = df.Filter(
            "goodGen >= 0 && goodGen < int(GenPart_pdgId.size()) && "
            "postfsrMuons[goodGen] && Muon_genPartFlav[goodMuons][0] == 1"
        )
        keep = ("pt", "eta", "q", "iso", "dxy", "segmentComp", "trkKink", "mt",
                "reco", "medium", "sip3d", "pvDxy", "dxyErr")
        cols = {k:cols[k] for k in keep}
    for col, expr in cols.items():
        df = df.Define("abc_"+col, expr)
    return df, cols


def main():
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("-j", type=int, default=48)
    ap.add_argument("--maxFiles", type=int, default=-1)
    ap.add_argument("--includeFailID", action="store_true", help="Also save exclusive medium-ID failure controls")
    ap.add_argument("--rocPrompt", action="store_true", help="Select matched prompt W muons for the ROC comparison")
    ap.add_argument("-o", type=Path, required=True)
    args = ap.parse_args()
    t = time.monotonic()
    ROOT.EnableImplicitMT(args.j)
    names = PROMPT if args.rocPrompt else [SAMPLE]
    samples = list(getDatasets(maxFiles=args.maxFiles, filt=names, era="2016PostVFP", nanoVersion="v9"))
    assert {s.name for s in samples} == set(names)
    files = sorted(f for s in samples for f in s.filepaths)
    assert len(files) == len(set(files))
    print("Processing", len(files), "files")
    raw = ROOT.RDataFrame("Events", files)
    total = raw.Count()
    df, cols = select(raw, samples[0], args.includeFailID, args.rocPrompt)
    report = df.Report()
    sel_data = df.AsNumpy(["abc_"+c for c in cols])
    data = {c: np.asarray(sel_data["abc_"+c]) for c in cols}
    report.Print()
    print("read",total.GetValue(),"selected",len(data["pt"]),"time",time.monotonic()-t)
    for c,v in data.items():
        print(c,v.dtype,v.min(),v.max())
        assert np.isfinite(v).all()
    args.o.parent.mkdir(parents=True, exist_ok=True)
    if args.includeFailID:
        fail = data["medium"]==0
        print("medium ID failures",int(fail.sum()))
        np.savez(args.o.with_name(args.o.stem+"_failID.npz"), **{k:v[fail] for k,v in data.items()})
        data = {k:v[~fail] for k,v in data.items()}
    np.savez(args.o, **data)
    meta = dict(sample=names if args.rocPrompt else SAMPLE, events=int(total.GetValue()), files=files,
                command=shlex.join(sys.argv), git=subprocess.check_output(
                    ["git","rev-parse","HEAD"],text=True).strip(),
                code_sha256=hashlib.sha256(Path(__file__).read_bytes()).hexdigest(),
                onia=list(gen.onia_3S1_pdgIds))
    args.o.with_suffix(".json").write_text(json.dumps(meta,indent=2))


if __name__ == "__main__":
    main()
