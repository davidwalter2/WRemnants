"""Apply the frozen Z pixel posterior to the four W+ and four W− fold-study files.

Use the W fold-study lepton selection and additionally apply the single-muon
HLT, trigger-object match, electron veto and event MET filters. Interpret the
fixed W mass-score direction as a shape diagnostic on these selected muons.

Inside the v72 container with setup.sh sourced, run
    python scripts/studies/muon_flow_pixel_w_transfer.py <followup> --model <pilot>/pixel

The only W inputs are the original NanoAOD files and the keyed generator
response NPZs; neither the calibration coefficients nor the flow are updated.
"""
import argparse
import json
import pickle
from pathlib import Path
from tempfile import TemporaryDirectory
from types import SimpleNamespace

import lz4.frame
import numpy as np
from scipy.special import expit

from muon_flow_pixel_calibration import design
from muon_flow_pixel_pilot import map_probs, posterior
from muon_flow_pixel_followup import PT_EDGES, METHODS, bin_numbers, get_transfer, jack
from muon_flow_score_ensemble import write_json
from muon_flow_w_mass_score import REFERENCE, load_score, ETA, PT


def selected(source, cvh, smear):
    import ROOT
    import uproot
    from wremnants.production import muon_calibration as cal, muon_selections as sel

    meta = json.loads(str(source["metadata"]))
    with uproot.open(meta["source_path"]) as root:
        if str(root.file.uuid) != meta["source_uuid"] or root["Events"].num_entries != meta["source_entries"]:
            raise ValueError("W source UUID or entry count differs from the original extraction")
    ds = SimpleNamespace(name=meta["dataset"], group="Wmu", is_data=False)
    df = ROOT.RDataFrame("Events", meta["source_path"])
    df = cal.define_corrected_muons(df, cvh, None, SimpleNamespace(muonCorrMC="idealMC_lbltruth"), ds, smear)
    df = sel.select_veto_muons(df,nMuons=1)
    df = sel.select_good_muons(df,15.,1.e5,ds.group,nMuons=1,use_isolation=True,
                               isoBranch=sel.getIsoBranch("iso04vtxAgn"))
    df = cal.define_corrected_reco_muon_kinematics(df)
    df = sel.select_standalone_muons(df,ds,False,"goodMuons")
    df = df.Filter("goodMuons_pt0 >= 26 && goodMuons_pt0 < 56")
    df = df.Define("selected_index","int(ROOT::VecOps::ArgMax(goodMuons))")
    df = df.Define("selected_entry","rdfentry_")
    counts = [df.Count()]
    df = df.Filter(sel.hlt_string())
    counts.append(df.Count())
    df = sel.apply_triggermatching_muon(df,ds,"goodMuons")
    counts.append(df.Count())
    df = sel.veto_electrons(df)
    df = sel.apply_met_filters(df)
    cols = ["selected_entry","selected_index","run","luminosityBlock","event","goodMuons_pt0","goodMuons_charge0"]
    reco = df.AsNumpy(cols)
    # Match back to the complete source by (file-local entry, original muon index).
    entry, index = source["entry"].astype(np.int64), source["muon_index"].astype(np.int64)
    stride = max(index.max(),reco["selected_index"].max())+1
    all_keys = entry*stride+index
    wanted = reco["selected_entry"]*stride+reco["selected_index"]
    where = np.searchsorted(all_keys,wanted)
    inside = where<len(all_keys)
    inside[inside] &= all_keys[where[inside]] == wanted[inside]
    ids = where[inside]
    for key, native in (("run","run"),("lumi","luminosityBlock"),("event","event"),
                        ("charge","goodMuons_charge0"),("pt","goodMuons_pt0")):
        np.testing.assert_array_equal(source[key][ids],reco[native][inside])
    assert np.unique(entry[ids]).size == len(ids)
    assert source["w_good"][ids].all()
    cov = dict(source_uuid=meta["source_uuid"],events=meta["source_entries"],before_trigger=int(counts[0].GetValue()),
               after_hlt=int(counts[1].GetValue()),after_match=int(counts[2].GetValue()),
               selected_reco=len(wanted),selected_matched=len(ids))
    return ids, cov


def stats(eta, shift, factor):
    return np.r_[np.bincount(eta,shift*factor,minlength=48),factor@shift]


def evaluate(filelist, cvh, smear, correction, frozen, model, pilot, score):
    calibration = frozen["beta"]
    calibration_reps = frozen["delete_group"]
    table = np.load(model/"prior.npz")["table"]
    checks, parts = [], []
    for path in filelist:
        with np.load(path) as source:
            ids, coverage = selected(source, cvh, smear)
            data = {k:source[k][ids] for k in ("pt","eta","phi","charge","gen_pt","gen_eta","gen_phi","gen_charge",
                                             "n_pixel_hits","gen_weight","object_mask")}
        checks.append(coverage)
        # Native selected W legs are in the Z veto/standalone domain. Reproduce the
        # Z calibration quality flag with its PF isolation, independently of W's selection.
        good = (data["object_mask"]!=0)&(data["pt"]>26)&(data["pt"]<60)
        data["trig_cat"] = np.ones(len(ids),bool)
        _, raw, q = posterior(data,table,model/"hit_response.pt","cuda")
        offset, features = design(raw,data["gen_eta"],q)
        old = offset + features @ np.asarray(pilot["beta"])
        (w1,w0), edges = get_transfer(data,correction)
        ibin = bin_numbers(data["eta"],edges)
        echarge = 2*ibin+(data["charge"]>0)
        # Every selected leg explicitly matched the live trigger and HLT.
        mid = 4*echarge+2*good+1
        cell = mid*(len(PT_EDGES)-1)+bin_numbers(data["gen_pt"],PT_EDGES)
        zero = data["n_pixel_hits"]==0
        pred = [zero,map_probs(data,q,correction["hZeroPixelProb"])["map_category_1"],
                raw,expit(old),expit(old+calibration[cell])]
        s = score[(data["charge"]>0).astype(int),bin_numbers(data["eta"],ETA),bin_numbers(data["pt"],PT)]
        sign = np.sign(data["gen_weight"]).astype(float)
        delta_flag = w1-1+(w0-w1)*zero
        means, central_sq, second, projection, proj_sq, proj_cross = [], [], [], [], [], []
        for p in pred:
            shift = w1-1+(w0-w1)*p
            delta = (w0-w1)*(p.astype(float)-zero)
            means.append(stats(ibin,delta,sign))
            central_sq.append(stats(ibin,delta**2,np.ones_like(sign)))
            second.append(stats(ibin,shift**2,np.ones_like(sign)))
            projection.append(stats(ibin,delta,100*sign*s))
            proj_sq.append(stats(ibin,delta**2,10000*s**2))
            proj_cross.append(stats(ibin,delta,100*s**3))
        alts = [stats(ibin,(w0-w1)*(expit(old+b[cell])-zero),sign) for b in calibration_reps]
        alt_projs = [stats(ibin,(w0-w1)*(expit(old+b[cell])-zero),100*sign*s) for b in calibration_reps]
        region = ibin==46
        parts.append(dict(n=len(s),den=sign.sum(),ncorrect=int(np.sum(data["charge"]==data["gen_charge"])),
                          dscore=sign@s**2,score4=np.sum(s**4), nzero=int(zero.sum()),nforward=int(region.sum()),
                          nzforward=int(zero[region].sum()), means=np.stack(means), squared=np.stack(central_sq),
                          unsmeans=np.stack([stats(ibin,(w0-w1)*(p.astype(float)-zero),np.ones_like(sign)) for p in pred]),
                          second=np.stack(second), mass=np.stack(projection), m2=np.stack(proj_sq), cross=np.stack(proj_cross),
                          forecast=np.array([p.sum() for p in pred]), fforward=np.array([p[region].sum() for p in pred]),
                          alt=np.stack(alts),alt_mass=np.stack(alt_projs),delta_flag=stats(ibin,delta_flag,sign)))
    return checks,parts


def summarize(checks,parts):
    total={key:np.sum([p[key] for p in parts],axis=0) for key in parts[0]}
    n,den,denm = total["n"],total["den"],total["dscore"]
    results={}
    for k,name in enumerate(METHODS):
        v, mass = total["means"][k]/den,total["mass"][k]/denm
        ve = np.sqrt(np.maximum(total["squared"][k]-2*v*total["unsmeans"][k]+n*v**2,0))/abs(den)
        me = np.sqrt(np.maximum(total["m2"][k]-2*mass*total["cross"][k]+total["score4"]*mass**2,0))/abs(denm)
        cal = jack(total["alt"]/den) if name=="calibrated" else np.zeros(49)
        cal_m = jack(total["alt_mass"]/denm) if name=="calibrated" else np.zeros(49)
        jack_w = jack(np.stack([(total["means"][k]-p["means"][k])/(den-p["den"]) for p in parts]))
        jack_mass=jack(np.stack([(total["mass"][k]-p["mass"][k])/(denm-p["dscore"]) for p in parts]))
        results[name]=dict(mass_file_jackknife_se_MeV=jack_mass.tolist(),minus_flag=v.tolist(),event_se=ve.tolist(),file_jackknife_se=jack_w.tolist(),
            calibration_se=cal.tolist(),combined_se=np.hypot(ve,cal).tolist(),mass_minus_flag_MeV=mass.tolist(),
            mass_combined_se_MeV=np.hypot(me,cal_m).tolist(),second_moment_ratio=(total["second"][k]/total["second"][0]).tolist(),
            n_zero_expected=float(total["forecast"][k]),n_zero_forward_expected=float(total["fforward"][k]))
    return dict(files=checks,matched_events=int(n),signed=int(den),forward_legs=int(total["nforward"]),
                zero=int(total["nzero"]),zero_forward=int(total["nzforward"]),charge_agrees_with_gen=int(total["ncorrect"]),
                methods=results, flag_mean_variation=(total["delta_flag"]/den).tolist())


def main():
    import ROOT
    from wremnants.production import muon_calibration as cal
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument("study",type=Path,help="Followup folder containing w/ and pixel/")
    p.add_argument("--model",type=Path,required=True)
    p.add_argument("--map",type=Path,default=Path("wremnants-data/data/calibration/pixelcorr.pkl.lz4"))
    p.add_argument("--replicate",action="store_true",help="Append fresh files 5–12 and report each set plus the combined result")
    a=p.parse_args()
    ROOT.EnableImplicitMT(4)
    cvh,_,_=cal.make_muon_calibration_helpers(SimpleNamespace(muonCorrMC="idealMC_lbltruth"))
    smear,_=cal.make_muon_smearing_helpers(scale_var_method="smearingWeightsSplines")
    with lz4.frame.open(a.map,"rb") as f:correction=pickle.load(f)
    frozen=np.load(a.study/"pixel/calibration.npz")
    pilot=json.loads((a.model/"pixel_calibrated.json").read_text())
    score=load_score(REFERENCE)
    report={}
    for tag in ("plus","minus"):
        files=sorted((a.study/"w"/tag/"inputs").glob("*.npz"))
        if len(files)!=4:raise ValueError(f"Expected 4 files for {tag}, got {len(files)}")
        if a.replicate:
            # Keep slim keyed W records; extract the full intermediate NPZ privately per file.
            from wremnants.utilities import common
            from muon_flow_resolution_inputs import extract, resolution_tables
            tables=resolution_tables(Path(common.calib_dir))
            directory=a.study/"pixel"/"w_replication_inputs"/tag
            directory.mkdir(parents=True,exist_ok=True)
            with np.load(files[0]) as first:
                ref=json.loads(str(first["metadata"]))
            for i in range(5,13):
                src=Path(ref["source_path"]).with_name(f"NanoV9MCPostVFP_{i}.root")
                with TemporaryDirectory(dir=directory) as td:
                    tmp=Path(td)
                    large=extract(src,tmp,cvh,smear,tables,ref["dataset"])
                    with np.load(large) as f:
                        keys=("metadata","entry","muon_index","run","lumi","event","pt","eta","phi",
                              "charge","gen_pt","gen_eta","gen_phi","gen_charge","n_pixel_hits",
                              "gen_weight","object_mask","w_good","source_uuid")
                        np.savez(tmp/"pixel.npz",**{k:f[k] for k in keys})
                    path=directory/large.name
                    (tmp/"pixel.npz").replace(path)
                files.append(path)
        checks,parts=evaluate(files,cvh,smear,correction,frozen,a.model,pilot,score)
        if len(set(c["source_uuid"] for c in checks))!=len(checks):raise ValueError("W file reused")
        if a.replicate:
            report[tag]={k:summarize(checks[sl],parts[sl]) for k,sl in (
                ("initial1_4",slice(0,4)),("replication5_12",slice(4,None)),("combined1_12",slice(None)))}
            print(tag,report[tag]["replication5_12"]["matched_events"],flush=True)
        else:
            report[tag]=summarize(checks,parts)
            print(tag,report[tag]["matched_events"],flush=True)
    output="w_transfer_replication.json" if a.replicate else "w_transfer.json"
    write_json(a.study/"pixel"/output,report)

if __name__=="__main__":
    main()
