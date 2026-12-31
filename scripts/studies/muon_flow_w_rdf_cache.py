"""Sparse keyed friend and matched RDF benchmark for the W observed-bin flow.

This cache encodes the W fold-study selections and visible bin edges, including
the single-veto-muon requirement. Each mode stores the accepted original muon
index, flat histogram bin and unsigned event ratio. An index of -1 means the
event fails that mode. Only events accepted nominally or in any variation have
a row. The consumer rechecks the source identity and every nominal decision
against the source RDF graph; it retains entrants into any varied selection.
"""
import argparse
import hashlib
import json
from pathlib import Path
from tempfile import NamedTemporaryFile
from time import perf_counter
from types import SimpleNamespace

import numpy as np
from muon_flow_hybrid_resolution import support_mask, varied_pt
from muon_flow_resolution_inputs import extract, muon_graph, resolution_tables
from muon_flow_score_ensemble import write_json
from muon_flow_w_folds import ETA, PT, SHAPE


def selected_view(d, core):
    n = len(core)
    starts = np.r_[0, 1+np.flatnonzero(d["entry"][1:] != d["entry"][:-1])]
    group = np.repeat(np.arange(len(starts)), np.diff(np.r_[starts, n]))
    pt, raw = d["pt"].astype(float), d["raw_pt"].astype(float)
    good = d["w_good"].astype(bool) & (d["w_other_veto"] == 0)
    eta = np.searchsorted(ETA, d["eta"], side="right") - 1
    block = ((d["fold"].astype(int)*2 + (d["charge"] > 0))*48 + eta)*30
    mu = np.full((len(starts), 73), -1, dtype="i4")
    bins = np.full((len(starts), 73), -1, dtype="i2")
    point_needed = np.zeros(n, dtype=bool)
    for k in range(73):
        measured = pt if k == 72 else np.where(
            core, pt, varied_pt(raw, pt, d["s2_nom"], d["delta_s2"][:, k]))
        one = np.add.reduceat((measured > 15.).astype(int), starts)[group] == 1
        keep = np.flatnonzero(good & one & (measured >= PT[0]) & (measured < PT[-1]))
        mu[group[keep], k] = keep
        bins[group[keep], k] = block[keep]+np.searchsorted(PT, measured[keep],side="right")-1
        if k != 72:
            other = np.isin(group,group[keep]) & core
            other[keep] = False
            point_needed |= other
    return starts, mu, bins, np.flatnonzero(point_needed)


def produce(study, path, output, device, cvh, smear):
    import uproot
    from muon_flow_cache import weights
    from muon_flow_w_binavg import bin_ratios
    from wremnants.utilities import common

    t0 = perf_counter()
    with np.load(path) as f:
        m = json.loads(str(f["metadata"]))
    # Re-extract directly from the source so that the reported offline cost
    # includes correction, generator matching, object selection and I/O.
    dest = output.parent / "inputs"
    dest.mkdir(exist_ok=True, parents=True)
    fresh = extract(m["source_path"], dest, cvh, smear, resolution_tables(Path(common.calib_dir)), m["dataset"])
    t_extract = perf_counter()
    with np.load(fresh) as f:
        d = {k:f[k] for k in f.files}
    bounds = json.loads((study / "tails/support.json").read_text())["raw_bounds"]
    checkpoint = study.parent / "261204_flowPilot/train/model/flow.pt"
    core = support_mask(d, bounds)
    starts, mu, bins, other = selected_view(d, core)
    any_accept = np.any(mu >= 0, axis=1)
    raw_rows = np.unique(mu[:, :72][mu[:, :72] >= 0])
    candidates = raw_rows[core[raw_rows]]
    t_prepared = perf_counter()
    prob = bin_ratios(d, candidates, bounds, checkpoint, device, 16)
    point = np.ones((len(core),72), dtype=np.float64)
    if len(other):
        point[other] = weights(d, checkpoint, device, 24, 128, 1., rows=other,
                               kernel_device=device, raw_bounds=bounds)
    # All selected candidates exceed 26 GeV. A second such supported track
    # in the same event would permanently veto that event, so only its single
    # possible selected supported candidate is assigned an observed-bin ratio.
    if np.intersect1d(other,candidates).size:
        raise ValueError("Candidate and other-leg point sets overlap")
    point[candidates] = prob
    w = np.multiply.reduceat(point,starts,axis=0)[any_accept]
    mu = mu[any_accept]
    w[mu[:, :72] < 0] = 0
    if np.any(d["muon_index"] > np.iinfo(np.int32).max):
        raise ValueError("Source muon index exceeds the signed friend index type")
    original_index = np.where(mu >= 0,d["muon_index"].astype(np.int32)[np.maximum(mu,0)],-1)
    cells = bins[any_accept]
    key = starts[any_accept]
    branches = dict(entry=d["entry"][key].astype("u8"),run=d["run"][key].astype("u4"),
                    lumi=d["lumi"][key].astype("u4"),event=d["event"][key].astype("u8"),
                    nominal_index=original_index[:,72], nominal_bin=cells[:,72],
                    index=original_index[:,:72], bin=cells[:,:72], ratio=w)
    sha=lambda p:hashlib.sha256(p.read_bytes()).hexdigest()
    m.update(raw_bounds=bounds,pt_edges=PT.tolist(),eta_edges=ETA.tolist(),folds=4,fold_seed=0,
             variation_scale=1,order=16,point_order=24,checkpoint_sha256=sha(checkpoint),
             selection="NanoV9 CVH gen match; W fold-study good ID, iso04vtxAgn; exactly one veto leg above 15 GeV; [26,56) GeV",
             column_order="fold, reco charge (-,+), reco eta, reco pT; mode 0..71",
             script_sha256={k:sha(Path(__file__).with_name(k)) for k in (
                 "muon_flow_w_rdf_cache.py","muon_flow_w_binavg.py","muon_flow_hybrid_resolution.py","muon_flow_resolution_inputs.py")},
             table_sha256=hashlib.sha256(b"".join(d[k].tobytes() for k in
                 ("eta_edges","data_params","mc_params","varied_data_params"))).hexdigest())
    t_calc = perf_counter()
    with NamedTemporaryFile(dir=output.parent,suffix=".root",delete=False) as f:
        temp=Path(f.name)
    try:
        with uproot.recreate(temp) as f:
            types = {k:(v.dtype if v.ndim == 1 else np.dtype((v.dtype,(72,)))) for k,v in branches.items()}
            tree = f.mktree("WBinWeights",types)
            tree.extend(branches)
            f["Meta"] = json.dumps(m)
        temp.replace(output)
    finally:
        temp.unlink(missing_ok=True)
    elapsed=perf_counter()-t0
    return dict(extraction_seconds=t_extract-t0,preparation_seconds=t_prepared-t_extract,
                flow_and_decisions_seconds=t_calc-t_prepared,write_seconds=elapsed-(t_calc-t0),
                total_seconds=elapsed,source_events=m["source_entries"],matched_tracks=len(core),
                sparse_rows=len(key),bin_candidates=len(candidates),other_supported_veto_tracks=len(other),
                migrated_event_modes=int(np.sum(cells[:,:72] != cells[:,72,None])),
                changed_candidate_modes=int(np.sum(original_index[:,:72] != original_index[:,72,None])),
                cache_size_bytes=output.stat().st_size,source_size_bytes=Path(m["source_path"]).stat().st_size)


CPP=r"""
#include <ROOT/RDataFrame.hxx>
#include <ROOT/RVec.hxx>
#include <algorithm>
#include <vector>
#include <stdexcept>
namespace wbinbench {
using u64=ULong64_t;
using u32=unsigned int;
using ROOT::VecOps::RVec;
constexpr size_t nb=4*2*48*30;
struct Hist {
    std::vector<double> data;
    Hist() : data(nb*73,0.) {}
    void nom(int b, double sign) {if (b>=0) data[nb*72+b] += sign;}
};
Hist sumslots(const std::vector<Hist>& slots) {
    Hist h;
    for(const auto& s:slots) for(size_t i=0;i<h.data.size();++i) h.data[i]+=s.data[i];
    return h;
}
Hist cached(ROOT::RDF::RNode df, const RVec<int>& lookup, const RVec<u32>& run,
    const RVec<u32>& lumi, const RVec<u64>& event, const RVec<int>& nommu,
    const RVec<short>& nombin, const RVec<int>& mu, const RVec<short>& bin, const RVec<double>& ratio) {
    std::vector<Hist> hs(df.GetNSlots());
    df.ForeachSlot([&](unsigned slot,u64 entry,u32 r,u32 l,u64 ev,u32 nmu,int ni,int bn,double sign){
        if(entry>=lookup.size()) throw std::runtime_error("entry beyond source");
        const int row=lookup[entry];
        if(row<0){
            if(ni>=0||bn>=0) throw std::runtime_error("missing nominal selection");
            return;
        }
        if(r!=run[row]||l!=lumi[row]||ev!=event[row]||ni!=nommu[row]||bn!=nombin[row])
            throw std::runtime_error("ID, nominal rank or bin mismatch");
        auto& h=hs[slot];
        h.nom(bn,sign);
        for(int k=0;k<72;++k){
            const auto j=72UL*row+k;
            if(mu[j]<0) continue;
            if(static_cast<u32>(mu[j])>=nmu||bin[j]<0||static_cast<size_t>(bin[j])>=nb)
                throw std::runtime_error("invalid varied source muon index or bin");
            h.data[72UL*bin[j]+k]+=sign*ratio[j];
        }
    },{"rdfentry_","run","luminosityBlock","event","wnmu","wnomindex","wnombin","wsign"});
    return sumslots(hs);
}
Hist live(ROOT::RDF::RNode df) {
    std::vector<Hist> hs(df.GetNSlots());
    df.ForeachSlot([&](unsigned slot,int b,double sign,const RVec<double>& w){
        if(b<0||w.size()!=72) throw std::runtime_error("bad native ONNX response");
        auto& h=hs[slot]; h.nom(b,sign);
        for(int k=0;k<72;++k) h.data[72UL*b+k]+=sign*w[k];
    },{"wnombin","wsign","wliveweights"});
    return sumslots(hs);
}
}
"""


def read_cache(cache, source):
    import ROOT
    import uproot

    with uproot.open(source) as f:
        uuid = str(f.file.uuid)
        n=f["Events"].num_entries
    with uproot.open(cache) as f:
        meta=json.loads(str(f["Meta"]))
        if uuid!=meta["source_uuid"] or n!=meta["source_entries"]:
            raise ValueError("Wrong source UUID or tree size")
        arr=f["WBinWeights"].arrays(library="np")
    entry=arr["entry"]
    if len(entry) and (entry[-1]>=n or np.any(entry[1:]<=entry[:-1])):
        raise ValueError("Invalid source-entry keys")
    absent=arr["index"]<0
    if (np.any((arr["bin"]<0)!=absent) or np.any(arr["ratio"][absent]!=0)
            or not np.isfinite(arr["ratio"]).all() or np.any(arr["ratio"]<0)):
        raise ValueError("Invalid W variation payload")
    lookup=np.full(n,-1,dtype=np.int32)
    lookup[entry]=np.arange(len(entry))
    names=("run","lumi","event","nominal_index","nominal_bin","index","bin","ratio")
    arrays=[lookup]+[np.ascontiguousarray(arr[n]).ravel() for n in names]
    return arrays, [ROOT.VecOps.AsRVec(a) for a in arrays]


def graph(source, dataset, cvh, smear, onnx):
    import ROOT
    from wremnants.production import muon_calibration as cal

    base,matched=muon_graph(source,cvh,smear,dataset)
    base=base.Define("wsel",f"{matched} && goodMuons && (Sum(vetoMuons && Muon_correctedPt>15.)==1) && Muon_correctedPt>=26. && Muon_correctedPt<56.")
    base=base.Define("wnomindex","auto a=ROOT::VecOps::Nonzero(wsel); return a.empty() ? -1 : static_cast<int>(a[0]);")
    edges=",".join(map(repr,ETA.tolist()))
    # Explicitly repeat source selection and binning in the cache reader so
    # their CPU costs enter the benchmark and misplaced nominal rows fail.
    base=base.Define("wnombin","if(wnomindex<0) return -1; "
        f"static constexpr std::array<double,49> e={{{edges}}}; "
        "int ie=std::upper_bound(e.begin(),e.end(),Muon_correctedEta[wnomindex])-e.begin()-1; "
        "return ((static_cast<int>(wFold)*2+(Muon_correctedCharge[wnomindex]>0))*48+ie)*30 + "
        "(static_cast<int>(std::floor(Muon_correctedPt[wnomindex]))-26);")
    base=base.Define("wsign","genWeight > 0 ? 1.0 : genWeight < 0 ? -1.0 : 0.0").Define("wnmu","static_cast<unsigned int>(Muon_pt.size())")
    live=base.Filter("wnomindex >= 0")
    live=cal.define_matched_gen_muons_kinematics(live,"wsel")
    live=cal._define_muon_source_for_onnx_helper(live,"wsel")
    for name in ("Pt","Eta","Phi","Charge"):
        live=live.Define("wsel_"+name,"Muon_corrected"+name+"[wsel]")
    live=live.Define("wunit","1.0").Define("wonnx",onnx,
            ["wsel_"+k for k in ("Pt","Eta","Phi","Charge","genPt","genEta","genPhi","genCharge","muon_source")]+["wunit"])
    live=live.Define("wliveweights","return ROOT::VecOps::RVec<double>(wonnx.data(), wonnx.data()+72);")
    return ROOT.RDF.AsRNode(base),ROOT.RDF.AsRNode(live)


def benchmark(study, path, payload, cvh, smear, onnx, repeats):
    import ROOT

    with np.load(path) as f:
        meta=json.loads(str(f["metadata"]))
    dest=path.parent.parent
    with np.load(dest/"folds"/path.name) as f:
        nominal=f["nominal"]
        reference={"onnx":f["onnx"]}
    with np.load(dest/"binavg"/path.name) as f:
        if str(f["source_uuid"])!=meta["source_uuid"]:
            raise ValueError("Reference mismatch")
        reference["cache"]=f["delta"]
    start=perf_counter()
    arrays,views=read_cache(payload,meta["source_path"])
    loaded=perf_counter()
    if not ROOT.gInterpreter.Declare(CPP):
        raise RuntimeError("Cannot build RDF reductions")
    shared,live=graph(meta["source_path"],meta["dataset"],cvh,smear,onnx)
    built=perf_counter()
    previous={}
    passes={m:[] for m in reference}
    maxerr={}
    for i in range(repeats+1):
        for method in (("cache","onnx") if i%2==0 else ("onnx","cache")):
            t=perf_counter()
            result=(ROOT.wbinbench.cached(shared,*views) if method=="cache" else ROOT.wbinbench.live(live))
            elapsed=perf_counter()-t
            h=np.array(result.data)
            n=h[-nominal.size:].reshape(SHAPE)
            d=h[:-nominal.size].reshape(*SHAPE,72)-n[...,None]
            np.testing.assert_array_equal(n,nominal)
            # The native ONNX reference was stored in float32; the live helper
            # returns doubles. No such conversion is applied to the flow cache.
            tol=1e-9 if method=="cache" else 1e-4
            np.testing.assert_allclose(d,reference[method],rtol=0,atol=tol)
            maxerr[method]=float(abs(d-reference[method]).max())
            if method in previous:
                np.testing.assert_allclose(d,previous[method],rtol=0,atol=1e-9)
            previous[method]=d
            passes[method].append(elapsed)
    return dict(source=meta["source_path"],source_uuid=meta["source_uuid"],threads=shared.GetNSlots(),
                cache_load_seconds=loaded-start,graph_setup_seconds=built-loaded,
                warmup_seconds={m:t[0] for m,t in passes.items()},
                alternating_passes_seconds={m:t[1:] for m,t in passes.items()},
                median_seconds={m:float(np.median(t[1:])) for m,t in passes.items()},
                max_abs_delta_bin_error=maxerr,signed_nominal=int(nominal.sum()),
                verified_delta_bins=int(np.prod(SHAPE)*72),verified_nominal_bins=int(nominal.size))


def main():
    import ROOT
    from wremnants.production import muon_calibration as cal

    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--study",type=Path,required=True)
    parser.add_argument("--charge",choices=["plus","minus"],default="plus")
    parser.add_argument("--file",type=int,default=2)
    parser.add_argument("--device",default="cuda")
    parser.add_argument("--threads",type=int,default=4)
    parser.add_argument("--repeats",type=int,default=3)
    parser.add_argument("--benchmark-only",action="store_true")
    args=parser.parse_args()
    ROOT.EnableImplicitMT(args.threads)
    path,=(args.study/"w"/args.charge/"inputs").glob(f"NanoV9MCPostVFP_{args.file}_*.npz")
    out=path.parent.parent/"rdf"
    out.mkdir(parents=True,exist_ok=True)
    payload=out/(path.stem+".root")
    cvh,_,_=cal.make_muon_calibration_helpers(SimpleNamespace(muonCorrMC="idealMC_lbltruth"))
    smear,onnx=cal.make_muon_smearing_helpers(scale_var_method="onnxReweight")
    if not args.benchmark_only:
        info=produce(args.study,path,payload,args.device,cvh,smear)
        write_json(out/"producer.json",info)
        print("Producer",info,flush=True)
    info=benchmark(args.study,path,payload,cvh,smear,onnx,args.repeats)
    write_json(out/"timing.json",info)
    print(json.dumps(info),flush=True)


if __name__=="__main__":
    main()
