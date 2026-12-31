"""Extract matched NanoV9 Z muons for paired resolution-weight studies.

One NPZ per input Events tree or RNTuple. Muon rows are sorted by the original
file-local entry and NanoAOD muon index. event_nmuon has one element per input
entry including entries with no matched muons. The per-muon object_mask is
the ID/isolation mask used by resolution_bruteforce_templates before pT cuts.
n_object_pt15 counts *all* reco muons passing that mask and its loose 15 GeV
preselection, including unmatched ones. No pT or mass cuts enter the snapshot.

The nominal smearing, LBL calibration, and CVH matching use the histmaker
helpers. raw_pt is the LBL-corrected *unsmeared* pT. s2_nom is the signed
data-minus-MC relative variance before the nominal smearer's zero clamp,
delta_s2 the signed changes in the data variance evaluated at raw_pt. The
full tables also support convolution at other raw momenta.
"""

import argparse
import json
from pathlib import Path
from tempfile import TemporaryDirectory
from types import SimpleNamespace

import numpy as np


def resolution_tables(calibration_dir):
    import uproot

    def read(sample):
        path = calibration_dir / f"resolution{sample}_LBL_JZ_deltaphim_Apr3.root"
        with uproot.open(path) as histograms:
            edges = histograms["a"].axis().edges()
            params = np.column_stack([histograms[k].values() for k in ("a", "c", "b", "d")])
            cov = histograms["covariance_matrix"].values()
        return edges, params, cov

    edges, data, cov_data = read("DATA")
    edges_mc, mc, cov_mc = read("MC")
    np.testing.assert_array_equal(edges, edges_mc)
    eigenvalues, eigenvectors = np.linalg.eigh(cov_data + cov_mc)
    shifts = (eigenvectors * np.sqrt(eigenvalues)).reshape(len(data), 3, -1)
    varied = np.repeat(data[:, :, None], shifts.shape[-1], axis=2)
    # The source covariance axes have a,b,c order and no d variation.
    varied[:, [0, 2, 1], :] += shifts
    return dict(eta_edges=edges, data_params=data, mc_params=mc, varied_data_params=varied)


def resolution_variance(params, pt):
    a, c, b, d = np.moveaxis(params, 1, 0)
    return a + c * pt**2 + b / (1.0 + d / pt**2)


def muon_graph(path, cvh, smear, dataset_name="Zmumu_2016PostVFP"):
    import ROOT
    from wremnants.production import muon_calibration as cal

    dataset = SimpleNamespace(name=dataset_name, is_data=False)
    settings = SimpleNamespace(muonCorrMC="idealMC_lbltruth")
    df = ROOT.RDataFrame("Events", [str(path)])
    df = cal.define_corrected_muons(df, cvh, None, settings, dataset, smear)
    # No acceptance boundary in reconstructed pT for the closure study.
    eligible = ("abs(Muon_correctedEta) < 2.4 && abs(Muon_correctedCharge) == 1 "
                "&& Muon_lblPt > 0 && Muon_smearedPt > 0")
    if dataset_name.startswith("W"):
        from wremnants.production import mcstat_folds, muon_selections

        # The W fold study uses standalone-pT, hits and matching in the veto.
        # Keep every candidate down to zero corrected pT so that the analysis
        # can reapply the 15 GeV veto after each object variation.
        df = muon_selections.select_veto_muons(df, nMuons=-1, ptCut=0.)
        df = muon_selections.select_good_muons(
            df, 0., 1.e5, "Wmunu", nMuons=-1, use_isolation=True,
            isoBranch=muon_selections.getIsoBranch("iso04vtxAgn"),
        )
        eligible += " && vetoMuons"
        df = df.Define("wFold", "wrem::mc_stat_fold(run, luminosityBlock, event, 4, 0)")
    df = df.Define("eligible", eligible)
    df = cal.define_genFiltered_recoMuonSel(df, "eligible", True)
    mask = cal.getColName_genFiltered_recoMuonSel("eligible", True)
    df = cal.define_matched_gen_muons_kinematics(df, mask)
    df = df.Define("flowLoose", "Muon_looseId && abs(Muon_dxybs) < 0.05 && "
                   "Muon_correctedCharge != -99 && abs(Muon_correctedEta) < 2.4")
    df = df.Define("flowObj", "flowLoose && Muon_isGlobal && Muon_highPurity && "
                   "Muon_mediumId && Muon_pfRelIso04_all < 0.15")
    return df, mask


def extract(path, out_dir, cvh, smear, tables, dataset_name="Zmumu_2016PostVFP"):
    import awkward as ak
    import ROOT
    import uproot
    from wremnants.production import muon_calibration as cal

    with uproot.open(path) as source:
        source_uuid = str(source.file.uuid)
        nentries = source["Events"].num_entries
    output = out_dir / f"{Path(path).stem}_{source_uuid}.npz"
    df, mask = muon_graph(path, cvh, smear, dataset_name)
    selected = {
        "muon_index": f"ROOT::VecOps::Nonzero({mask})",
        "raw_pt": f"Muon_lblPt[{mask}]",
        "pt": f"Muon_smearedPt[{mask}]",
        "eta": f"Muon_correctedEta[{mask}]",
        "phi": f"Muon_correctedPhi[{mask}]",
        "charge": f"Muon_correctedCharge[{mask}]",
        "n_pixel_hits": f"ROOT::VecOps::RVec<int>(Muon_cvhidealNValidPixelHits[{mask}])",
        "muon_source": f"ROOT::VecOps::RVec<int>({cal.GEN_MATCH_FLAV}[{mask}])",
        "object_mask": f"ROOT::VecOps::RVec<int>(flowObj[{mask}])",
        "closure_loose": f"ROOT::VecOps::RVec<int>(flowLoose[{mask}])",
    }
    for v in ("pt", "eta", "phi", "charge"):
        selected[f"gen_{v}"] = f"{mask}_gen{v.capitalize()}"
    scalar = {
        "entry": "rdfentry_",
        "run_id": "run",
        "lumi": "luminosityBlock",
        "event_id": "event",
        "gen_weight": "genWeight",
        "native_nmuon": "static_cast<unsigned>(Muon_pt.size())",
        "n_object_pt15": "Sum(flowObj && Muon_correctedPt > 15)",
    }
    if dataset_name.startswith("W"):
        selected["w_good"] = f"ROOT::VecOps::RVec<int>(goodMuons[{mask}])"
        scalar["fold"] = "wFold"
        scalar["w_other_veto"] = f"Sum(vetoMuons && !{mask} && Muon_correctedPt > 15.0)"
    for name, expression in {**scalar, **selected}.items():
        df = df.Define(name, expression)

    with TemporaryDirectory(dir=out_dir) as work:
        tmp = Path(work)
        slim = tmp / "muons.root"
        options = ROOT.RDF.RSnapshotOptions()
        options.fOutputFormat = ROOT.RDF.ESnapshotOutputFormat.kTTree
        df.Snapshot("Muons", str(slim), list(scalar) + list(selected), options)
        with uproot.open(slim) as f:
            event = f["Muons"].arrays(list(scalar) + list(selected), library="ak")
        event = event[np.argsort(ak.to_numpy(event.entry))]
        np.testing.assert_array_equal(ak.to_numpy(event.entry), np.arange(nentries))
        counts = ak.to_numpy(ak.num(event.muon_index))
        rows = {k: ak.to_numpy(ak.flatten(event[k])) for k in selected}
        names = {"run_id": "run", "event_id": "event"}
        for col in scalar:
            rows[names.get(col, col)] = np.repeat(ak.to_numpy(event[col]), counts)
        raw_pt = rows["raw_pt"].astype(np.float64)
        idx = np.searchsorted(tables["eta_edges"], rows["eta"], side="right") - 1
        if np.any((idx < 0) | (idx >= len(tables["data_params"]))):
            raise ValueError("Selected muon falls outside the resolution calibration eta range")
        sdata = resolution_variance(tables["data_params"][idx], raw_pt)
        rows["s2_nom"] = sdata - resolution_variance(tables["mc_params"][idx], raw_pt)
        # Bound intermediate allocations for full Nano files.
        shifts = np.empty((len(raw_pt), tables["varied_data_params"].shape[-1]), dtype=np.float64)
        for start in range(0, len(raw_pt), 8192):
            sl = slice(start, start + 8192)
            shifts[sl] = (resolution_variance(tables["varied_data_params"][idx[sl]], raw_pt[sl, None])
                          - sdata[sl, None])
        metadata = dict(source_uuid=source_uuid, source_entries=int(nentries), source_path=str(path),
                        entry_start=0, entry_stop=int(nentries), dataset=dataset_name)
        np.savez(tmp / "inputs.npz", **rows, **tables, delta_s2=shifts, metadata=json.dumps(metadata),
                 event_nmuon=ak.to_numpy(event.native_nmuon), source_uuid=source_uuid,
                 source_path=str(path), source_entries=nentries, dataset=metadata["dataset"])
        (tmp / "inputs.npz").replace(output)
    print(f"{output} ({nentries} entries, {len(raw_pt)} matched muons)", flush=True)
    return output


KINEMATICS = ("pt", "eta", "phi", "charge", "gen_pt", "gen_eta", "gen_phi", "gen_charge", "muon_source")


def save_onnx(inputs, helper, output):
    import ROOT

    # Invoke the actual histmaker C++ model with one muon at a time so the
    # held-out comparison can also probe per-muon normalization before cuts.
    ROOT.gInterpreter.Declare(r"""
        #ifndef WREMNANTS_PILOT_MUON_ONNX_DEFINED
        #define WREMNANTS_PILOT_MUON_ONNX_DEFINED
        template<class Helper>
        ROOT::RVec<float> pilotMuonOnnx(const Helper& helper, const ROOT::RVec<float>& pt,
            const ROOT::RVec<float>& eta, const ROOT::RVec<float>& phi, const ROOT::RVec<int>& q,
            const ROOT::RVec<float>& gpt, const ROOT::RVec<float>& geta, const ROOT::RVec<float>& gphi,
            const ROOT::RVec<int>& gq, const ROOT::RVec<int>& source) {
            ROOT::RVec<float> out(pt.size() * 72);
            for (size_t i=0; i < pt.size(); ++i) {
                const auto w = helper({pt[i]}, {eta[i]}, {phi[i]}, {q[i]}, {gpt[i]},
                                      {geta[i]}, {gphi[i]}, {gq[i]}, {source[i]}, 1.);
                for (int k=0; k<72; ++k) out[72*i+k] = w(k);
            }
            return out;
        }
        #endif
    """)
    buffers = [np.ascontiguousarray(inputs[k], dtype=np.int32 if k in
               ("charge", "gen_charge", "muon_source") else np.float32) for k in KINEMATICS]
    matrix = ROOT.pilotMuonOnnx(helper, *(ROOT.VecOps.AsRVec(b) for b in buffers))
    weights = np.asarray(matrix).reshape(-1, 72)
    if len(weights) != len(inputs["entry"]) or not np.isfinite(weights).all():
        raise ValueError("Production ONNX helper returned invalid weights")
    with TemporaryDirectory(dir=output.parent) as work:
        temporary = Path(work) / "weights.npz"
        np.savez(temporary, weights=weights, **{k: inputs[k] for k in ("entry", "muon_index", "source_uuid", "metadata")})
        temporary.replace(output)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--input", action="append", required=True, help="one NanoV9 Z file; repeat for more shards")
    parser.add_argument("--output-dir", type=Path, required=True)
    parser.add_argument("--dataset", choices=("Zmumu_2016PostVFP", "Wplusmunu_2016PostVFP",
                                             "Wminusmunu_2016PostVFP"), default="Zmumu_2016PostVFP")
    parser.add_argument("--onnx-dir", type=Path, help="also save per-muon production ONNX reference ratios per input shard")
    parser.add_argument("-j", "--threads", type=int, default=1)
    args = parser.parse_args()
    if args.threads < 1:
        parser.error("--threads must be positive")

    import ROOT
    from wremnants.production import muon_calibration as cal
    from wremnants.utilities import common

    if args.threads > 1:
        ROOT.EnableImplicitMT(args.threads)
    cvh, _, _ = cal.make_muon_calibration_helpers(SimpleNamespace(muonCorrMC="idealMC_lbltruth"))
    smear, _ = cal.make_muon_smearing_helpers(scale_var_method="smearingWeightsSplines")
    tables = resolution_tables(Path(common.calib_dir))
    args.output_dir.mkdir(parents=True, exist_ok=True)
    shards = [extract(path, args.output_dir, cvh, smear, tables, args.dataset) for path in args.input]
    if args.onnx_dir:
        args.onnx_dir.mkdir(parents=True, exist_ok=True)
        _, onnx = cal.make_muon_smearing_helpers(scale_var_method="onnxReweight")
        for shard in shards:
            output = args.onnx_dir / shard.name
            with np.load(shard) as inputs:
                save_onnx(inputs, onnx, output)
            print(f"ONNX reference {output}", flush=True)


if __name__ == "__main__":
    main()
