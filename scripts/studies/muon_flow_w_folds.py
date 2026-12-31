"""Compare flow, production ONNX and object re-smearing in the matched W fold study.

After run_w_folds.sh for each charge, run "conditional", then "hist", then
"summary", each with --study <followup> inside the repository's v72 container.
The CDF files are supplied by muon_flow_w_object_cdf.py before the summary step.
Histograms have axes [fold, reco charge, reco eta, reco pT, nuisance].
"""
import argparse
import json
from pathlib import Path
from tempfile import NamedTemporaryFile

import numpy as np

from muon_flow_hybrid_resolution import make_cache, support_mask, varied_pt
from muon_flow_score_ensemble import write_json


ETA = np.linspace(-2.4, 2.4, 49)
PT = np.arange(26., 57.)
SHAPE = (4, 2, 48, 30)
METHODS = ("onnx", "flow", "object", "object10", "hybrid")
GROUPS = {"all": slice(None), "c": slice(0, 24), "mostly_a": slice(24, 48), "mostly_b": slice(48, 72)}


def load_rows(path, dest):
    import uproot

    fields = ("entry", "muon_index", "run", "lumi", "event", "w_good", "w_other_veto",
              "fold", "eta", "phi", "charge", "pt", "gen_pt", "gen_eta", "gen_phi",
              "gen_charge", "raw_pt", "s2_nom", "delta_s2", "gen_weight")
    with np.load(path) as f:
        d = {k: f[k] for k in fields}
        meta = json.loads(str(f["metadata"]))
        np.testing.assert_array_equal(str(f["source_uuid"]), meta["source_uuid"])
    if (meta["dataset"] != f"W{dest.name}munu_2016PostVFP" or meta["entry_start"] != 0
            or meta["entry_stop"] != meta["source_entries"]):
        raise ValueError(f"Partial or wrong W dataset for {path}")
    with uproot.open(dest / "cache" / (path.stem + ".root")) as f:
        flowmeta = json.loads(str(f["Meta"]))
        for key in ("source_uuid", "dataset", "source_entries"):
            np.testing.assert_equal(flowmeta[key], meta[key])
        rows = f["MuonWeights"].arrays(library="np")
        for key in ("entry", "muon_index", "run", "lumi", "event"):
            np.testing.assert_array_equal(rows[key], d[key])
        flow = rows["weight"]
    with np.load(dest / "onnx" / path.name) as f:
        np.testing.assert_equal(str(f["source_uuid"]), meta["source_uuid"])
        for key in ("entry", "muon_index"):
            np.testing.assert_array_equal(f[key], d[key])
        onnx = f["weights"]
    with np.load(dest / "conditional_cache" / path.name) as f:
        np.testing.assert_equal(str(f["source_uuid"]), meta["source_uuid"])
        np.testing.assert_equal(str(f["checkpoint_sha256"]), flowmeta["checkpoint_sha256"])
        core = support_mask(d, f["raw_bounds"])
        np.testing.assert_array_equal(np.flatnonzero(core), f["rows"])
        np.testing.assert_array_equal(f["entries"], d["entry"][core])
        np.testing.assert_array_equal(f["muon_index"], d["muon_index"][core])
        cw = np.ones_like(flow)
        cw[core] = f["weight"]
    if np.any(np.diff(d["entry"].astype(np.int64)) < 0):
        raise ValueError("Expected sorted event entries")
    return d, meta, onnx, flow, cw, core


def make_hist(path, dest):
    d, meta, onnx, flow, cw, core = load_rows(path, dest)
    starts = np.r_[0, 1 + np.flatnonzero(d["entry"][1:] != d["entry"][:-1])]
    groups = np.repeat(np.arange(len(starts)), np.diff(np.r_[starts, len(core)]))
    good = d["w_good"].astype(bool) & (d["w_other_veto"] == 0)
    signs = np.sign(d["gen_weight"]).astype(float)
    eta_bins = np.searchsorted(ETA, d["eta"], side="right") - 1
    # ROOT axis coordinate at the float boundary can legitimately lie on either side.
    if np.any((eta_bins < 0) | (eta_bins >= 48)):
        raise ValueError("Muon outside eta axis")
    blocks = ((d["fold"].astype(int) * 2 + (d["charge"] > 0)) * 48 + eta_bins) * 30

    def select(pt):
        single = np.add.reduceat((pt > 15.).astype(int), starts)[groups] == 1
        rows = np.flatnonzero(single & good & (pt >= PT[0]) & (pt < PT[-1]))
        bins = blocks[rows] + np.searchsorted(PT, pt[rows], side="right") - 1
        return rows, bins

    def hist(bins, values):
        return np.bincount(bins, weights=values, minlength=np.prod(SHAPE)).reshape(SHAPE)

    pt, raw = d["pt"].astype(float), d["raw_pt"].astype(float)
    kept, bins = select(pt)
    nominal = hist(bins, signs[kept])
    histograms = {k: np.zeros((*SHAPE, 72)) for k in METHODS}
    for k in range(72):
        for name, ratios in (("flow", flow), ("onnx", onnx)):
            histograms[name][..., k] = hist(bins, signs[kept] * (ratios[kept, k].astype(float) - 1))
        ds = d["delta_s2"][:, k]
        for label, scale in (("object", 1), ("object10", 10)):
            pv = varied_pt(raw, pt, d["s2_nom"], ds * scale)
            r, b = select(pv)
            histograms[label][..., k] = (hist(b, signs[r]) - nominal) / scale
            if scale == 1:
                # In the hybrid, each supported veto track keeps its observed pT.
                # Multiply all supported track ratios in the event because soft
                # second veto muons can affect its single-muon acceptance.
                hybrid_pt = np.where(core, pt, pv)
                hr, hb = select(hybrid_pt)
                event_weights = np.multiply.reduceat(cw[:, k].astype(float), starts)
                histograms["hybrid"][..., k] = hist(hb, signs[hr] * event_weights[groups[hr]]) - nominal
    part = dest / "folds" / path.name
    part.parent.mkdir(exist_ok=True, parents=True)
    with NamedTemporaryFile(dir=part.parent, suffix=".npz", delete=False) as tmp:
        name = Path(tmp.name)
    try:
        np.savez_compressed(name, **histograms, nominal=nominal, source_uuid=meta["source_uuid"],
                            source_entries=meta["source_entries"], selected=len(kept), signed=signs[kept].sum(),
                            core_tracks=int(core.sum()), matched_tracks=len(core), fallback_selected=(~core[kept]).sum(),
                            selected_extra_veto_tracks=np.count_nonzero(np.diff(np.r_[starts, len(core)])[groups[kept]] > 1),
                            max_flow=flow[kept].max(), min_flow=flow[kept].min(),
                            max_core=cw[kept].max(), min_core=cw[kept].min(),
                            fold_counts=np.bincount(d["fold"][kept], minlength=4))
        name.replace(part)
    finally:
        name.unlink(missing_ok=True)


def spline_helpers():
    import ROOT
    from wremnants.production import muon_calibration
    from wremnants.utilities import common

    ROOT.EnableImplicitMT(1)
    response = ROOT.wrem.SplinesDifferentialWeightsHelper(common.calib_filepaths["tflite_file"])
    _, resolution = muon_calibration.make_muon_smearing_helpers(scale_var_method="smearingWeightsSplines")
    if not ROOT.gInterpreter.Declare(r"""
    template<class S, class H>
    ROOT::RVec<double> wfoldSplineRatios(S& response, const H& resolution,
        const ROOT::RVec<float>& p, const ROOT::RVec<float>& e, const ROOT::RVec<int>& q,
        const ROOT::RVec<float>& gp, const ROOT::RVec<float>& ge, const ROOT::RVec<int>& gq) {
        const auto diff = response(p, e, q, gp, ge, gq);
        ROOT::RVec<double> ratios(p.size() * 72);
        for (size_t i = 0; i < p.size(); ++i) {
            const auto out = resolution({p[i]}, {e[i]}, {diff[i]}, 1.);
            for (size_t k = 0; k < 72; ++k) ratios[72*i+k] = out(k);
        }
        return ratios;
    }
    """):
        raise RuntimeError("Failed to compile spline evaluator")
    return response, resolution


def spline_hist(path, dest, helpers):
    import ROOT

    with np.load(path) as f:
        entry, pt = f["entry"], f["pt"]
        starts = np.r_[0, 1 + np.flatnonzero(entry[1:] != entry[:-1])]
        counts = np.diff(np.r_[starts, len(pt)])
        veto = np.repeat(np.add.reduceat((pt > 15).astype(int), starts), counts) + f["w_other_veto"]
        rows = (veto == 1) & f["w_good"].astype(bool) & (pt >= PT[0]) & (pt < PT[-1])
        selected = int(rows.sum())
        bins = np.ravel_multi_index((f["fold"][rows], (f["charge"][rows] > 0).astype(int),
                                     np.searchsorted(ETA, f["eta"][rows], side="right") - 1,
                                     np.searchsorted(PT, pt[rows], side="right") - 1), SHAPE)
        sign = np.sign(f["gen_weight"][rows])
        keys = ("pt", "eta", "charge", "gen_pt", "gen_eta", "gen_charge")
        buffers = [np.ascontiguousarray(f[k][rows], dtype=np.int32 if k.endswith("charge") else np.float32)
                   for k in keys]
        ratio_tensor = ROOT.wfoldSplineRatios(*helpers, *(ROOT.VecOps.AsRVec(v) for v in buffers))
        ratios = np.asarray(ratio_tensor).reshape(-1, 72)
        if not np.isfinite(ratios).all():
            raise ValueError("Nonfinite selected spline weight")
        delta = np.stack([np.bincount(bins, weights=sign * (r - 1), minlength=np.prod(SHAPE))
                          for r in ratios.T], axis=-1).reshape(*SHAPE, 72)
        target = dest / "splines" / path.name
        target.parent.mkdir(exist_ok=True, parents=True)
        with NamedTemporaryFile(dir=target.parent, suffix=".npz", delete=False) as tmp:
            tmpname = Path(tmp.name)
        try:
            np.savez_compressed(tmpname, delta=delta, source_uuid=str(f["source_uuid"]), selected=selected)
            tmpname.replace(target)
        finally:
            tmpname.unlink(missing_ok=True)


def verify_nominal(path, dest, cvh, smear):
    """Run the original W fold-study selections directly against the source Nano."""
    import ROOT
    from types import SimpleNamespace
    from wremnants.production import mcstat_folds, muon_calibration as cal, muon_selections as sel

    with np.load(path) as f:
        meta = json.loads(str(f["metadata"]))
    dataset = SimpleNamespace(name=meta["dataset"], is_data=False, group="Wmu")
    df = ROOT.RDataFrame("Events", meta["source_path"])
    df = cal.define_corrected_muons(df, cvh, None, SimpleNamespace(muonCorrMC="idealMC_lbltruth"), dataset, smear)
    df = sel.select_veto_muons(df, nMuons=1)
    df = sel.select_good_muons(df, 15., 1e5, dataset.group, nMuons=1, use_isolation=True,
                               isoBranch=sel.getIsoBranch("iso04vtxAgn"))
    df = cal.define_corrected_reco_muon_kinematics(df)
    df = sel.select_standalone_muons(df, dataset, False, "goodMuons")
    df = cal.define_genFiltered_recoMuonSel(df, "goodMuons", True)
    matched = cal.getColName_genFiltered_recoMuonSel("goodMuons", True)
    df = df.Filter(f"Sum({matched}) == 1 && goodMuons_pt0 >= 26 && goodMuons_pt0 < 56")
    df = df.Define("f", "wrem::mc_stat_fold(run, luminosityBlock, event, 4, 0)")
    d = df.AsNumpy(["f", "goodMuons_charge0", "goodMuons_pt0", "goodMuons_eta0", "genWeight"])
    bins = np.ravel_multi_index((d["f"], (d["goodMuons_charge0"] > 0).astype(int),
                                 np.searchsorted(ETA, d["goodMuons_eta0"], side="right") - 1,
                                 np.searchsorted(PT, d["goodMuons_pt0"], side="right") - 1), SHAPE)
    histogram = np.bincount(bins, weights=np.sign(d["genWeight"]), minlength=np.prod(SHAPE)).reshape(SHAPE)
    with np.load(dest / "folds" / path.name) as f:
        np.testing.assert_array_equal(f["nominal"], histogram)
        np.testing.assert_equal(int(f["selected"]), len(bins))
    return dict(source_uuid=meta["source_uuid"], events=len(bins), signed=int(histogram.sum()),
                max_bin_difference=0)


def amplitudes(histogram, group, denom):
    v = histogram[..., group]
    # F*s_fold^2 estimates variance of the sum over F independent folds.
    variance = v.shape[0] * np.var(v, axis=0, ddof=1)
    noise = variance.sum()
    total = np.square(v.sum(axis=0)).sum()
    scale2 = 1e8 / (denom * v.shape[-1])
    return dict(noise_1e4=float(np.sqrt(noise * scale2)), total_1e4=float(np.sqrt(total * scale2)),
                signal_squared_1e8=float((total - noise) * scale2),
                signal_1e4=float(np.sqrt(max(0, (total - noise) * scale2))))


def metrics(totals):
    denom = np.square(totals["nominal"].sum(axis=0)).sum()
    methods = [k for k in totals if k != "nominal"]
    out = {}
    for key, group in GROUPS.items():
        stats = {k: amplitudes(totals[k], group, denom) for k in methods}
        for m in methods:
            stats[m]["noise_vs_onnx"] = stats[m]["noise_1e4"] / stats["onnx"]["noise_1e4"]
            if "cdf" in methods and m != "cdf":
                diff = amplitudes(totals[m] - totals["cdf"], group, denom)
                stats[m]["residual_to_cdf_total_1e4"] = diff["total_1e4"]
                stats[m]["residual_to_cdf_noise_1e4"] = diff["noise_1e4"]
                stats[m]["residual_to_cdf_noise_subtracted_squared_1e8"] = diff["signal_squared_1e8"]
                stats[m]["paired_residual_to_noise_squared"] = (diff["total_1e4"] / diff["noise_1e4"])**2
        if "cdf" in methods:
            for m in methods:
                if m != "cdf":
                    stats[m]["change_in_residual_squared_vs_onnx_1e8"] = (
                        stats[m]["residual_to_cdf_noise_subtracted_squared_1e8"]
                        - stats["onnx"]["residual_to_cdf_noise_subtracted_squared_1e8"]
                    )
        out[key] = stats
    return out


def summarize(study, count):
    result = {}
    has_bin_average = all(
        len(list((study / "w" / charge / "binavg").glob(f"NanoV9MCPostVFP_{i}_*.npz"))) == 1
        for charge in ("plus", "minus") for i in range(1, count + 1)
    )
    for charge in ("plus", "minus"):
        dest = study / "w" / charge
        parts, audit = [], []
        for i in range(1, count + 1):
            p, = (dest / "folds").glob(f"NanoV9MCPostVFP_{i}_*.npz")
            with np.load(p) as f:
                histograms = {k: f[k] for k in (*METHODS, "nominal")}
                meta = {k: f[k].tolist() for k in f if k not in histograms}
            with np.load(dest / "cdf" / p.name) as f:
                np.testing.assert_equal(str(f["source_uuid"]), meta["source_uuid"])
                histograms["cdf"] = f["delta"]
                assert histograms["cdf"].shape == histograms["flow"].shape
                if "amp_delta" in f:
                    histograms["cdf10"] = f["amp_delta"]
            with np.load(dest / "splines" / p.name) as f:
                np.testing.assert_equal(str(f["source_uuid"]), meta["source_uuid"])
                np.testing.assert_equal(int(f["selected"]), meta["selected"])
                histograms["splines"] = f["delta"]
            if has_bin_average:
                with np.load(dest / "binavg" / p.name) as f:
                    np.testing.assert_equal(str(f["source_uuid"]), meta["source_uuid"])
                    histograms["binavg"] = f["delta"]
                    np.testing.assert_equal(histograms["binavg"].shape, histograms["flow"].shape)
            parts.append(histograms)
            audit.append(meta)
        totals = {k: sum(part[k] for part in parts) for k in parts[0]}
        central = metrics(totals)
        deletions = [metrics({k: total - part[k] for k, total in totals.items()}) for part in parts]
        for group, methods in central.items():
            for method, report in methods.items():
                for key in list(report):
                    vals = [sample[group][method][key] for sample in deletions]
                    report[key + "_jackknife_se"] = float(np.std(vals) * np.sqrt(len(vals) - 1))
        result[charge] = dict(metrics=central, files=audit)
    write_json(study / "w" / "fold_summary.json", result)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("action", choices=("conditional", "hist", "splines", "summary", "verify"))
    parser.add_argument("--study", required=True, type=Path)
    parser.add_argument("--count", type=int, default=4)
    parser.add_argument("--device", default="cuda")
    parser.add_argument("--charge", choices=("plus", "minus", "both"), default="both")
    args = parser.parse_args()
    if args.action == "summary":
        summarize(args.study, args.count)
        return
    helpers = spline_helpers() if args.action == "splines" else None
    audit = []
    if args.action == "verify":
        import ROOT
        from types import SimpleNamespace
        from wremnants.production import muon_calibration as cal
        ROOT.EnableImplicitMT(2)
        cvh, _, _ = cal.make_muon_calibration_helpers(SimpleNamespace(muonCorrMC="idealMC_lbltruth"))
        smear, _ = cal.make_muon_smearing_helpers(scale_var_method="smearingWeightsSplines")
    for charge in ("plus", "minus") if args.charge == "both" else (args.charge,):
        dest = args.study / "w" / charge
        for i in range(1, args.count + 1):
            path, = (dest / "inputs").glob(f"NanoV9MCPostVFP_{i}_*.npz")
            if args.action == "conditional":
                bounds = json.loads((args.study / "tails/support.json").read_text())["raw_bounds"]
                checkpoint = args.study.parent / "261204_flowPilot/train/model/flow.pt"
                make_cache(dest, dest, i, bounds, args.device, checkpoint=checkpoint)
            elif args.action == "splines":
                spline_hist(path, dest, helpers)
            elif args.action == "verify":
                audit.append(verify_nominal(path, dest, cvh, smear))
            else:
                make_hist(path, dest)
            print(f"Finished {args.action} on {charge} file {i}", flush=True)
    if args.action == "verify":
        write_json(args.study / "w" / ("fold_nominal_check_" + args.charge + ".json"), audit)


if __name__ == "__main__":
    main()
