"""Measure paired ONNX and cached-flow resolution weights on one held-out Z Nano file.

--onnx-output separately evaluates all matched muon rows with the production helper.
--timings measures identical object-level Z cuts and checksum actions in RDF,
with one warm-up followed by alternating timed passes. Sidecar preload, model
construction and warm-up are reported separately from the event-loop timing.
"""

import argparse
import json
from pathlib import Path
from time import perf_counter
from types import SimpleNamespace

import numpy as np
import ROOT

from muon_flow_resolution_inputs import muon_graph, save_onnx
from wremnants.production import muon_calibration as cal


def selected_graph(source, cvh, smear):
    df, matched = muon_graph(source, cvh, smear)
    df = df.Define("object15", "flowObj && Muon_correctedPt > 15")
    df = df.Filter("Sum(object15) == 2")
    df = df.Define("pair", f"{matched} && object15").Filter("Sum(pair) == 2")
    df = df.Define("pairPt", "Muon_correctedPt[pair]").Define("pairEta", "Muon_correctedEta[pair]")
    df = df.Define("pairPhi", "Muon_correctedPhi[pair]").Define("pairCharge", "Muon_correctedCharge[pair]")
    df = df.Filter("pairCharge[0]*pairCharge[1] < 0 && All(pairPt > 26 && pairPt < 60)")
    df = df.Define("pairMass", "ROOT::Math::PtEtaPhiMVector p0(pairPt[0],pairEta[0],pairPhi[0],0.105658),"
                   " p1(pairPt[1],pairEta[1],pairPhi[1],0.105658); return (p0 + p1).mass();")
    return df.Filter("pairMass > 60 && pairMass < 120")


def time_loop(df):
    start = perf_counter()
    count = df.Count()
    total = df.Sum("checksum")
    checksum = float(total.GetValue())
    return dict(seconds=perf_counter() - start, events=int(count.GetValue()), checksum=checksum)


def benchmark(source, cache, cvh, smear, onnx, repeats):
    from muon_flow_cache_rdf import FlowWeightCache

    start = perf_counter()
    reader = FlowWeightCache(str(cache), source)
    cache_setup = perf_counter() - start
    common = selected_graph(source, cvh, smear)
    cached = reader.define_event_weights(common, "pair")
    cached = cached.Define("checksum", "Sum(flow_cache_weights)")
    online = cal.define_matched_gen_muons_kinematics(common, "pair")
    online = cal._define_muon_source_for_onnx_helper(online, "pair")
    online = online.Define("unity", "1.0").Define("online", onnx,
             ["pairPt", "pairEta", "pairPhi", "pairCharge", "pair_genPt", "pair_genEta",
              "pair_genPhi", "pair_genCharge", "pair_muon_source", "unity"])
    online = online.Define("checksum", "return std::accumulate(online.data(), online.data()+72, 0.0);")
    nodes = {"onnx": online, "cache": cached}
    warmup = {name: time_loop(node) for name, node in nodes.items()}
    passes = {name: [] for name in nodes}
    for i in range(repeats):
        for name in (("cache", "onnx") if i % 2 == 0 else ("onnx", "cache")):
            result = time_loop(nodes[name])
            if result["events"] != warmup["onnx"]["events"] or not np.isclose(
                    result["checksum"], warmup[name]["checksum"], atol=1e-7, rtol=1e-12):
                raise ValueError("Repeated RDF pass changed selection or weights")
            passes[name].append(result["seconds"])
    return dict(source=source, cache=str(cache), cache_bytes=cache.stat().st_size,
                cache_load_seconds=reader.loaded_at - start, cache_setup_seconds=cache_setup,
                warmup=warmup, event_loop_seconds=passes,
                median_seconds={k: float(np.median(v)) for k, v in passes.items()})


def reference_checksum(inputs, weights):
    """Independent fixed-row check on both RDF event products and selection."""
    from muon_flow_cache_closure import accepted, dimuon_mass, pair_indices

    columns = {k: inputs[k] for k in ("entry", "n_object_pt15", "object_mask", "charge", "pt", "eta", "phi")}
    pairs = pair_indices(columns)
    pt, eta, phi = (columns[k][pairs].astype(float) for k in ("pt", "eta", "phi"))
    pairs = pairs[accepted(pt, dimuon_mass(pt, eta, phi))]
    products = weights[pairs[:, 0]].astype(float) * weights[pairs[:, 1]]
    return dict(events=len(pairs), checksum=float(products.sum()))


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--inputs", required=True, type=Path)
    parser.add_argument("--onnx-output", type=Path)
    parser.add_argument("--cache", type=Path)
    parser.add_argument("--onnx-reference", type=Path, help="check timed products against saved per-muon ONNX rows")
    parser.add_argument("--timings", type=Path)
    parser.add_argument("--repeats", type=int, default=3)
    parser.add_argument("--threads", type=int, default=4)
    args = parser.parse_args()
    if (not args.onnx_output and not args.timings) or bool(args.timings) != bool(args.cache):
        parser.error("Provide --onnx-output and/or both --timings and --cache")
    if args.threads < 1 or args.repeats < 1:
        parser.error("Threads and repeats must be positive")
    if args.threads > 1:
        ROOT.EnableImplicitMT(args.threads)
    with np.load(args.inputs) as inputs:
        source = str(inputs["source_path"])
        start = perf_counter()
        smear, onnx = cal.make_muon_smearing_helpers(scale_var_method="onnxReweight")
        onnx_setup = perf_counter() - start
        if args.onnx_output:
            save_onnx(inputs, onnx, args.onnx_output)
        if args.timings:
            cvh, _, _ = cal.make_muon_calibration_helpers(SimpleNamespace(muonCorrMC="idealMC_lbltruth"))
            report = benchmark(source, args.cache, cvh, smear, onnx, args.repeats)
            report.update(threads=args.threads, resolution_helper_setup_seconds=onnx_setup)
            import uproot
            with uproot.open(args.cache) as f:
                refs = {"cache": reference_checksum(inputs, f["MuonWeights"]["weight"].array(library="np"))}
            if args.onnx_reference:
                with np.load(args.onnx_reference) as f:
                    for k in ("source_uuid", "entry", "muon_index"):
                        np.testing.assert_array_equal(inputs[k], f[k])
                    refs["onnx"] = reference_checksum(inputs, f["weights"])
            for mode, ref in refs.items():
                if ref["events"] != report["warmup"][mode]["events"]:
                    raise ValueError(f"{mode}: selected-event count differs from row reference")
                # ONNX per-muon rows were deliberately serialized to float32.
                np.testing.assert_allclose(ref["checksum"], report["warmup"][mode]["checksum"], rtol=1e-7)
            report["independent_row_reference"] = refs
            args.timings.write_text(json.dumps(report, indent=2) + "\n")
            print(json.dumps(report, indent=2))


if __name__ == "__main__":
    main()
