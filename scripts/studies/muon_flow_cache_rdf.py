"""Check a per-Nano-file muon flow cache in an RDF event loop.

The MuonWeights tree contains original entry and muon indices, event IDs and a
fixed float[72] weight branch. The timed loop computes the sum for each mode
and the first mode's muon-pT histogram. An independent uproot pass must agree
including underflow and overflow. Use --threads 1 and a production thread count
on the same input before comparing with other inference strategies.
"""
import argparse
import json
from pathlib import Path
from time import perf_counter
import uuid

import awkward as ak
import numpy as np
import ROOT
import uproot


# Offsets and weights are read-only. Each worker updates its own accumulator.
# The pT axis is 0..100 GeV in 2 GeV bins plus underflow and overflow.
REDUCER = r"""
#include <ROOT/RDataFrame.hxx>
#include <ROOT/RVec.hxx>
#include <array>
#include <algorithm>
#include <cmath>
#include <cstdint>
#include <vector>
namespace muon_flow_cache {
using ROOT::VecOps::RVec;
using u64 = ULong64_t;
using u32 = std::uint32_t;
struct EventWeights {
    const u64 first, stop;
    const u64* offsets;
    const u32 *index, *run, *lumi;
    const u64* event;
    const float* weight;

    EventWeights(u64 begin, u64 end, const RVec<u64>& off, const RVec<u32>& idx,
                 const RVec<u32>& r, const RVec<u32>& l, const RVec<u64>& e,
                 const RVec<float>& w)
        : first(begin), stop(end), offsets(off.data()), index(idx.data()),
          run(r.data()), lumi(l.data()), event(e.data()), weight(w.data()) {}

    RVec<double> operator()(ULong64_t entry, UInt_t r, UInt_t l, ULong64_t e,
                            const RVec<size_t>& muons) const {
        if (entry < first || entry >= stop) throw std::out_of_range("cache entry outside coverage");
        RVec<double> out(72, 1.);
        const auto begin = offsets[entry-first], end = offsets[entry-first+1];
        for (const auto mu : muons) {
            const auto found = std::lower_bound(index+begin, index+end, mu);
            if (found == index+end || *found != mu)
                throw std::out_of_range("missing selected muon at entry " + std::to_string(entry));
            const auto k = found - index;
            if (r != run[k] || l != lumi[k] || e != event[k])
                throw std::runtime_error("mismatched event ID in flow cache");
            for (size_t v = 0; v < 72; ++v) out[v] *= weight[72*k+v];
        }
        return out;
    }
};
struct Counts {
    unsigned long long events = 0, muons = 0;
    std::array<double, 72> sum{};
    std::array<double, 52> pt{};
};
Counts reduce(ROOT::RDF::RNode df, u64 first, u64 stop,
              const RVec<u64>& offsets, const RVec<u32>& index,
              const RVec<u32>& run, const RVec<u32>& lumi, const RVec<u64>& evt,
              const RVec<float>& weights) {
    std::vector<Counts> slots(df.GetNSlots());
    auto in_range = [=](ULong64_t entry) {return entry >= first && entry < stop;};
    df.Filter(in_range, {"rdfentry_"}).ForeachSlot(
        [&](unsigned slot, ULong64_t entry, UInt_t r, UInt_t l, ULong64_t e,
            const RVec<float>& muPt) {
            auto& result = slots[slot];
            ++result.events;
            for (auto k = offsets[entry - first]; k < offsets[entry - first + 1]; ++k) {
                if (run[k] != r || lumi[k] != l || evt[k] != e || index[k] >= muPt.size())
                    throw std::runtime_error("cache event ID or muon index mismatch at entry "
                                             + std::to_string(entry));
                const auto pt = muPt[index[k]];
                if (!std::isfinite(pt))
                    throw std::runtime_error("nonfinite source muon pT");
                const auto bin = pt < 0.f ? 0 : pt >= 100.f ? 51 : 1 + int(pt / 2.f);
                result.pt[bin] += weights[72*k];
                for (size_t v = 0; v < 72; ++v) result.sum[v] += weights[72*k + v];
                ++result.muons;
            }
        }, {"rdfentry_", "run", "luminosityBlock", "event", "Muon_pt"});
    Counts total;
    for (const auto& s : slots) {
        total.events += s.events;
        total.muons += s.muons;
        for (size_t i=0; i<72; ++i) total.sum[i] += s.sum[i];
        for (size_t i=0; i<52; ++i) total.pt[i] += s.pt[i];
    }
    return total;
}
}
"""


def load_cache(cache, source):
    with uproot.open(source) as f:
        source_uuid = f.file.uuid
        n_events = f["Events"].num_entries
    with uproot.open(cache) as f:
        meta = json.loads(str(f["Meta"]))
        if uuid.UUID(str(meta["source_uuid"]).strip("{}")) != source_uuid or meta["source_entries"] != n_events:
            raise ValueError("Source UUID or entry count differs from the cache metadata")
        rows = f["MuonWeights"].arrays(library="np")
    start = meta.get("entry_start", 0)
    stop = meta.get("entry_stop", n_events)
    if not 0 <= start <= stop <= n_events:
        raise ValueError("Invalid processed entry interval")
    entry, index, weights = (rows[k] for k in ("entry", "muon_index", "weight"))
    if not len(entry) or weights.shape != (len(entry), 72):
        raise ValueError("Expected a nonempty validation sample with 72 resolution variations")
    if entry.min() < start or entry.max() >= stop:
        raise ValueError("Cache row outside declared input entry interval")
    if not np.isfinite(weights).all() or (weights <= 0).any():
        raise ValueError("Nonfinite or nonpositive cached weight")
    order = np.lexsort((index, entry))
    if not np.array_equal(order, np.arange(len(entry))):
        rows = {key: val[order] for key, val in rows.items()}
        entry, index = rows["entry"], rows["muon_index"]
    if ((entry[1:] == entry[:-1]) & (index[1:] == index[:-1])).any():
        raise ValueError("Duplicate (entry, muon index) in cache")
    n_rows = np.bincount((entry - start).astype(np.int64), minlength=stop - start)
    offsets = np.empty(len(n_rows) + 1, dtype=np.uint64)
    offsets[0] = 0
    np.cumsum(n_rows, out=offsets[1:])
    return rows, offsets, start, stop, n_events


class FlowWeightCache:
    """An immutable per-source indexed cache; keep this object alive until RDF finishes."""

    def __init__(self, cache_path, source_path):
        self.rows, offsets, self.start, self.stop, self.n_events = load_cache(cache_path, source_path)
        self.loaded_at = perf_counter()
        if not hasattr(ROOT, "muon_flow_cache") and not ROOT.gInterpreter.Declare(REDUCER):
            raise RuntimeError("Could not compile the cache reader")
        self.arrays = [offsets] + [np.ascontiguousarray(self.rows[k]).ravel() for k in
                                    ("muon_index", "run", "lumi", "event", "weight")]
        self.views = [ROOT.VecOps.AsRVec(arr) for arr in self.arrays]
        self.evaluator = ROOT.muon_flow_cache.EventWeights(self.start, self.stop, *self.views)

    def define_event_weights(self, df, mask_column, output="flow_cache_weights"):
        """Attach the product of weights of muons selected by an original Muon mask."""
        indices = output + "_muon_indices"
        df = df.Define(indices, f"ROOT::VecOps::Nonzero({mask_column})")
        return df.Define(output, self.evaluator, ["rdfentry_", "run", "luminosityBlock", "event", indices])


def reference_histogram(source, rows, start, stop):
    histogram = np.zeros(52)
    with uproot.open(source) as f:
        tree = f["Events"]
        for begin in range(start, stop, 32768):
            end = min(stop, begin + 32768)
            lo, hi = np.searchsorted(rows["entry"], [begin, end])
            if lo == hi:
                continue
            pts = tree["Muon_pt"].array(entry_start=begin, entry_stop=end)
            entries = rows["entry"][lo:hi].astype(np.int64) - begin
            indices = rows["muon_index"][lo:hi].astype(np.int64)
            pts = ak.to_numpy(pts[entries, indices])
            bins = np.searchsorted(np.arange(0, 102, 2), pts, side="right")
            histogram += np.bincount(bins, weights=rows["weight"][lo:hi, 0], minlength=52)
    return histogram


def validate(source, cache, threads):
    t0 = perf_counter()
    if threads > 1:
        ROOT.EnableImplicitMT(threads)
    reader = FlowWeightCache(cache, source)
    rows, start, stop, n_events = reader.rows, reader.start, reader.stop, reader.n_events
    t_loaded = reader.loaded_at
    df = ROOT.RDataFrame("Events", source)
    t_ready = perf_counter()
    result = ROOT.muon_flow_cache.reduce(ROOT.RDF.AsRNode(df), start, stop, *reader.views)
    t_rdf = perf_counter()
    if result.events != stop - start or result.muons != len(rows["entry"]):
        raise ValueError("RDF processed a different number of events or cached muons")
    sums = np.asarray(list(result.sum))
    histogram = np.asarray(list(result.pt))
    ref_sum = rows["weight"].sum(axis=0, dtype=np.float64)
    ref_pt = reference_histogram(source, rows, start, stop)
    np.testing.assert_allclose(sums, ref_sum, rtol=1e-10, atol=1e-10)
    np.testing.assert_allclose(histogram, ref_pt, rtol=1e-10, atol=1e-10)
    return dict(source=source, cache=cache, threads=threads, source_entries=n_events,
                entry_start=start, entry_stop=stop, events=int(result.events), cached_muons=int(result.muons),
                cache_bytes=Path(cache).stat().st_size, cache_load_seconds=t_loaded-t0,
                rdf_setup_seconds=t_ready-t_loaded, rdf_loop_seconds=t_rdf-t_ready,
                reference_seconds=perf_counter()-t_rdf, weight_sums=sums.tolist(),
                max_abs_sum_difference=float(np.max(np.abs(sums-ref_sum))),
                max_abs_hist_difference=float(np.max(np.abs(histogram-ref_pt))),
                first_mode_muon_pt_0_to_100GeV_bins_of_2_with_flow=histogram.tolist())


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--source", required=True)
    parser.add_argument("--cache", required=True)
    parser.add_argument("--threads", type=int, default=1)
    parser.add_argument("--json", type=Path)
    args = parser.parse_args()
    if args.threads < 1:
        parser.error("--threads must be positive")
    report = validate(args.source, args.cache, args.threads)
    output = json.dumps(report, indent=2)
    print(output)
    if args.json:
        args.json.write_text(output + "\n")
