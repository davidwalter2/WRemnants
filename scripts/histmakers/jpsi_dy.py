"""Select prompt-trigger J/psi-window DY candidates in unskimmed NanoV9 MC.

Mirrors scripts/histmakers/upsilon_dy.py for the J/psi mass window (2.9-3.3 GeV)
and HLT_Dimuon20_Jpsi selection with |Muon_dxybs| < 0.05 cm.
"""

import argparse
import json
from pathlib import Path

import numpy as np
import uproot

from wremnants.upsilon_dy_samples import BASE, SAMPLES, discover

REPO = Path(__file__).resolve().parents[2]
RECO = ("cat", "pt", "y", "mass", "costheta", "phi", "maxAbsDxybs")
KEY = ("run", "luminosityBlock", "event")


def select_dy_candidates(df, max_dxybs=0.05):
    """Apply the TkAlJpsiMuMu ALCARECO proxy and common J/psi analysis selection."""
    import ROOT

    ROOT.gInterpreter.AddIncludePath(str(REPO / "wremnants/production/include"))
    if not ROOT.gInterpreter.Declare(
        r"""
        #ifndef WREMNANTS_JPSI_SELECT_DY
        #define WREMNANTS_JPSI_SELECT_DY
        #include "jpsi_unfolding.hpp"
        #include <array>
        namespace jpsi {
        template<class P, class Q, class B, class M>
        Candidate selectDY(const P &pt, const P &eta, const P &phi, const Q &q,
                           const P &dxybs, const B &hp, const M &good,
                           bool hltDimuon20, double maxAbsDxybs) {
            // Mirror TkAlJpsiMuMu AlignmentTwoBodyDecayTrackSelector:
            // tight muons (global & tracker), |eta|<2.5, pT>0.8 GeV, no isolation cut,
            // raw dimuon mass 2.7--3.4 GeV, highest-pT opposite-sign pair.
            int first = -1, second = -1;
            double bestPt = -1.0;
            for (size_t i = 0; i < pt.size(); ++i) {
                if (!good[i]) continue;
                for (size_t j = i + 1; j < pt.size(); ++j) {
                    if (!good[j] || q[i] * q[j] != -1) continue;
                    const auto pair = wrem::PtEtaPhiMVector(pt[i], eta[i], phi[i], muonMass)
                                    + wrem::PtEtaPhiMVector(pt[j], eta[j], phi[j], muonMass);
                    if (pair.M() > 2.7 && pair.M() < 3.4 && pair.Pt() > bestPt) {
                        first = int(i);
                        second = int(j);
                        bestPt = pair.Pt();
                    }
                }
            }
            if (first < 0) return {};
            std::array<float, 2> p{pt[first], pt[second]};
            std::array<float, 2> e{eta[first], eta[second]};
            std::array<float, 2> f{phi[first], phi[second]};
            std::array<float, 2> d{dxybs[first], dxybs[second]};
            std::array<int, 2> charge{q[first], q[second]};
            std::array<bool, 2> highp{bool(hp[first]), bool(hp[second])};
            auto candidate = select(p, e, f, charge, d, highp, hltDimuon20, maxAbsDxybs, true);
            if (candidate.cat) {
                candidate.plus = charge[0] > 0 ? first : second;
                candidate.minus = charge[0] < 0 ? first : second;
            }
            return candidate;
        }
        }
        #endif
    """
    ):
        raise RuntimeError("Unable to load DY J/psi dimuon selection")

    df = df.Filter("HLT_Dimuon20_Jpsi && nMuon >= 2")
    df = df.Define(
        "good",
        "Muon_pt > 0.8f && abs(Muon_eta) < 2.5f && Muon_isGlobal && Muon_isTracker",
    )
    df = df.Define(
        "cand",
        f"jpsi::selectDY(Muon_pt, Muon_eta, Muon_phi, Muon_charge, Muon_dxybs, "
        f"Muon_highPurity, good, HLT_Dimuon20_Jpsi, {max_dxybs:.6g})",
    ).Filter("cand.cat > 0")
    return df


def scan(args):
    import ROOT
    from wremnants.upsilon_systematics import define_event_weights

    files = discover(args.sample, args.base)
    if not 0 <= args.shard < args.shards <= len(files):
        raise ValueError("Require 0 <= shard < shards <= input file count")
    files = files[args.shard :: args.shards]

    ROOT.EnableImplicitMT(args.threads)
    df = ROOT.RDataFrame("Events", files).Define("sign", "std::copysign(1., genWeight)")
    entries = df.Count()
    denominator = df.Sum("sign")

    df = select_dy_candidates(df, max_dxybs=args.max_dxybs)
    for key in RECO:
        df = df.Define(key, f"cand.{key}")

    df, variation_names = define_event_weights(df, args.sample)
    columns = [*KEY, *RECO, "sign", "prefireNom", "systWeights"]
    rows = df.Count()

    args.outdir.mkdir(parents=True, exist_ok=True)
    path = args.outdir / f"{args.sample}_raw_{args.shard:03d}of{args.shards:03d}.root"
    tmp = path.with_suffix(".part.root")
    df.Snapshot("Events", str(tmp), columns)
    with ROOT.TFile.Open(str(tmp), "UPDATE") as out:
        meta = dict(
            sample=args.sample,
            files=files,
            xsec_pb=SAMPLES[args.sample]["xsec"],
            max_abs_dxybs_cm=args.max_dxybs,
            entries=int(entries.GetValue()),
            sum_weight_signs=float(denominator.GetValue()),
            rows=int(rows.GetValue()),
            syst_weight_names=variation_names,
        )
        out.WriteObject(ROOT.TObjString(json.dumps(meta)), "metadata")
    tmp.replace(path)
    print(path, meta["entries"], meta["rows"], flush=True)


def normalize(args):
    expected = discover(args.sample, args.base)
    raw = sorted(args.outdir.glob(f"{args.sample}_raw_*of*.root"))
    if not raw:
        raise FileNotFoundError(f"No raw shards for {args.sample} in {args.outdir}")
    seen = []
    denom = 0.0
    entries = 0
    xsec = SAMPLES[args.sample]["xsec"]
    syst_names = None
    metas = []
    for path in raw:
        with uproot.open(path) as f:
            meta = json.loads(str(f["metadata"]))
        metas.append((path, meta))
        seen.extend(meta["files"])
        denom += meta["sum_weight_signs"]
        entries += meta["entries"]
        if syst_names is None:
            syst_names = meta["syst_weight_names"]
        elif syst_names != meta["syst_weight_names"]:
            raise ValueError("Mismatched systematic weight names across shards")
    if sorted(seen) != sorted(expected):
        raise ValueError(
            f"Incomplete file coverage for {args.sample}: got {len(seen)} vs expected {len(expected)}"
        )
    pb_per_sign = xsec / denom

    out_path = args.outdir / f"{args.sample}_000of001.root"
    tmp = out_path.with_suffix(".part.root")
    arrays = {k: [] for k in (*KEY, *RECO, "weight", "prefireNom", "systWeights")}
    total_rows = 0
    for path, meta in metas:
        if meta["rows"] == 0:
            continue
        with uproot.open(path) as f:
            a = f["Events"].arrays(
                [*KEY, *RECO, "sign", "prefireNom", "systWeights"], library="np"
            )
        n = len(a["sign"])
        total_rows += n
        for k in (*KEY, *RECO, "prefireNom"):
            arrays[k].append(a[k])
        sw = a["systWeights"]
        if sw.dtype == object:
            sw = np.vstack(sw).astype(np.float32) if len(sw) else np.empty((0, len(syst_names)), dtype=np.float32)
        else:
            sw = np.asarray(sw, dtype=np.float32)
        arrays["systWeights"].append(sw)
        arrays["weight"].append(a["sign"].astype(np.float64) * pb_per_sign)

    if total_rows == 0:
        raise RuntimeError(f"Zero selected DY events for {args.sample}")

    merged = {
        k: np.concatenate(v, axis=0) for k, v in arrays.items()
    }
    import ROOT

    with uproot.recreate(tmp) as f:
        f["Events"] = merged
    with ROOT.TFile.Open(str(tmp), "UPDATE") as f:
        meta = dict(
            sample=args.sample,
            nfiles=len(expected),
            entries=entries,
            sum_weight_signs=denom,
            xsec_pb=xsec,
            pb_per_sign=pb_per_sign,
            rows=total_rows,
            total_selected_pb=float(np.sum(merged["weight"] * merged["prefireNom"])),
            syst_weight_names=syst_names,
        )
        f.WriteObject(ROOT.TObjString(json.dumps(meta)), "metadata")
    tmp.replace(out_path)
    print(
        f"Normalized {args.sample}: {total_rows} rows, {meta['total_selected_pb']:.4f} pb -> {out_path}",
        flush=True,
    )


def main():
    p = argparse.ArgumentParser(description=__doc__)
    sub = p.add_subparsers(dest="stage", required=True)
    for name in ("scan", "normalize"):
        sp = sub.add_parser(name)
        sp.add_argument("sample", choices=("dy2to10",))
        sp.add_argument("outdir", type=Path)
        sp.add_argument("--base", type=Path, default=BASE)
        if name == "scan":
            sp.add_argument("--shards", type=int, default=1)
            sp.add_argument("--shard", type=int, default=0)
            sp.add_argument("--threads", type=int, default=1)
            sp.add_argument("--max-dxybs", type=float, default=0.05)
    args = p.parse_args()
    if args.stage == "scan":
        scan(args)
    else:
        normalize(args)


if __name__ == "__main__":
    main()
