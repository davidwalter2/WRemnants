"""Select standard-muon Upsilon candidates in unskimmed v9 background MC.

The scan stage retains generator signs and the large-pT-scale variation for
10–50 GeV. The normalize stage verifies full file coverage before publishing
compact Events trees with separate physical-sample normalizations in pb. The
production PDF remains central. Prefiring and DY shape variations accompany
the original pre-prefiring signed weight.
"""

import argparse
import hashlib
import json
import math
from pathlib import Path

import numpy as np
import uproot

from wremnants.upsilon_dy_samples import BASE, PHOTON_PAIRS, SAMPLES, discover

REPO = Path(__file__).resolve().parents[2]
RECO = ("cat", "pt", "y", "mass", "costheta", "phi")
KEY = ("run", "luminosityBlock", "event")
DY_SLICES = ("dy2to10", "dy10to50")
DY_LHE = ("massVlhe", "ptVlhe", "yVlhe", "cosThetaCSlhe",
          "incomingId1lhe", "incomingId2lhe", "outgoingQuarkMaskLhe")
PHOTON_VERSION = "hard-muon-v1_pt16_abseta2p5"


def sample_files(args):
    files = json.loads(args.manifest.read_text())[args.sample] if args.manifest else discover(args.sample, args.base)
    if not files or len(set(files)) != len(files):
        raise ValueError(f"Empty or duplicate file list for {args.sample}")
    return files


def select_dy_candidates(df, barrel_only_absy=None, *, require_high_purity=True):
    """Select the ALCARECO proxy and expose the two original Muon collection indices."""
    import ROOT

    ROOT.gInterpreter.AddIncludePath(str(REPO / "wremnants/production/include"))
    if not ROOT.gInterpreter.Declare(r"""
        #ifndef WREMNANTS_UPSILON_SELECT_DY
        #define WREMNANTS_UPSILON_SELECT_DY
        #include "upsilon_unfolding.hpp"
        #include <array>
        namespace upsilon {
        template<class P, class Q, class M>
        Candidate selectDY(const P &pt, const P &eta, const P &phi, const Q &q,
                           const M &good, bool barrel, bool high, double barrelMaxY) {
            // Mirror AlignmentTwoBodyDecayTrackSelector: preselect the highest-
            // pT OS pair in the ALCARECO 8.5--11.4 GeV window, then route the
            // selected pair through the same analysis selection as the data.
            int first=-1, second=-1;
            double bestPt=-1.;
            for (size_t i=0; i<pt.size(); ++i) {
                if (!good[i]) continue;
                for (size_t j=i+1; j<pt.size(); ++j) {
                    if (!good[j] || q[i]*q[j]!=-1) continue;
                    const auto pair=wrem::PtEtaPhiMVector(pt[i],eta[i],phi[i],0.105)
                                   +wrem::PtEtaPhiMVector(pt[j],eta[j],phi[j],0.105);
                    if (pair.M()>8.5 && pair.M()<11.4 && pair.Pt()>bestPt) {
                        first=i; second=j; bestPt=pair.Pt();
                    }
                }
            }
            if (first<0) return {};
            std::array<float,2> p{pt[first],pt[second]}, e{eta[first],eta[second]}, f{phi[first],phi[second]};
            std::array<int,2> charge{q[first],q[second]};
            auto candidate = select(p,e,f,charge,barrel,high,barrelMaxY);
            if (candidate.cat) {
                candidate.plus = charge[0] > 0 ? first : second;
                candidate.minus = charge[0] < 0 ? first : second;
            }
            return candidate;
        }
        }
        #endif
    """):
        raise RuntimeError("Unable to load DY dimuon selection")
    df = df.Filter("HLT_Dimuon8_Upsilon_Barrel || HLT_Dimuon13_Upsilon")
    # MuOnia and Y MC retain the upstream AlignmentTrackSelector parameter set
    # 938f72d01efe8f2624fa10ca17951b82, TwoBodyDecaySelector
    # ce5a464b71a2f166ffce935d26fe03e4.
    # The AlCaReco production requires detector isoR03 < 0.3. The v9 table
    # stores the track contribution divided by tuneP pT. Multiplication by
    # tunepRelPt restores its normalization to muon pT. Calorimeter deposits,
    # global-track quality and the exact numberOfMatches are unavailable.
    df = df.Filter("nMuon >= 2").Define(
        "good",
        "Muon_pt > 3.f && abs(Muon_eta) < 2.5f && Muon_isGlobal && Muon_isTracker"
        " && Muon_nStations >= 1 && Muon_tkRelIso*Muon_tunepRelPt < 0.3f",
    )
    df = df.Define(
        "cand",
        "upsilon::selectDY(Muon_pt,Muon_eta,Muon_phi,Muon_charge,good,"
        f"HLT_Dimuon8_Upsilon_Barrel,HLT_Dimuon13_Upsilon,{barrel_only_absy or 1.25})",
    ).Filter("cand.cat==1" if barrel_only_absy is not None else "cand.cat>0")
    if require_high_purity:
        # The real ALCARECO chooses the pair before the offline quality cut.
        df = df.Filter("Muon_highPurity[cand.plus] && Muon_highPurity[cand.minus]")
    return df


def scan(args):
    import ROOT

    if args.barrel_only_absy is not None and not 0 < args.barrel_only_absy <= 1.4:
        raise ValueError("Barrel rapidity bound must be in (0,1.4]")

    files = sample_files(args)
    if not 0 <= args.shard < args.shards <= len(files):
        raise ValueError("Require 0 <= shard < shards <= input file count")
    files = files[args.shard :: args.shards]
    ROOT.EnableImplicitMT(args.threads)
    df = ROOT.RDataFrame("Events", files).Define("sign", "std::copysign(1.,genWeight)")
    entries = df.Count()
    denominator = df.Sum("sign")
    photon_sources = {*PHOTON_PAIRS, *PHOTON_PAIRS.values()}
    photon_stitch = args.photon_stitch or (args.all_stitched and args.sample in photon_sources)
    if args.sample in PHOTON_PAIRS and not photon_stitch:
        raise ValueError(f"{args.sample} overlaps the filtered mW sample; use --photon-stitch")
    partition = {}
    if photon_stitch:
        if args.sample not in photon_sources:
            raise ValueError(f"No photon stitching pair for {args.sample}")
        ROOT.gInterpreter.AddIncludePath(str(REPO / "wremnants/production/include"))
        if not ROOT.gInterpreter.Declare('#include "upsilonPhotonStitch.hpp"'):
            raise RuntimeError("Could not load the photon phase-space classifier")
        charged = "true" if args.sample.startswith("QGToWQ") else "false"
        df = df.Define("inPhotonInterior", "upsilon::photonInterior(GenPart_pdgId,GenPart_statusFlags,"
                       f"GenPart_status,GenPart_pt,GenPart_eta,{charged})")
        high = df.Filter("inPhotonInterior")
        high_count, high_sum = high.Count(), high.Sum("sign")
        inclusive = args.sample in PHOTON_PAIRS
        df = df.Filter("!inPhotonInterior") if inclusive else high
        partition.update(photon_partition="inclusive_complement" if inclusive else "filtered_interior",
                         photon_partition_version=PHOTON_VERSION)
    df = select_dy_candidates(df, args.barrel_only_absy)
    for key in RECO:
        df = df.Define(key, f"cand.{key}")
    lhe_columns = []
    if args.sample in DY_SLICES:
        # The LHE outgoing lepton pair defines the hard scale before PHOTOS.
        # Read the QCD legs from the same record to retain the partonic channel.
        if not ROOT.gInterpreter.Declare(r"""
            #include <stdexcept>
            namespace upsilon {
            struct DYHardProcess {
                double massVlhe, ptVlhe, yVlhe, cosThetaCSlhe;
                int incomingId1lhe, incomingId2lhe, outgoingQuarkMaskLhe;
            };
            template<class I, class S, class V>
            DYHardProcess dyHardProcess(const I &id, const S &status, const V &pt,
                                        const V &eta, const V &phi, const V &mass) {
                int minus=-1, plus=-1, nMinus=0, nPlus=0, nIncoming=0, mask=0;
                std::array<int,2> incoming{};
                for (size_t i=0; i<id.size(); ++i) {
                    if (status[i]==-1) {
                        if (nIncoming < 2) incoming[nIncoming] = id[i];
                        ++nIncoming;
                    }
                    if (status[i]!=1) continue;
                    if (id[i]==13) { minus=i; ++nMinus; }
                    if (id[i]==-13) { plus=i; ++nPlus; }
                    if (std::abs(id[i])>=1 && std::abs(id[i])<=6)
                        mask |= 1 << (std::abs(id[i])-1);
                }
                if (nMinus!=1 || nPlus!=1 || nIncoming!=2)
                    throw std::runtime_error("Ambiguous LHE dimuon pair or incoming partons");
                auto mu = [&](int i){ return wrem::PtEtaPhiMVector(pt[i],eta[i],phi[i],mass[i]); };
                const auto m = mu(minus), p = mu(plus);
                const auto v = wrem::PxPyPzEVector(m) + wrem::PxPyPzEVector(p);
                if (!(v.M()>0) || !std::isfinite(v.M()))
                    throw std::runtime_error("Invalid hard DY mass");
                return {v.M(),v.Pt(),v.Rapidity(),wrem::csSineCosThetaPhi(p,m).costheta,
                        incoming[0],incoming[1],mask};
            }
            }
        """):
            raise RuntimeError("Could not load DY hard-process kinematics")
        df = df.Define("dyHard", "upsilon::dyHardProcess(LHEPart_pdgId,LHEPart_status,LHEPart_pt,"
                                 "LHEPart_eta,LHEPart_phi,LHEPart_mass)")
        for key in DY_LHE:
            df = df.Define(key, "dyHard." + key)
        lhe_columns = list(DY_LHE)
    # WRemnants --largePtScales uses this branch for the official 10–50 sample.
    # The 2–10 sample has large-pT scales already at generation.
    df = df.Define(
        "raw_weight",
        "sign*MEParamWeightAltSet3.at(0)" if args.sample == "dy10to50" else "sign",
    )
    extra = []
    syst_names = []
    if not args.nominal_only:
        from wremnants.upsilon_systematics import define_event_weights
        df, syst_names = define_event_weights(df, args.sample, mapped_muon=args.mapped_prefiring)
        extra = ["prefireNom", "systWeights"]
    rawdir = args.outdir / "dyraw_alca"
    rawdir.mkdir(parents=True, exist_ok=True)
    path = rawdir / f"{args.sample}_{args.shard:03d}of{args.shards:03d}.root"
    temp = path.with_suffix(".part.root")
    count = df.Count()
    df.Snapshot("Events", str(temp), [*KEY, *RECO, *lhe_columns, "raw_weight", *extra])
    if photon_stitch:
        partition.update(photon_interior_count=int(high_count.GetValue()), photon_interior_sign_sum=float(high_sum.GetValue()))
    meta = dict(
        sample=args.sample,
        barrel_only_absy=args.barrel_only_absy,
        files=files,
        input_entries=int(entries.GetValue()),
        rows=int(count.GetValue()),
        alca_proxy="global tracker trackIsoR03<0.3; pt>3; highest-pT OS 8.5<M<11.4",
        require_high_purity=True,
        sign_sum=float(denominator.GetValue()),
        syst_weight_names=list(syst_names),
        dy_hard_process_columns=lhe_columns,
        **partition,
    )
    if args.mapped_prefiring:
        meta["muon_prefiring"] = "2016PostVFP_mW_all_loose_Kalman"
    with ROOT.TFile.Open(str(temp), "UPDATE") as out:
        out.WriteObject(ROOT.TObjString(json.dumps(meta)), "metadata")
    temp.replace(path)
    print(path, meta["input_entries"], meta["rows"], meta["sign_sum"], flush=True)


def normalize(args):
    expected = sorted(sample_files(args))
    paths = sorted(
        p
        for p in (args.outdir / "dyraw_alca").glob(args.sample + "_*of*.root")
        if not p.name.endswith(".part.root")
    )
    all_files, meta = [], []
    for path in paths:
        with uproot.open(path, handler=uproot.source.file.MemmapSource) as src:
            m = json.loads(str(src["metadata"]))
            if m["sample"] != args.sample or src["Events"].num_entries != m["rows"]:
                raise ValueError(f"Inconsistent raw metadata in {path}")
            meta.append(m)
            all_files.extend(m["files"])
    if sorted(all_files) != expected:
        raise ValueError(
            f"DY inventory mismatch on {args.sample}: {len(all_files)} scanned, {len(expected)} expected"
        )
    if len({m.get("barrel_only_absy") for m in meta}) != 1:
        raise ValueError("Inconsistent barrel selection across DY shards")
    if len({m.get("require_high_purity", False) for m in meta}) != 1:
        raise ValueError("Inconsistent high-purity selection across DY shards")
    labels = meta[0].get("syst_weight_names", [])
    if any(m.get("syst_weight_names", []) != labels for m in meta):
        raise ValueError(f"Inconsistent systematic variations for {args.sample}")
    if len({m.get("muon_prefiring") for m in meta}) != 1:
        raise ValueError(f"Inconsistent muon prefiring across shards for {args.sample}")
    lhe = meta[0].get("dy_hard_process_columns", [])
    if any(m.get("dy_hard_process_columns", []) != lhe for m in meta):
        raise ValueError(f"Inconsistent hard-process columns for {args.sample}")
    vp = None
    vp_metadata = {}
    if args.dyVacuumPolarization is not None:
        from wremnants.vacuum_polarization import DEFAULT_TABLE, load_vacuum_polarization

        if args.sample not in DY_SLICES or "massVlhe" not in lhe:
            raise ValueError("DY vacuum polarization requires a low-mass dimuon DY scan with massVlhe")
        table_path = Path(DEFAULT_TABLE if args.dyVacuumPolarization is True else args.dyVacuumPolarization)
        vp = load_vacuum_polarization(table_path)
        vp_metadata = dict(table=str(table_path.resolve()), sha256=vp.sha256,
                           prescription="SCETLib timelike continuum pure-photon rate, normalized at mZ",
                           mass_column="massVlhe", denominator="uncorrected inclusive signed generator sum")
    partition_keys = ("photon_partition", "photon_partition_version")
    if any(len({m.get(k) for m in meta}) != 1 for k in partition_keys):
        raise ValueError(f"Inconsistent photon partition across {args.sample} shards")
    total = sum(m["sign_sum"] for m in meta)
    if not np.isfinite(total) or total <= 0:
        raise ValueError(f"Invalid signed denominator for {args.sample}: {total}")
    factor = SAMPLES[args.sample]["xsec"] / total
    report = dict(
        input_files=len(expected),
        input_entries=sum(m["input_entries"] for m in meta),
        rows=sum(m["rows"] for m in meta),
        xsec_pb=SAMPLES[args.sample]["xsec"],
        sign_sum=total,
        pb_per_signed_event=factor,
        include_largept_weight=args.sample == "dy10to50",
        sumw_pb=0.0,
        sumw2_pb2=0.0,
        barrel_pb=0.0,
        high_pb=0.0,
        negative_weights=0,
        syst_weight_names=labels,
    )
    if args.manifest:
        report["manifest_sha256"] = hashlib.sha256(args.manifest.read_bytes()).hexdigest()
    if meta[0].get("muon_prefiring"):
        report["muon_prefiring"] = meta[0]["muon_prefiring"]
    if vp is not None:
        report["vacuum_polarization"] = vp_metadata
        report["uncorrected_sumw_pb"] = 0.
    if meta[0].get("photon_partition"):
        report.update({key: meta[0][key] for key in partition_keys})
        n_high = sum(m["photon_interior_count"] for m in meta)
        sw_high = sum(m["photon_interior_sign_sum"] for m in meta)
        report["photon_interior_count"] = n_high
        report["photon_interior_sign_sum"] = sw_high
        report["photon_interior_xsec_pb"] = sw_high * factor
        # Covariance of a subset with its inclusive signed denominator. Each
        # preselection generator weight has magnitude one.
        fraction = sw_high / total
        report["photon_interior_staterr_pb"] = abs(factor) * np.sqrt(
            n_high * (1-fraction)**2 + (report["input_entries"] - n_high) * fraction**2)
    for raw, m in zip(paths, meta):
        path = args.outdir / raw.name
        temp = path.with_suffix(".part.root")
        with uproot.open(
            raw, handler=uproot.source.file.MemmapSource
        ) as src, uproot.recreate(temp) as out:
            t = src["Events"]
            names = [*KEY, *RECO, *lhe]
            extras = ["prefireNom", "systWeights"] if labels else []
            extra_types = {"prefireNom": "float64", "systWeights": np.dtype(("float32", (len(labels),)))} if labels else {}
            if vp is not None:
                extra_types.update(weight_uncorrected="float64", vacuumPolarizationWeight="float64")
            out.mktree(
                "Events",
                {
                    **{k: t[k].interpretation.numpy_dtype for k in names},
                    "weight": "float64",
                    **extra_types,
                },
            )
            for data in t.iterate(
                [*names, "raw_weight", *extras], step_size=25000, library="np"
            ):
                if labels and len(data["systWeights"]):
                    vs = np.stack(data["systWeights"])
                    if vs.shape != (len(vs), len(labels)) or not np.all(np.isfinite(vs)) or not np.isfinite(data["prefireNom"]).all():
                        raise ValueError(f"Invalid systematic weights in {raw}")
                    data["systWeights"] = vs
                w = data.pop("raw_weight") * factor
                if vp is not None:
                    correction = vp(data["massVlhe"])
                    report["uncorrected_sumw_pb"] += float(w.sum())
                    data["weight_uncorrected"] = w
                    data["vacuumPolarizationWeight"] = correction
                    w = w * correction
                if not np.isfinite(w).all():
                    raise ValueError(f"Nonfinite event weight in {raw}")
                out["Events"].extend({**data, "weight": w})
                report["sumw_pb"] += float(w.sum())
                report["sumw2_pb2"] += float(w @ w)
                report["barrel_pb"] += float(w[data["cat"] == 1].sum())
                report["high_pb"] += float(w[data["cat"] == 2].sum())
                report["negative_weights"] += int(np.count_nonzero(w < 0))
            out["metadata"] = json.dumps(
                {
                    **m,
                    "weight_unit": "pb",
                    "pb_per_signed_event": factor,
                    "nominal_pdf": "generator",
                    "high_pt_ratio": report["include_largept_weight"],
                    **({"vacuum_polarization": vp_metadata} if vp is not None else {}),
                }
            )
        temp.replace(path)
    output = args.outdir / f"{args.sample}_normalization.json"
    temp = output.with_suffix(".part.json")
    temp.write_text(json.dumps(report, indent=2) + "\n")
    temp.replace(output)
    print(report, flush=True)


def plan(args):
    """Freeze the file inventory and write one scan task per contiguous table row."""
    args.outdir.mkdir(exist_ok=True, parents=True)
    requested = (list(SAMPLES) if args.all_stitched else
                 [*PHOTON_PAIRS, *PHOTON_PAIRS.values()] if args.photon_stitch
                 else DY_SLICES if args.dy_only else [s for s in SAMPLES if s not in PHOTON_PAIRS])
    path = args.outdir / "manifest.json"
    if path.exists():
        manifest = json.loads(path.read_text())
        if set(manifest) != set(requested):
            raise ValueError(f"{path} has a different sample list. Use a new output directory for a new inventory.")
    else:
        manifest = {s: discover(s, args.base) for s in requested}
        with path.open("x") as fp:
            json.dump(manifest, fp)
            fp.write("\n")
    # Smaller DY shards limit the cost of reading the full eigenvector
    # tensor. Round-robin scheduling gives all physical samples an early pilot.
    counts = {s: max(1, math.ceil(len(v) / (24 if s.startswith("dy") else 45)))
              for s, v in manifest.items()}
    with (args.outdir / "shards.tsv").open("w") as fp:
        for i in range(max(counts.values())):
            for sample, n in counts.items():
                if i < n:
                    fp.write(f"{sample}\t{i}\t{n}\n")
    print(f"{len(manifest)} samples, {sum(map(len, manifest.values()))} files, {sum(counts.values())} scan jobs")


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    p = parser.add_subparsers(dest="command", required=True)
    planner = p.add_parser("plan", help="Write a frozen source manifest and a Slurm shard table")
    planner.add_argument("outdir", type=Path)
    planner.add_argument("--base", type=Path, default=BASE)
    samples = planner.add_mutually_exclusive_group()
    samples.add_argument("--photon-stitch", action="store_true", help="Plan only the six matched photon MC sources")
    samples.add_argument("--dy-only", action="store_true", help="Plan only the two low-mass dimuon DY slices")
    samples.add_argument("--all-stitched", action="store_true", help="Plan all backgrounds including both sides of the photon partition")
    for stage in ("scan", "normalize"):
        s = p.add_parser(stage)
        s.add_argument("sample", choices=SAMPLES)
        s.add_argument("outdir", type=Path)
        s.add_argument("--base", type=Path, default=BASE)
        s.add_argument("--manifest", type=Path, help="Frozen inventory of complete physical datasets")
        if stage == "scan":
            s.add_argument("--barrel-only-absy", type=float, metavar="MAX",
                           help="Keep selected barrel candidates with |Y_reco| < MAX")
            weights = s.add_mutually_exclusive_group()
            weights.add_argument("--nominal-only", action="store_true", help="Reproduce the original skim without uncertainty branches")
            weights.add_argument("--mapped-prefiring", action="store_true",
                                 help="Use the 2016 post-VFP mW muon maps for all loose Kalman muons and native ECAL prefiring")
            s.add_argument("--photon-stitch", action="store_true", help="Retain only the assigned phase space of this photon source")
            s.add_argument("--all-stitched", action="store_true", help="Apply the photon partition to its six dedicated samples")
            s.add_argument("--threads", type=int, default=1)
            s.add_argument("--shards", type=int, default=1)
            s.add_argument("--shard", type=int, default=0)
        else:
            s.add_argument("--dyVacuumPolarization", nargs="?", const=True, type=Path, metavar="CSV",
                           help="Multiply the DY event weight by the SCETLib vacuum-polarization correction at massVlhe")
    args = parser.parse_args()
    {"plan": plan, "scan": scan, "normalize": normalize}[args.command](args)
