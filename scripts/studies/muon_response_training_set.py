"""Per-muon training set for the muon momentum-response density model (W and Z signal MC).

One row per reconstructed muon that
  - passes the loose base selection of resolution_weight_closure.py ("closureMuons":
    loose ID, |dxybs| < 0.05, valid corrected charge, |corrected eta| < 2.4),
  - is matched by the CVH gen matching (Muon_cvhGenPartIdx, nearest status-1 generator
    muon within dR < 0.1) to a generated muon that is prompt (source 1) or a direct
    decay product of a prompt tau (source 15),
  - has generated pT > --minGenPt (9 GeV).

The reco kinematics are exactly those of the histmakers (muon_calibration.define_corrected_muons
with the nominal MC corrections, --muonCorrMC, and the nominal resolution smearing helper):
recopt_nom = Muon_correctedPt (smeared), recopt_raw = the same before the smearing
(Muon_lblPt for idealMC_lbltruth). qopr_* = wrem::qopRatioRecoGen (corrected eta and charge,
generated pt, eta, pdgId). npix = Muon_cvhidealNValidPixelHits (the branch of the pixel
multiplicity code of the W and Z histmakers).

Output: <outdir>/<proc>_<index>.npz (uncompressed, one per --filesPerShard input files, written
atomically as they complete; existing shards are skipped on rerun) and <outdir>/manifest.json.

  python scripts/studies/muon_response_training_set.py --maxFiles -1 -j 96 --outdir OUTDIR
"""

import os
import sys

from wremnants.utilities import common, parsing, samples

analysis_label = common.analysis_label("mw_with_mu_eta_pt.py")
parser, initargs = parsing.common_parser(analysis_label)
parser.add_argument("--outdir", required=True)
parser.add_argument("--filesPerShard", type=int, default=40)
parser.add_argument("--minGenPt", type=float, default=9.0)
parser.add_argument(
    "--nonVCorrections",
    choices=["asV", "analysis"],
    default="asV",
    help="muon corrections for samples not in samples.vprocs (top, diboson, photon-induced): "
    "'asV' applies the W/Z treatment (--muonCorrMC + smearing) so that the response is "
    "comparable with the W/Z set; 'analysis' keeps define_corrected_muons as is (uncorrected "
    "standard-reco Muon_pt, smeared)",
)
args = parser.parse_args()

import datetime
import json
import subprocess
import time

import awkward as ak
import numpy as np
import ROOT
import uproot

from wremnants.production import muon_calibration, muon_selections, nano_compat
from wremnants.production.datasets.dataset_tools import getDatasets
from wums import logging

logger = logging.setup_logger(__file__, args.verbose, args.noColorLogger)

# contract with the consumer: proc codes
PROCS = {
    "Wplusmunu_2016PostVFP": (0, "Wplusmunu"),
    "Wminusmunu_2016PostVFP": (1, "Wminusmunu"),
    "Zmumu_2016PostVFP": (2, "Zmumu"),
    "Wplustaunu_2016PostVFP": (3, "Wplustaunu"),
    "Wminustaunu_2016PostVFP": (4, "Wminustaunu"),
    "Ztautau_2016PostVFP": (5, "Ztautau"),
    # additional samples (261208_extraMC)
    "TTLeptonic_2016PostVFP": (6, "TTLeptonic"),
    "TTSemileptonic_2016PostVFP": (7, "TTSemileptonic"),
    "SingleTschanLepDecays_2016PostVFP": (8, "SingleTschanLepDecays"),
    "SingleTtWAntitop_2016PostVFP": (9, "SingleTtWAntitop"),
    "SingleTtWTop_2016PostVFP": (10, "SingleTtWTop"),
    "SingleTtchanAntitop_2016PostVFP": (11, "SingleTtchanAntitop"),
    "SingleTtchanTop_2016PostVFP": (12, "SingleTtchanTop"),
    "WWTo2L2Nu_2016PostVFP": (13, "WWTo2L2Nu"),
    "WWTo1L1Nu2Q_2016PostVFP": (14, "WWTo1L1Nu2Q"),
    "WZTo3LNu_2016PostVFP": (15, "WZTo3LNu"),
    "WZTo2Q2L_2016PostVFP": (16, "WZTo2Q2L"),
    "WZTo1L1Nu2Q_2016PostVFP": (17, "WZTo1L1Nu2Q"),
    "ZZTo2L2Nu_2016PostVFP": (18, "ZZTo2L2Nu"),
    "ZZTo2Q2L_2016PostVFP": (19, "ZZTo2Q2L"),
    "GGToLL_2016PostVFP": (20, "GGToLL"),
    "QGToDYQTo2Mu_2016PostVFP": (21, "QGToDYQTo2Mu"),
    "QGToWQToMuNu_2016PostVFP": (22, "QGToWQToMuNu"),
}
# samples outside samples.vprocs get corr_type "none" in define_corrected_muons; with
# --nonVCorrections asV they are corrected through a stand-in V dataset name
V_STANDIN = "Zmumu_2016PostVFP"


def corr_dataset(dataset):
    if dataset.name in samples.vprocs or args.nonVCorrections == "analysis":
        return dataset
    from types import SimpleNamespace

    return SimpleNamespace(name=V_STANDIN, is_data=dataset.is_data)


SELECTION = (
    "closureMuons = Muon_looseId && |Muon_dxybs| < 0.05 && Muon_correctedCharge != -99 && "
    "|Muon_correctedEta| < 2.4; CVH gen match (Muon_cvhGenPartIdx, status-1 gen muon, dR<0.1) "
    f"with Muon_cvhGenPartFlav in (1 prompt, 15 from prompt tau); gen pT > {args.minGenPt} GeV"
)

filt = args.filterProcs if args.filterProcs else list(PROCS)
unknown = [p for p in filt if p not in PROCS]
if unknown:
    raise ValueError(f"No proc code for {unknown}; known: {list(PROCS)}")
datasets = getDatasets(
    maxFiles=args.maxFiles,
    filt=filt,
    excl=args.excludeProcs,
    nanoVersion=args.nanoVersion,
    base_path=args.dataPath,
    era=args.era,
)
datasets = sorted(
    [d for d in datasets if d.name in PROCS], key=lambda d: PROCS[d.name][0]
)

mc_calibration_helper, _, _ = muon_calibration.make_muon_calibration_helpers(
    args, era=args.era
)
jpsi_helper = None
if "massfit" in args.muonCorrMC:
    jpsi_helper, _ = muon_calibration.make_jpsi_crctn_helpers(
        common.calib_filepaths,
        muon_corr_mc=args.muonCorrMC,
        muon_corr_data=args.muonCorrData,
        scale_var_method="smearingWeightsSplines",
        make_uncertainty_helper=False,
    )
bias_helper = (
    muon_calibration.make_muon_bias_helpers(args) if args.biasCalibration else None
)
# the nominal smearing helper (SmearingHelperParametrized) does not depend on the method
# of the variations
smearing_helper, _ = muon_calibration.make_muon_smearing_helpers(
    scale_var_method="smearingWeightsSplines"
)


def raw_pt_column(dataset):
    """pT column fed to the smearing helper in define_corrected_muons."""
    corr = args.muonCorrMC if dataset.name in samples.vprocs else "none"
    if "massfit" in corr:
        return "Muon_jpsiCorrectedPt"
    if "lbl" in corr:
        return "Muon_lblPt"
    if corr != "none":
        return "Muon_cvhidealPt" if "idealMC" in corr else "Muon_cvhPt"
    return "Muon_pt"


if args.noSmearing:
    raise ValueError("--noSmearing makes recopt_nom == recopt_raw; not supported")

M = "trainMuons"
# name -> (C++ expression, numpy dtype)
PER_MUON = {
    "genpt": (f"ROOT::VecOps::Take(GenPart_pt, {M}_idx)", np.float32),
    "geneta": (f"ROOT::VecOps::Take(GenPart_eta, {M}_idx)", np.float32),
    "genphi": (f"ROOT::VecOps::Take(GenPart_phi, {M}_idx)", np.float32),
    "gencharge": (
        f"ROOT::VecOps::RVec<int> r = ROOT::VecOps::Take(GenPart_pdgId, {M}_idx); "
        "for (auto &x : r) x = x > 0 ? -1 : 1; return r;",
        np.int8,
    ),
    "recopt_nom": (f"Muon_correctedPt[{M}]", np.float32),
    "recopt_raw": (None, np.float32),  # per dataset
    "recoeta": (f"Muon_correctedEta[{M}]", np.float32),
    "recophi": (f"Muon_correctedPhi[{M}]", np.float32),
    "qopr_nom": (
        f"wrem::qopRatioRecoGen(trainMuons_recopt_nom, trainMuons_recoeta, Muon_correctedCharge[{M}], "
        f"{M}_idx, GenPart_pt, GenPart_eta, GenPart_pdgId)",
        np.float32,
    ),
    "qopr_raw": (
        f"wrem::qopRatioRecoGen(trainMuons_recopt_raw, trainMuons_recoeta, Muon_correctedCharge[{M}], "
        f"{M}_idx, GenPart_pt, GenPart_eta, GenPart_pdgId)",
        np.float32,
    ),
    "npix": (
        f"auto x = Muon_cvhidealNValidPixelHits[{M}]; return ROOT::VecOps::RVec<int>(x.begin(), x.end());",
        np.int8,
    ),
    "source": (
        f"auto x = {muon_calibration.GEN_MATCH_FLAV}[{M}]; return ROOT::VecOps::RVec<int>(x.begin(), x.end());",
        np.int8,
    ),
    "mediumid": (
        f"auto x = Muon_mediumId[{M}]; return ROOT::VecOps::RVec<int>(x.begin(), x.end());",
        np.bool_,
    ),
    "isglobal": (
        f"auto x = Muon_isGlobal[{M}]; return ROOT::VecOps::RVec<int>(x.begin(), x.end());",
        np.bool_,
    ),
    "pfreliso04": (f"Muon_pfRelIso04_all[{M}]", np.float32),
    "dxybs": (f"Muon_dxybs[{M}]", np.float32),
    # isolation of the default analysis cut (--isolationDefinition iso04vtxAgn)
    "iso04vtxagn": (f"Muon_vtxAgnPfRelIso04_all[{M}]", np.float32),
    # analysis trigger match: event passes the HLT paths of the era and the muon (corrected
    # eta, phi) is within dR < 0.3 of a goodMuonTriggerCandidate trigger object
    "trigmatch": (
        f"ROOT::VecOps::RVec<int> r; for (auto i : ROOT::VecOps::Nonzero({M})) "
        f"r.push_back(({muon_selections.hlt_string(args.era)}) && wrem::hasTriggerMatch("
        "Muon_correctedEta[i], Muon_correctedPhi[i], TrigObj_eta[trainGoodTrigObjs], "
        "TrigObj_phi[trainGoodTrigObjs])); return r;",
        np.bool_,
    ),
}
PER_EVENT = {
    "wsign": ("genWeight > 0 ? 1 : (genWeight < 0 ? -1 : 0)", np.int8),
    "event": ("static_cast<Long64_t>(event)", np.int64),
}
COLUMNS = list(PER_MUON) + list(PER_EVENT) + ["proc"]


def build(files, dataset):
    df = ROOT.RDataFrame("Events", files)
    df = nano_compat.define_nano_compat(df, args.nanoVersion)
    df = muon_calibration.define_corrected_muons(
        df,
        mc_calibration_helper,
        jpsi_helper,
        args,
        corr_dataset(dataset),
        smearing_helper,
        bias_helper,
    )
    df = df.Define(
        "closureMuons",
        "Muon_looseId && abs(Muon_dxybs) < 0.05 && Muon_correctedCharge != -99 && abs(Muon_correctedEta) < 2.4",
    )
    # prompt flag not required here: the tau-decay muons are kept, labelled by the flavour
    df = muon_calibration.define_genFiltered_recoMuonSel(df, "closureMuons", False)
    gf = muon_calibration.getColName_genFiltered_recoMuonSel("closureMuons", False)
    idx = muon_calibration.GEN_MATCH_IDX
    flav = muon_calibration.GEN_MATCH_FLAV
    df = df.Define(
        M,
        f"ROOT::VecOps::RVec<bool> r({gf}.size(), false); "
        f"for (std::size_t i = 0; i < r.size(); ++i) "
        f"  r[i] = {gf}[i] && ({flav}[i] == 1 || {flav}[i] == 15) && GenPart_pt[{idx}[i]] > {args.minGenPt}; "
        "return r;",
    )
    df = df.Filter(f"ROOT::VecOps::Any({M})")
    df = df.Define(
        "trainGoodTrigObjs",
        f"wrem::goodMuonTriggerCandidate<wrem::Era::Era_{args.era}>(TrigObj_id,TrigObj_filterBits)",
    )
    df = df.Define(f"{M}_idx", f"{idx}[{M}]")
    raw = raw_pt_column(corr_dataset(dataset))
    if "Muon_smearedPt" not in [str(c) for c in df.GetDefinedColumnNames()]:
        raise RuntimeError("Smearing not defined: recopt_nom would not be smeared")
    names = []
    for name, (expr, _) in PER_MUON.items():
        if name == "recopt_raw":
            expr = f"{raw}[{M}]"
        df = df.Define(f"{M}_{name}", expr)
        names.append(f"{M}_{name}")
    for name, (expr, _) in PER_EVENT.items():
        df = df.Define(f"ev_{name}", expr)
        names.append(f"ev_{name}")
    return df, names


def git_commit():
    here = os.path.dirname(os.path.abspath(__file__))
    try:
        return subprocess.check_output(
            ["git", "-C", here, "rev-parse", "HEAD"], text=True
        ).strip()
    except Exception:
        return "unknown"


os.makedirs(args.outdir, exist_ok=True)
tmpdir = os.path.join(args.outdir, ".tmp")
os.makedirs(tmpdir, exist_ok=True)
manifest_path = os.path.join(args.outdir, "manifest.json")
manifest = {}
if os.path.exists(manifest_path):
    with open(manifest_path) as f:
        manifest = json.load(f)
manifest.update(
    columns={
        **{k: np.dtype(v[1]).name for k, v in PER_MUON.items()},
        **{k: np.dtype(v[1]).name for k, v in PER_EVENT.items()},
        "proc": "int8",
    },
    proc_codes={v[1]: v[0] for v in PROCS.values()},
    source_codes={"1": "prompt", "15": "from prompt tau"},
    selection=SELECTION,
    definitions={
        "recopt_nom": "Muon_correctedPt: define_corrected_muons with muonCorrMC="
        f"{args.muonCorrMC} and the nominal resolution smearing (SmearingHelperParametrized)",
        "recopt_raw": "the same before smearing (pT column fed to the smearing helper, "
        "Muon_lblPt for idealMC_lbltruth)",
        "recoeta/recophi": "Muon_correctedEta/Phi",
        "qopr_*": "wrem::qopRatioRecoGen(recopt_*, recoeta, Muon_correctedCharge, gen idx): "
        "[q/(pt cosh eta)]_reco / [q/(pt cosh eta)]_gen, negative for charge flip",
        "npix": "Muon_cvhidealNValidPixelHits",
        "iso04vtxagn": "Muon_vtxAgnPfRelIso04_all (default analysis isolation)",
        "trigmatch": "HLT_IsoTkMu24 || HLT_IsoMu24 (era hlt_string) && wrem::hasTriggerMatch("
        "corrected eta/phi, goodMuonTriggerCandidate TrigObj, dR<0.3)",
        "non-V corrections": f"{args.nonVCorrections}: samples outside samples.vprocs "
        + (
            f"corrected as {V_STANDIN} (same --muonCorrMC + smearing as W/Z)"
            if args.nonVCorrections == "asV"
            else "as in define_corrected_muons"
        ),
        "wsign": "sign(genWeight)",
        "gen*": "GenPart at Muon_cvhGenPartIdx; gencharge from pdgId",
    },
    muonCorrMC=args.muonCorrMC,
    nanoVersion=args.nanoVersion,
    era=args.era,
    git_commit=git_commit(),
    command=" ".join([sys.executable] + sys.argv),
)
manifest.setdefault("shards", {})
manifest.setdefault("datasets", {})


def write_manifest():
    rows = {}
    for s in manifest["shards"].values():
        rows[s["proc"]] = rows.get(s["proc"], 0) + s["rows"]
    manifest["rows_per_proc"] = rows
    manifest["rows_total"] = int(sum(rows.values()))
    manifest["updated"] = datetime.datetime.now().isoformat(timespec="seconds")
    tmp = manifest_path + ".tmp"
    with open(tmp, "w") as f:
        json.dump(manifest, f, indent=1)
    os.replace(tmp, manifest_path)


t_start = time.time()
for dataset in datasets:
    code, short = PROCS[dataset.name]
    files = sorted(dataset.filepaths)
    nshards = (len(files) + args.filesPerShard - 1) // args.filesPerShard
    manifest["datasets"][dataset.name] = dict(
        proc=short, code=code, nfiles=len(files), nshards=nshards
    )
    logger.info(f"{dataset.name}: {len(files)} files -> {nshards} shards")
    for ishard in range(nshards):
        shard = f"{short}_{ishard:04d}.npz"
        out = os.path.join(args.outdir, shard)
        if os.path.exists(out) and shard in manifest["shards"]:
            logger.info(f"{shard} exists, skipping")
            continue
        chunk = files[ishard * args.filesPerShard : (ishard + 1) * args.filesPerShard]
        t0 = time.time()
        df, names = build(chunk, dataset)
        snap = os.path.join(tmpdir, f"{short}_{ishard:04d}.root")
        opts = ROOT.RDF.RSnapshotOptions()
        opts.fOutputFormat = ROOT.RDF.ESnapshotOutputFormat.kTTree
        df.Snapshot("Muons", snap, names, opts)
        with uproot.open(snap) as f:
            arr = f["Muons"].arrays(names, library="ak")
        counts = ak.to_numpy(ak.num(arr[f"{M}_genpt"]))
        rows = {}
        for name, (_, dt) in PER_MUON.items():
            rows[name] = ak.to_numpy(ak.flatten(arr[f"{M}_{name}"])).astype(dt)
        for name, (_, dt) in PER_EVENT.items():
            rows[name] = np.repeat(ak.to_numpy(arr[f"ev_{name}"]), counts).astype(dt)
        n = len(rows["genpt"])
        rows["proc"] = np.full(n, code, dtype=np.int8)
        tmpout = os.path.join(tmpdir, shard)
        with open(tmpout, "wb") as f:
            np.savez(f, **rows)
        os.replace(tmpout, out)
        os.remove(snap)
        manifest["shards"][shard] = dict(
            proc=short,
            dataset=dataset.name,
            rows=int(n),
            events=int(len(counts)),
            nfiles=len(chunk),
            files=chunk,
            bytes=os.path.getsize(out),
            seconds=round(time.time() - t0, 1),
        )
        write_manifest()
        logger.info(
            f"{shard}: {n} muons from {len(chunk)} files, "
            f"{os.path.getsize(out) / 1e6:.0f} MB, {time.time() - t0:.0f} s"
        )

manifest["wall_seconds_last_run"] = round(time.time() - t_start, 1)
write_manifest()
try:
    os.rmdir(tmpdir)
except OSError:
    pass
logger.info(f"done in {time.time() - t_start:.0f} s")
