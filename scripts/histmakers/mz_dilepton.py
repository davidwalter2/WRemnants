import json
import os
from pathlib import Path

from wremnants.utilities import binning, common, parsing, samples, theory_utils

analysis_label = common.analysis_label(os.path.basename(__file__))
parser, initargs = parsing.common_parser(analysis_label)
parsing.add_muon_response_folded_args(parser)

import math

import hist
import numpy as np
import ROOT

import narf
from wremnants.production import (
    generator_level_definitions,
    insitu_mass,
    mcstat_folds,
    muon_calibration,
    muon_efficiencies_binned,
    muon_efficiencies_cvh,
    muon_efficiencies_insitu,
    muon_efficiencies_smooth,
    muon_prefiring,
    muon_selections,
    nano_compat,
    pileup,
    systematics,
    theory_corrections,
    theoryAgnostic_tools,
    top_corrections,
    unfolding_tools,
    vertex,
)
from wremnants.production.datasets.dataset_tools import getDatasets
from wremnants.production.histmaker_tools import (
    aggregate_groups,
    make_quantile_helper,
    scale_to_data,
    write_analysis_output,
)
from wremnants.upsilon_reweighting import (
    DEFAULT_PAYLOAD as UPSILON_PAYLOAD,
    STATES as UNFOLDED_UPSILON_SAMPLES,
    define_upsilon_weight,
    load_upsilon_payload,
)
from wums import logging

parser.add_argument(
    "--csVarsHist", action="store_true", help="Add CS variables to dilepton hist"
)
parser.add_argument("--axes", type=str, nargs="*", default=["mll", "ptll"], help="")
parser.add_argument("--zCompanionVeto", action="store_true",
                    help="Measure the 12 GeV KF companion veto by charge in 60-120 GeV Z events")
parser.add_argument("--zCompanionDz", action="store_true",
                    help="Scan a same-reference Muon_dz difference cut in the Z companion veto")
parser.add_argument("--zCompanionMaxDz", type=float, metavar="CM",
                    help="Maximum track |dz(tag) − dz(companion)| for the fixed companion veto [cm]")
parser.add_argument("--singleMuonUpsilonSkim", help="Frozen sample manifest for the single-muon Upsilon unfolding")
parser.add_argument(
    "--finePtBinning", action="store_true", help="Use fine binning for ptll"
)
parser.add_argument(
    "--useTheoryAgnosticBinning",
    action="store_true",
    help="Use theory agnostic binning (coarser) to produce the results",
)
parser.add_argument(
    "--useDileptonTriggerSelection",
    action="store_true",
    help="Use dilepton trigger selection (default uses the Wlike one, with one triggering muon and odd/even event selection to define its charge, staying agnostic to the other). Always active in the in-situ efficiency mode.",
)
parser.add_argument(
    "--dileptonSameSign",
    type=str,
    default=None,
    choices=["plus", "minus", "both"],
    help="Build the dilepton pair, and hence the in-situ fail categories, from "
    "SAME-sign muons ('plus' for ++, 'minus' for --, or 'both' for combined "
    "++/-- control regions).",
)
parser.add_argument(
    "--insituPromptOnlyFails",
    action="store_true",
    help="In in-situ efficiency mode, keep only prompt MC pairs "
    "(tagMuons_isPrompt0 && probeMuons_isPrompt0; genPartFlav in {1, 15}, "
    "counting unmatched 0 as nonprompt) in failIso, failHLT, and failID, and "
    "extract nonprompt Top for failIso/failHLT into a separate 'NonpromptTop' "
    "output entry (KeepTop 1q for failIso/failHLT, Unified 1q for failID).",
)
parser.add_argument(
    "--splitPromptNonprompt",
    action="store_true",
    help="For MC in in-situ efficiency mode, additionally book {channel}_prompt "
    "(both tag and probe prompt, genPartFlav in {1, 15}) and {channel}_nonprompt "
    "(at least one nonprompt muon) histograms for every category.",
)
parser.add_argument(
    "--insituMassBins",
    type=float,
    nargs="*",
    metavar="GEV",
    help="Produce the OS nominal channel and both OS and SS fail categories with "
    "a physical mll axis and the usual variations in one file. Implies "
    "--insituPromptOnlyFails. Supply all mass edges including the analysis "
    "window endpoints, or omit them for 2.5 GeV tails and one 70-105 GeV bin.",
)
parser.add_argument(
    "--insituMassStudy",
    nargs="?",
    const="grid",
    choices=["grid", "response", "tags"],
    help="Only book mass spectra on the in-situ probe grids. Include OS and SS "
    "in one pass and split MC by pair origin. Use --mll and --mllBinWidth "
    "to choose the input grid for mass rebinning. The optional response mode "
    "diagnoses the OS prompt dimuon mass template in Zmumu MC and data. "
    "Use tags for a separate projection in probe isolation and associated photons.",
)
parser.add_argument(
    "--muonIsolation",
    type=int,
    nargs=2,
    default=[1, 1],
    choices=[-1, 0, 1],
    help="Apply isolation cut to triggering and not-triggering muon (in this order): -1/1 for failing/passing isolation, 0 for skipping it. If using --useDileptonTriggerSelection, then the sorting is based on the muon charge as -/+. Not supported in the in-situ efficiency mode.",
)
parser.add_argument(
    "--insituEffMCFile",
    type=str,
    default=None,
    help="MC efficiency file (.pkl.lz4 from scripts/corrections/make_insitu_effMC.py) "
    "enabling the in-situ muon efficiency systematic histograms (per-category "
    "Chebyshev coefficient variations). Without it, only the effMCprobe_* "
    "histograms needed to produce that file are written.",
)
parser.add_argument(
    "--insituSFFile",
    type=str,
    default=None,
    help="Accumulated central in-situ Chebyshev coefficients (theta_central) "
    ".pkl.lz4 from scripts/corrections/make_insitu_effSF.py, for the iterative "
    "fit. The MC nominal is reweighted by the post-fit central SF before all "
    "category templates and syst tensors are filled, and the in-situ variations "
    "are re-linearised around it. Default None = iteration 0 (theta_central=0, "
    "== SF=1, current behaviour).",
)
parser.add_argument(
    "--makeInsituEffMC",
    action="store_true",
    help="Emit the effMCprobe_* probe spectra (both tag-and-probe legs per "
    "2HLT event) used by scripts/corrections/make_insitu_effMC.py to compute "
    "the in-situ MC efficiencies. Only needed for that one-time pre-step.",
)
parser.add_argument(
    "--makeUTQuantileHists",
    action="store_true",
    help="Emit fine-binned recoUT input histograms in (eta, pt, [charge]) for "
    "failIso/failHLT, used to compute per-cell uT quantile edges in a follow-up "
    "make_quantile_helper pass.",
)
parser.add_argument(
    "--utQuantileFile",
    type=str,
    default=None,
    help="Path to the histmaker output produced with --makeUTQuantileHists; when "
    "set, the failIso/failHLT recoUT fit axis is replaced by a per-(eta, pt, "
    "[charge]) 7-quantile axis.",
)
parser.add_argument(
    "--noAuxiliaryHistograms",
    action="store_true",
    help="Remove auxiliary histograms to save memory (removed by default with --unfolding or --theoryAgnostic)",
)
parser.add_argument(
    "--flipEventNumberSplitting",
    action="store_true",
    help="Flip even with odd event numbers to consider the positive or negative muon as the W-like muon",
)
parser.add_argument(
    "--useTnpMuonVarForSF",
    action="store_true",
    help="To read efficiency scale factors, use the same muon variables as used to measure them with tag-and-probe (by default the final corrected ones are used)",
)
parser.add_argument(
    "--makeCSQuantileHists",
    action="store_true",
    help="Make hists with fine binned CS variables for producing quantiles",
)
parser.add_argument(
    "--quarkMassCorr",
    nargs="*",
    type=str,
    default=["MiNNLO_Zbb"],
    choices=theory_utils.valid_theory_corrections(),
    help="Apply quark-mass correction generators as additional theory variations.",
)
parser.add_argument(
    "--responseGenBinning",
    type=str,
    default="none",
    choices=["none", "theoryCorr"],
    help="With 'theoryCorr', also write a response matrix on the gen grid of the "
    "first --theoryCorr file ('nominal_<level>_yieldsResponse', reco x gen, and the "
    "gen total '<level>_response'), next to the unchanged --unfoldingAxes binning. "
    "Requires --unfolding --poiAsNoi.",
)
parser.add_argument(
    "--splitSampleInN",
    type=int,
    default=-1,
    help="Split the sample in N parts, useful for debugging and testing",
)
parser.add_argument(
    "--randomSeedForSplit",
    type=int,
    default=12345,
    help="Random seed for splitting the sample in N parts",
)
parser.add_argument(
    "--jackknifeN",
    type=int,
    default=0,
    help="Number of jackknife samples to use, if > 0, then the sample is split in 2*jackknifeN parts",
)
parser.add_argument(
    "--jackknifeEfficiency",
    type=float,
    default=0.5,
    help="Jackknife efficiency, used to define the size of the sample",
)
parser.add_argument(
    "--randomSeedForJackknife",
    type=int,
    default=12345,
    help="Random seed for jackknifing procedure",
)
parser.add_argument(
    "--cvhEfficiencyHists",
    action="store_true",
    help="""Make single-muon histograms of the (uncorrected) kinematics split by CVH refit pass/fail,
    to measure the CVH refit efficiency in data and MC (residual effects on top of the glued-module SF).
    Requires '--muonCorrData none --muonCorrMC none' (and preferably --noSmearing), otherwise muons with a
    failed refit are removed by the selection and the failing bin is empty.""",
)
parser.add_argument(
    "--cvhEfficiencyBranchMC",
    type=str,
    default="cvhideal",
    choices=["cvhideal", "cvh"],
    help="CVH refit branch used to define pass/fail in MC ('cvh' is always used in data). The default matches the refit actually applied to MC in the analysis (ideal geometry)",
)
parser.add_argument(
    "--mll",
    type=float,
    nargs=2,
    default=None,
    help="Dilepton mass window (default: the Z window), filled in regular bins of --mllBinWidth",
)
parser.add_argument(
    "--mllBinWidth",
    type=float,
    default=0.02,
    help="Width of the mll bins (GeV) with --mll",
)
parser.add_argument(
    "--mllRegions",
    type=float,
    nargs="*",
    default=[],
    help="""Edges of mll regions (e.g. around the quarkonia and the continuum between them): book in
    addition the histogram 'nominal_mllRegions' of these regions x ptll x yll x cosThetaStarll""",
)
parser.add_argument(
    "--upsilonUnfolded",
    nargs="?",
    const=str(UPSILON_PAYLOAD),
    metavar="JSON",
    help="Reweight the three 2016 post-VFP single-muon-filtered Upsilon samples "
    "to the measured pre-FSR helicity cross sections. An optional JSON selects "
    "a payload in place of the bundled measurement.",
)
parser.add_argument(
    "--mllRegionsCorrectionControl",
    action="store_true",
    help="Fill nominal_mllRegions_original before Upsilon or DY reweighting. Also "
    "record Upsilon generator-bin contributions and helicity derivatives in the "
    "three projected distributions.",
)
parser.add_argument(
    "--muonEfficiencyHists",
    action="store_true",
    help="""MC efficiencies of the muon in the triggering-muon slot, to compare processes: book
    'muonEff_trigMuon' in the binning of the 3D tag-and-probe measurement (eta, pt, charge, uT, with uT
    the muon pt projected on the reconstructed dimuon pt) x passID x passTrigger x passIso x a coarse
    mll axis. The selection then requires neither the HLT, nor the trigger matching, nor the medium ID
    of that muon (use with --muonIsolation 0 0 --noScaleFactors)""",
)
parser.add_argument(
    "--nonTrigMuonPt",
    type=float,
    default=None,
    help="""Lower pt threshold of the non-triggering muon (W-like selection only), e.g. for
    low-mass dimuons; the triggering muon keeps the --pt selection. The veto then counts the
    muons above this threshold, and the non-triggering muon has no standalone-muon requirement.
    Only the triggering muon gets efficiency scale factors (there are none for low-pt muons),
    so this requires --onlyMainHistograms""",
)
parser.add_argument(
    "--nonTrigMuonId",
    type=str,
    default="medium",
    choices=["medium", "loose"],
    help="Muon ID of the non-triggering muon with --nonTrigMuonPt (loose: Muon_looseId, also tracker-only muons)",
)
parser = parsing.set_parser_default(
    parser, "aggregateGroups", ["Diboson", "Top", "Wtaunu", "Wmunu"]
)
parser = parsing.set_parser_default(parser, "excludeProcs", ["QCD", "DYlowMass"])
parser = parsing.set_parser_default(
    parser, "pt", binning.get_default_ptbins(analysis_label)
)
args = parser.parse_args()
fail_mass_axis = None
if args.insituMassBins is not None:
    try:
        fail_mass_axis = insitu_mass.production_axis(
            args, args.mll if args.mll is not None else binning.get_default_mz_window()
        )
    except ValueError as exc:
        parser.error(str(exc))
    args.insituMassBins = fail_mass_axis.edges.tolist()
    args.insituPromptOnlyFails = True
    # Stream unscaled datasets to the same file, as in the W histmaker.
    # Datagroups applies the luminosity and combines the individual samples.
    if args.sequentialEventLoops:
        args.noScaleToData = True
        args.aggregateGroups = []
if args.insituMassStudy:
    if not args.insituEffMCFile or args.dileptonSameSign or args.insituPromptOnlyFails or args.splitPromptNonprompt:
        parser.error("--insituMassStudy needs --insituEffMCFile and includes both signs and all pair origins")
    if args.unfolding or args.makeInsituEffMC or args.makeUTQuantileHists or args.zCompanionVeto:
        parser.error("--insituMassStudy is a standalone diagnostic mode")
    args.onlyMainHistograms = True
    args.noAuxiliaryHistograms = True
if args.zCompanionMaxDz is not None:
    if not args.zCompanionVeto or args.zCompanionDz:
        parser.error("--zCompanionMaxDz requires --zCompanionVeto in fixed-cut mode")
    if not math.isfinite(args.zCompanionMaxDz) or args.zCompanionMaxDz <= 0:
        parser.error("--zCompanionMaxDz requires a finite, positive threshold in cm")
if args.zCompanionDz:
    args.zCompanionVeto = True
    args.noRecoil = True
if args.zCompanionVeto:
    if args.zCompanionDz:
        from wremnants.production.z_companion_veto import book_z_companion_dz as book_z_companion
    else:
        from functools import partial
        from wremnants.production.z_companion_veto import book_z_companion as book_fixed_companion
        book_z_companion = partial(book_fixed_companion, max_dz=args.zCompanionMaxDz)

    args.useDileptonTriggerSelection = True
    args.muonIsolation = [0, 0]  # apply isolation to the tested charge at booking time
    args.mll = [60., 120.]
    args.onlyMainHistograms = True
    args.noAuxiliaryHistograms = True

logger = logging.setup_logger(__file__, args.verbose, args.noColorLogger)
if fail_mass_axis is not None:
    logger.info(f"OS signal and OS + SS prompt-only fail templates, mll edges {args.insituMassBins}")
    if args.onlyMainHistograms:
        logger.warning("--onlyMainHistograms skips the variations needed by the in-situ efficiency fit")
    if args.sequentialEventLoops:
        logger.info("Writing raw per-dataset histograms for normalization and grouping in Datagroups")

if args.responseGenBinning != "none" and not args.unfolding:
    raise ValueError("--responseGenBinning needs --unfolding")

if args.dxybsVeto > 0 and args.dxybsVeto < args.dxybs:
    raise ValueError("When using together '--dxybsVeto X --dxybs Y' it must be X > Y.")

# In-situ muon efficiency mode (ID/HLT/Iso floated as Chebyshev coefficients,
# external SF reduced to reco+tracking, 4 fit categories) is implied by its
# inputs; otherwise the classic external tag-and-probe SFs are used.
insituMode = args.insituEffMCFile is not None or args.makeInsituEffMC
if insituMode and not args.useDileptonTriggerSelection:
    logger.info("In-situ efficiency mode: forcing the dilepton trigger selection")
useDileptonTriggerSelection = args.useDileptonTriggerSelection or insituMode

# None -> opposite sign (the default); +-1 -> ++/--, 0 -> combined ++/--
sameSignCharge = {None: None, "plus": 1, "minus": -1, "both": 0}[args.dileptonSameSign]
if sameSignCharge is not None:
    q_desc = "++/--" if sameSignCharge == 0 else f"{sameSignCharge:+d}"
    logger.warning(
        f"SAME-SIGN control region: both muons required to have same charge "
        f"({q_desc}). This is not the signal selection."
    )

if not insituMode:
    for opt, val in (
        ("--insituSFFile", args.insituSFFile),
        ("--utQuantileFile", args.utQuantileFile),
        ("--makeUTQuantileHists", args.makeUTQuantileHists),
        ("--insituPromptOnlyFails", args.insituPromptOnlyFails),
    ):
        if val:
            raise ValueError(
                f"{opt} requires the in-situ efficiency mode "
                "(--insituEffMCFile or --makeInsituEffMC)"
            )
else:
    if args.muonIsolation != [1, 1]:
        raise ValueError(
            "--muonIsolation is not supported in the in-situ efficiency mode "
            "(isolation defines the fit categories)"
        )
    if args.binnedScaleFactors:
        raise ValueError(
            "--binnedScaleFactors is not supported in the in-situ efficiency mode"
        )

if args.cvhEfficiencyHists and (
    args.muonCorrData != "none" or args.muonCorrMC != "none"
):
    # the momentum corrections are built on the CVH refit, so a muon whose refit
    # failed gets a garbage corrected pt and is thrown away by the selection: the
    # CVH-failing bin would then be empty by construction
    raise ValueError(
        "'--cvhEfficiencyHists' requires '--muonCorrData none --muonCorrMC none', "
        f"got --muonCorrData {args.muonCorrData} --muonCorrMC {args.muonCorrMC}"
    )

if args.cvhEfficiencyHists and args.requirePixelHits:
    # Muon_cvhNValidPixelHits is 0 when the refit failed, same bias as above
    raise ValueError("'--cvhEfficiencyHists' is incompatible with '--requirePixelHits'")

if args.cvhEfficiencyHists and args.cvhBadModules == "veto":
    # the veto removes exactly the regions this histogram is meant to measure
    logger.warning(
        "'--cvhEfficiencyHists' is measuring the bad modules, disabling their veto "
        "(pass '--cvhBadModules none' explicitly to silence this)"
    )
    args.cvhBadModules = "none"

if args.cvhEfficiencyHists and (args.pt[1] > 25.0 or args.pt[2] < 65.0):
    logger.warning(
        f"The muon pt selection ({args.pt[1]}, {args.pt[2]}) does not cover the full pt range "
        "of the CVH efficiency histograms (25, 65), use e.g. '--pt 40 25 65' to fill it"
    )

relaxedNonTrigMuon = args.nonTrigMuonPt is not None
if args.muonEfficiencyHists and useDileptonTriggerSelection:
    raise ValueError("--muonEfficiencyHists is only implemented for the W-like selection")
if relaxedNonTrigMuon:
    if useDileptonTriggerSelection:
        raise ValueError("--nonTrigMuonPt is only implemented for the W-like selection")
    if not args.onlyMainHistograms:
        raise ValueError(
            "--nonTrigMuonPt needs --onlyMainHistograms: the efficiency systematics assume "
            "scale factors for both muons"
        )
    if args.binnedScaleFactors:
        raise ValueError("--nonTrigMuonPt is not implemented with --binnedScaleFactors")
elif args.nonTrigMuonId != "medium":
    raise ValueError("--nonTrigMuonId needs --nonTrigMuonPt")

thisAnalysis = (
    ROOT.wrem.AnalysisType.Dilepton
    if useDileptonTriggerSelection
    else ROOT.wrem.AnalysisType.Wlike
)

isoBranch = muon_selections.getIsoBranch(args.isolationDefinition)
era = args.era

if args.singleMuonUpsilonSkim:
    if args.upsilonUnfolded or not args.noScaleToData or not relaxedNonTrigMuon:
        raise ValueError("Upsilon skims require the native single-muon selection and raw sample normalizations")
    from wremnants.production.datasets.datasetDict_2016PostVFP import dataDict
    from wremnants.upsilon_singlemu_unfolding import book_truth

    skim_job = json.loads(Path(args.singleMuonUpsilonSkim).read_text())
    skim_sample = skim_job["sample"]
    skim_info = dataDict[skim_sample]
    options = dict(group=skim_info["group"])
    if skim_info["group"] == "Data":
        options.update(is_data=True, lumi_csv=skim_info["lumicsv"], lumi_json=skim_info["lumijson"])
    else:
        options["xsec"] = skim_info["xsec"]
    datasets = [narf.Dataset(name=skim_sample, filepaths=skim_job["filepaths"], **options)]
    skim_handles = []
else:
    datasets = getDatasets(
        maxFiles=args.maxFiles,
        filt=args.filterProcs,
        excl=args.excludeProcs,
        aux=args.auxiliaryProcs,
        nanoVersion=args.nanoVersion,
        base_path=args.dataPath,
        extended="msht20an3lo" not in args.pdfs,
        oneMCfileEveryN=args.oneMCfileEveryN,
        era=era,
    )

# dilepton invariant mass cuts
if args.muonResponseFolded and (
    args.muonScaleVariation != "smearingWeightsSplines"
    or args.muonResponseSplines != "quantile"
    or args.noSmearing
):
    raise ValueError(
        "Option --muonResponseFolded needs '--muonScaleVariation smearingWeightsSplines' "
        "and '--muonResponseSplines quantile' (and the smearing, no --noSmearing)."
    )

mass_min, mass_max = binning.get_default_mz_window() if args.mll is None else args.mll

ewMassBins = binning.make_bw_binning(mass=91.1535, width=2.4932, initialStep=0.010)

if args.useTheoryAgnosticBinning:
    theoryAgnostic_axes, _ = binning.get_theoryAgnostic_axes(
        ptV_flow=True, absYV_flow=True, wlike=True
    )
    axis_ptV_thag = theoryAgnostic_axes[0]
    dilepton_ptV_binning = axis_ptV_thag.edges
else:
    dilepton_ptV_binning = binning.ptZ_binning if not args.finePtBinning else range(200)

if "yll" in args.axes:
    # use 20 quantiles in case "yll" is used as nominal axis
    edges_yll = binning.yll_20quantiles_binning
    edges_absYll = edges_yll[len(edges_yll) // 2 :]
    axis_yll = hist.axis.Variable(edges_yll, name="yll")
    axis_absYll = hist.axis.Variable(edges_absYll, name="absYll", underflow=False)
else:
    axis_yll = hist.axis.Regular(100, -2.5, 2.5, name="yll")
    axis_absYll = hist.axis.Regular(50, 0.0, 2.5, name="absYll", underflow=False)

# available axes for dilepton validation plots
all_axes = {
    "mll": hist.axis.Variable(
        [
            60,
            70,
            75,
            78,
            80,
            82,
            84,
            85,
            86,
            87,
            88,
            89,
            90,
            91,
            92,
            93,
            94,
            95,
            96,
            97,
            98,
            100,
            102,
            105,
            110,
            120,
        ],
        name="mll",
    )
    if args.mll is None
    else hist.axis.Regular(
        int(round((mass_max - mass_min) / args.mllBinWidth)),
        mass_min,
        mass_max,
        name="mll",
    ),
    "yll": axis_yll,
    "absYll": axis_absYll,
    "ptll": hist.axis.Variable(dilepton_ptV_binning, name="ptll", underflow=False),
    "etaPlus": hist.axis.Variable([-2.4, -1.2, -0.3, 0.3, 1.2, 2.4], name="etaPlus"),
    "etaMinus": hist.axis.Variable([-2.4, -1.2, -0.3, 0.3, 1.2, 2.4], name="etaMinus"),
    "etaRegionSign": hist.axis.Regular(
        3, 0, 3, name="etaRegionSign", underflow=False, overflow=False
    ),
    "etaRegionRange": hist.axis.Regular(
        3, 0, 3, name="etaRegionRange", underflow=False, overflow=False
    ),
    "absEtaPlus": hist.axis.Regular(8, 0, 2.4, name="absEtaPlus"),
    "absEtaMinus": hist.axis.Regular(8, 0, 2.4, name="absEtaMinus"),
    "etaAbsEta": hist.axis.Variable(
        [
            -2.4,
            -2.0,
            -1.6,
            -1.4,
            -1.2,
            -1.0,
            -0.6,
            0.0,
            0.6,
            1.0,
            1.2,
            1.4,
            1.6,
            2.0,
            2.4,
        ],
        name="etaAbsEta",
    ),
    "etaSum": hist.axis.Regular(12, -4.8, 4.8, name="etaSum"),
    "etaDiff": hist.axis.Variable(
        [-4.8, -1.0, -0.6, -0.2, 0.2, 0.6, 1.0, 4.8], name="etaDiff"
    ),
    "ptPlus": hist.axis.Regular(int(args.pt[0]), args.pt[1], args.pt[2], name="ptPlus"),
    "ptMinus": hist.axis.Regular(
        int(args.pt[0]), args.pt[1], args.pt[2], name="ptMinus"
    ),
    "cosThetaStarll": hist.axis.Regular(
        200 if args.makeCSQuantileHists else 20,
        -1.0,
        1.0,
        name="cosThetaStarll",
        underflow=False,
        overflow=False,
    ),
    "phiStarll": hist.axis.Regular(
        200 if args.makeCSQuantileHists else 20,
        -math.pi,
        math.pi,
        circular=True,
        name="phiStarll",
    ),
    # "charge": hist.axis.Regular(2, -2., 2., underflow=False, overflow=False, name = "charge") # categorical axes in python bindings always have an overflow bin, so use a regular
    "massVgen": hist.axis.Variable(ewMassBins, name="massVgen"),
    "ewMll": hist.axis.Variable(ewMassBins, name="ewMll"),
    "ewMlly": hist.axis.Variable(ewMassBins, name="ewMlly"),
    "ewLogDeltaM": hist.axis.Regular(100, -10, 4, name="ewLogDeltaM"),
    "firstMuons_abseta0": hist.axis.Regular(
        3, 0.0, 2.4, name="firstMuons_abseta0", underflow=False
    ),
    "secondMuons_eta0": hist.axis.Regular(
        int(args.eta[0]), args.eta[1], args.eta[2], name="secondMuons_eta0"
    ),
    "secondMuons_pt0": hist.axis.Regular(
        int(args.pt[0]), args.pt[1], args.pt[2], name="secondMuons_pt0"
    ),
    "secondMuons_charge0": hist.axis.Regular(
        2, -2.0, 2.0, underflow=False, overflow=False, name="secondMuons_charge0"
    ),
    "ptll_resolution": hist.axis.Regular(1000, -1, 1, name="ptll_resolution"),
}

for a in args.axes:
    if a not in all_axes.keys():
        logger.error(
            f" {a} is not a known axes! Supported axes choices are {list(all_axes.keys())}"
        )

axis_eta = hist.axis.Regular(
    int(args.eta[0]),
    args.eta[1],
    args.eta[2],
    name="eta",
    underflow=False,
    overflow=False,
)
axis_pt = hist.axis.Regular(
    int(args.pt[0]), args.pt[1], args.pt[2], name="pt", underflow=False, overflow=False
)
axis_charge = binning.axis_charge

# sepcial axes
axis_corr_eta = hist.axis.Regular(48, -2.4, 2.4, name="corr_eta")
axis_corr_phi = hist.axis.Regular(1, -np.pi, np.pi, circular=True, name="corr_phi")
axis_corr_parms = hist.axis.StrCategory(
    ["A_k", "e_k", "M_k", "M_lambda", "A_phi", "e_phi", "M_phi"],
    name="corr_parms",
)
axis_res_parms = hist.axis.StrCategory(["a", "c", "b"], name="res_parms")

auxiliary_gen_axes = [
    "massVgen",  # preFSR variables
    "ewMll",
    "ewMlly",
    "ewLogDeltaM",  # ew variables
]

# Variable-width probe-pt axis for the failID/failHLT/failIso fit histograms,
# defined centrally (shared with the in-situ effMC grid of both histmakers, so
# effMC and the fit share binning). The Chebyshev x̃ window is fixed centrally
# in muon_efficiencies_insitu and does not follow (args.pt[1], args.pt[2]).
axis_pt_failID = hist.axis.Variable(
    muon_efficiencies_insitu.insitu_pt_edges(args.pt[2]),
    name="pt",
    underflow=False,
    overflow=False,
)

# reco-uT axis for the failHLT and failIso fit histograms: central coarse uT
# edges (same grid as the genUT effMC axis).
axis_recoUT = hist.axis.Variable(
    muon_efficiencies_insitu.insitu_ut_edges,
    name="recoUT",
    underflow=False,
    overflow=False,
)
# Fine-binned recoUT axis used only as the *target axis* of the quantile
# pre-step (--makeUTQuantileHists); a Regular 1 GeV grid over the central x̃ uT
# window gives enough resolution for the per-cell CDF interpolation that
# make_quantile_helper does.
axis_recoUT_fine = hist.axis.Regular(
    int(
        muon_efficiencies_insitu.insitu_ut_range[1]
        - muon_efficiencies_insitu.insitu_ut_range[0]
    ),
    *muon_efficiencies_insitu.insitu_ut_range,
    name="recoUT",
    underflow=False,
    overflow=False,
)
# Quantile axes used as the *fit axis* when --utQuantileFile is set: events are
# mapped to a quantile fraction in [0, 1) by the per-cell CDF helper, then binned
# here. failHLT (trigger) uses 10 quantiles for finer reco-uT resolution (the
# trigger uT/pt coefficients are the under-constrained ones); failIso stays at 7.
n_ut_quantiles_failHLT = 10
n_ut_quantiles_failIso = 7
axis_recoUT_quantile_failHLT = hist.axis.Regular(
    n_ut_quantiles_failHLT,
    0,
    1,
    name="recoUT_quantile",
    underflow=False,
    overflow=False,
)
axis_recoUT_quantile_failIso = hist.axis.Regular(
    n_ut_quantiles_failIso,
    0,
    1,
    name="recoUT_quantile",
    underflow=False,
    overflow=False,
)
# axis order must match cols order (HistoBoost fills positionally)
# failID: eta, pt(variable), charge -> IDIP has no uT dependence
axes_probe_ID = [axis_eta, axis_pt_failID, axis_charge]
cols_probe_ID = ["probeMuons_eta0", "probeMuons_pt0", "probeMuons_charge0"]

if args.utQuantileFile is not None:
    # Per-(eta, pt, [charge]) uT quantiles: each cell has its own 7 equal-
    # population uT bins. The recoUT_quantile column is defined per-category
    # in the dfs block via make_quantile_helper.
    axes_probe_failHLT = [
        axis_eta,
        axis_pt_failID,
        axis_recoUT_quantile_failHLT,
        axis_charge,
    ]
    cols_probe_failHLT = [
        "probeMuons_eta0",
        "probeMuons_pt0",
        "probeMuons_recoUT_quantile",
        "probeMuons_charge0",
    ]
    axes_probe_failIso = [axis_eta, axis_pt_failID, axis_recoUT_quantile_failIso]
    cols_probe_failIso = [
        "probeMuons_eta0",
        "probeMuons_pt0",
        "probeMuons_recoUT_quantile",
    ]
else:
    # failHLT: eta, pt(variable), recoUT, charge -> Trigger is 2D (pt, uT), charge-dep.
    # Variable pt axis (same as failID) avoids empty bins at high probe pt.
    axes_probe_failHLT = [axis_eta, axis_pt_failID, axis_recoUT, axis_charge]
    cols_probe_failHLT = [
        "probeMuons_eta0",
        "probeMuons_pt0",
        "probeMuons_recoUT0",
        "probeMuons_charge0",
    ]
    # failIso: eta, pt(variable), recoUT -> Iso is 2D (pt, uT), charge-inclusive.
    axes_probe_failIso = [axis_eta, axis_pt_failID, axis_recoUT]
    cols_probe_failIso = [
        "probeMuons_eta0",
        "probeMuons_pt0",
        "probeMuons_recoUT0",
    ]

# Probe binning used to measure our own MC efficiency (effMC) for the in-situ
# muon efficiency method, defined centrally (shared with the single-muon
# histmaker). The genUT axis is needed for HLT and Iso effMC (sliced/summed
# appropriately in make_insitu_effMC.py).
axes_insitu_effMC, cols_insitu_effMC = muon_efficiencies_insitu.make_insitu_effMC_axes(
    args.eta[0], args.eta[1], args.eta[2]
)
# effMC probe pt window = the (fixed) effMC axis range, which spans the shared
# Chebyshev pt window insitu_pt_range
effMC_pt_lo = axes_insitu_effMC[1].edges[0]
effMC_pt_hi = axes_insitu_effMC[1].edges[-1]

# Per-cell uT quantile helpers (made once from the pre-step file). Each helper
# returns a quantile fraction in [0, 1) for the event's recoUT, given the
# event's (eta, pt[variable], [charge]) cell.
quantile_helper_failIso = None
quantile_helper_failHLT = None
if args.utQuantileFile is not None:
    quantile_helper_failIso = make_quantile_helper(
        args.utQuantileFile,
        ["recoUT"],
        ["eta", "pt"],
        name="utQuantileInput_failIso",
        processes=["Zmumu_2016PostVFP"],
    )[0]
    quantile_helper_failHLT = make_quantile_helper(
        args.utQuantileFile,
        ["recoUT"],
        ["eta", "pt", "charge"],
        name="utQuantileInput_failHLT",
        processes=["Zmumu_2016PostVFP"],
    )[0]


nominal_cols = args.axes

if args.csVarsHist:
    # in case CS variables are added to the main histogram, use optimized binning
    # CS variables will be binned in nxn quantiles; quantiles are computed in each bin of args.axes as provided by the quantile_file
    n_quantiles = 8
    all_axes["cosThetaStarll_quantile"] = hist.axis.Regular(
        n_quantiles,
        0,
        1,
        name="cosThetaStarll_quantile",
        underflow=False,
        overflow=False,
    )
    all_axes["phiStarll_quantile"] = hist.axis.Regular(
        n_quantiles,
        0,
        1,
        name="phiStarll_quantile",
        underflow=False,
        overflow=False,
    )

    quantile_file = f"{common.data_dir}/angularCoefficients/mz_dilepton_scetlib_dyturbo_CT18Z_N3p0LL_N2LO_Corr_maxFiles_m1_csQuantiles.hdf5"
    quantile_helper_csVars = make_quantile_helper(
        quantile_file,
        ["cosThetaStarll", "phiStarll"],
        ["ptll", "absYll"],
        name="nominal_csQuantiles",
        processes=["Zmumu_2016PostVFP"],
        n_quantiles=[n_quantiles],
    )

    nominal_cols += ["cosThetaStarll_quantile", "phiStarll_quantile"]

nominal_axes = [all_axes[a] for a in nominal_cols]

if args.unfolding:
    add_helicity_axis = "helicitySig" in args.unfoldingAxes

    if args.unfoldingInclusive:
        cutsmap = {"fiducial": "masswindow"}
    else:
        cutsmap = {
            "pt_min": args.pt[1],
            "pt_max": args.pt[2],
            "abseta_max": args.eta[2],
            "mass_min": mass_min,
            "mass_max": mass_max,
        }

    response_gen_edges = None
    response_corr_edges = None
    if args.responseGenBinning == "theoryCorr":
        if not args.theoryCorr or not args.poiAsNoi:
            raise ValueError(
                "--responseGenBinning theoryCorr needs --theoryCorr and --poiAsNoi "
                "(the reco x gen histogram only exists in the poi-as-noi path)"
            )
        # The correction is applied as a bin lookup on its own grid, so a response
        # on that grid folds a prediction of the same correction exactly. qT keeps
        # the correction's full range; |Y| stops at the gen acceptance edge.
        response_corr_edges = theory_corrections.get_corr_grid_edges(
            args.theoryCorr[0], "Z"
        )
        y_max = max(all_axes["yll"].edges)
        abs_y_edges = [e for e in response_corr_edges["absY"] if e <= y_max + 1e-9]
        if abs(abs_y_edges[-1] - y_max) > 1e-9:
            raise ValueError(
                f"The |Y| acceptance edge {y_max} is not an edge of the absY grid of "
                f"{args.theoryCorr[0]}"
            )
        response_gen_edges = {
            "ptVGen": list(response_corr_edges["qT"]),
            "absYVGen": abs_y_edges,
        }

    unfolder_z = unfolding_tools.UnfolderZ(
        reco_axes_edges={a: all_axes[a].edges for a in args.axes},
        unfolding_axes_names=args.unfoldingAxes,
        unfolding_levels=args.unfoldingLevels,
        poi_as_noi=args.poiAsNoi,
        fitresult=args.fitresult,
        cutsmap=cutsmap,
        response_gen_edges=response_gen_edges,
        response_corr_edges=response_corr_edges,
    )

    if not args.poiAsNoi:
        datasets = unfolding_tools.add_out_of_acceptance(datasets, group="Zmumu")

# define helpers
muon_prefiring_helper, muon_prefiring_helper_stat, muon_prefiring_helper_syst = (
    muon_prefiring.make_muon_prefiring_helpers(era=era)
)

if args.skipByHelicityCorrection:
    helicity_smoothing_helpers_procs = {}
else:
    procs = [
        p
        for p, grp in (("W", samples.wprocs), ("Z", samples.zprocs))
        if any(d.name in grp for d in datasets)
    ]
    helicity_smoothing_helpers_procs = (
        theory_corrections.make_helicity_smoothing_helpers(
            args.pdfs, args.theoryCorr, procs=procs
        )
    )

if args.mllRegions:
    mll_regions_axes = [
        hist.axis.Variable(args.mllRegions, name="mll"),
        hist.axis.Variable(
            [20, 25, 30, 35, 40, 45, 50, 55, 60, 70, 80, 100, 150], name="ptll"
        ),
        hist.axis.Regular(24, -2.4, 2.4, name="yll"),
        hist.axis.Regular(
            20, -1.0, 1.0, name="cosThetaStarll", underflow=False, overflow=False
        ),
    ]
    mll_regions_cols = [a.name for a in mll_regions_axes]

if args.muonEfficiencyHists:
    # binning of the 3D tag-and-probe scale factors (iso3DSFVQT*.root, trigger*3DSFVQT*.root)
    muon_eff_axes = [
        hist.axis.Regular(48, -2.4, 2.4, name="eta"),
        hist.axis.Variable(
            [24, 26, 28, 30, 32, 34, 36, 38, 40, 42, 44, 47, 50, 55, 60, 65], name="pt"
        ),
        binning.axis_charge,
        hist.axis.Variable(
            [-30, -15, -10, -5, 0, 5, 10, 15, 30, 40, 50, 60, 70, 80, 90, 100],
            name="ut",
        ),
        hist.axis.Boolean(name="passID"),
        hist.axis.Boolean(name="passTrigger"),
        hist.axis.Boolean(name="passIso"),
        hist.axis.Variable(
            [2, 2.95, 3.25, 3.55, 3.8, 9.2, 10.5, 50, 60, 120], name="mll"
        ),
    ]
    # the same efficiencies vs the distance to the second muon and the hadronic activity around the
    # muon (passing ID only, no charge, coarser eta)
    muon_eff_activity_axes = [
        hist.axis.Regular(12, -2.4, 2.4, name="eta", underflow=False, overflow=False),
        hist.axis.Variable(
            [24, 26, 28, 30, 32, 34, 36, 38, 40, 42, 44, 47, 50, 55, 60, 65],
            name="pt",
            underflow=False,
            overflow=False,
        ),
        hist.axis.Variable(
            [-30, -15, -10, -5, 0, 5, 10, 15, 30, 40, 50, 60, 70, 80, 90, 100],
            name="ut",
        ),
        hist.axis.Boolean(name="passTrigger"),
        hist.axis.Boolean(name="passIso"),
        hist.axis.Variable(
            [2, 2.95, 3.25, 9.2, 10.5, 50, 60, 120],
            name="mll",
            underflow=False,
            overflow=False,
        ),
        hist.axis.Variable(
            [0, 0.1, 0.2, 0.3, 0.4, 0.6, 1.0], name="dRll", underflow=False
        ),
        hist.axis.Variable(
            [0, 0.02, 0.05, 0.1, 0.2, 0.4, 0.8, 1.6], name="jetActivity"
        ),
    ]
    muon_eff_activity_cols = [
        "firstMuons_eta0",
        "firstMuons_pt0",
        "firstMuons_uTreco0",
        "firstMuons_passTrigger0",
        "firstMuons_passIso0",
        "mll",
        "dRll",
        "firstMuons_jetActivity0",
    ]
    # candidates for a local variable that makes the efficiencies independent of the event topology
    # (passing ID only, no charge, coarse eta-pt-uT): the hadronic activity in the jet of the muon,
    # its distance to the muon, and the activity in other jets around the muon
    muon_eff_local_axes = [
        hist.axis.Regular(12, -2.4, 2.4, name="eta", underflow=False, overflow=False),
        hist.axis.Variable(
            [24, 30, 36, 42, 50, 65], name="pt", underflow=False, overflow=False
        ),
        hist.axis.Variable([-30, -15, 0, 15, 30, 50, 70, 100], name="ut"),
        hist.axis.Boolean(name="passTrigger"),
        hist.axis.Boolean(name="passIso"),
        hist.axis.Variable(
            [2, 2.95, 3.25, 9.2, 10.5, 50, 60, 120],
            name="mll",
            underflow=False,
            overflow=False,
        ),
        # fine bins where the isolation efficiency falls steeply
        hist.axis.Variable(
            [0, 0.02, 0.05, 0.075, 0.1, 0.125, 0.15, 0.175, 0.2, 0.25, 0.3, 0.4, 0.6, 0.8, 1.6],
            name="jetActivity",
        ),
        hist.axis.Variable([0, 0.1, 0.2, 0.3, 0.45], name="dRhad", underflow=False),
        hist.axis.Variable(
            [0, 0.1, 0.3, 0.6, 1.0, 2.0], name="outActivity", underflow=False
        ),
    ]
    muon_eff_local_cols = [
        "firstMuons_eta0",
        "firstMuons_pt0",
        "firstMuons_uTreco0",
        "firstMuons_passTrigger0",
        "firstMuons_passIso0",
        "mll",
        "firstMuons_jetActivityJEC0",
        "firstMuons_dRhad0",
        "firstMuons_outActivity0",
    ]
    # the same efficiencies vs the dimuon kinematics, with the mass in fine logarithmic bins, to test
    # combinations of uT, pT(mumu), dR(mumu) and the mass (e.g. uT / m) as efficiency variables
    _kin_axes_muon = [
        hist.axis.Regular(12, -2.4, 2.4, name="eta", underflow=False, overflow=False),
        hist.axis.Variable(
            [24, 30, 36, 42, 50, 65], name="pt", underflow=False, overflow=False
        ),
        hist.axis.Regular(26, -30, 100, name="ut"),
    ]
    _kin_axes_pass = [
        hist.axis.Boolean(name="passTrigger"),
        hist.axis.Boolean(name="passIso"),
        hist.axis.Variable(
            [2.0 * 2.0 ** (i / 8.0) for i in range(49)],
            name="mll",
            underflow=False,
            overflow=False,
        ),
    ]
    _kin_cols = lambda *v: [
        "firstMuons_eta0",
        "firstMuons_pt0",
        *v,
        "firstMuons_passTrigger0",
        "firstMuons_passIso0",
        "mll",
    ]
    # coarse mass bins that separate the samples, for variables that do not involve the mass
    _kin_axis_mll_coarse = hist.axis.Variable(
        [2, 2.7, 3.5, 8.5, 10.5, 11.5, 50, 60, 128],
        name="mll",
        underflow=False,
        overflow=False,
    )
    _kin_axis_ptll = hist.axis.Variable(
        [0, 5, 10, 15, 20, 25, 30, 35, 40, 50, 60, 80, 100, 150],
        name="ptll",
        underflow=False,
    )
    # (name, axes, columns)
    muon_eff_kin_hists = [
        (
            "muonEffKin_trigMuon",
            [*_kin_axes_muon, _kin_axis_ptll, *_kin_axes_pass],
            _kin_cols("firstMuons_uTreco0", "ptll"),
        ),
        (
            "muonEffKinDR_trigMuon",
            [
                *_kin_axes_muon,
                hist.axis.Variable(
                    [0, 0.1, 0.2, 0.3, 0.4, 0.6, 1.0, 2.0, 3.0],
                    name="dRll",
                    underflow=False,
                ),
                *_kin_axes_pass,
            ],
            _kin_cols("firstMuons_uTreco0", "dRll"),
        ),
    ]
    # split by the origin of the onium: 0 direct, 1 from a chi state, 2 from a higher 3S1 state
    muon_eff_kin_hists.append(
        (
            "muonEffKinProd_trigMuon",
            [
                *_kin_axes_muon,
                hist.axis.Integer(0, 3, name="prod", underflow=False, overflow=False),
                *_kin_axes_pass,
            ],
            _kin_cols("firstMuons_uTreco0", "oniumProd"),
        )
    )
    # recoil-based versions of uT: the boson from the hadronic recoil (MET + both muons) instead of
    # the dimuon, projected on the muon ("utRec" = -u_parallel with respect to the muon)
    for _met in ("DeepMETPVRobust", "RawMET"):
        muon_eff_kin_hists.append(
            (
                f"muonEffKinRecoil{_met}_trigMuon",
                [
                    *_kin_axes_muon,
                    hist.axis.Regular(26, -30, 100, name="utRec"),
                    *_kin_axes_pass[:2],
                    _kin_axis_mll_coarse,
                ],
                _kin_cols("firstMuons_uTreco0", f"firstMuons_uTrec{_met}0"),
            )
        )
    # the recoil component along the dimuon direction, sign flipped ("uparB" = ptll for a perfectly
    # measured recoil), against ptll
    muon_eff_kin_hists.append(
        (
            "muonEffKinRecoilBoson_trigMuon",
            [
                *_kin_axes_muon[:2],
                _kin_axis_ptll,
                hist.axis.Variable(
                    [-20, -10, 0, 5, 10, 15, 20, 25, 30, 35, 40, 50, 60, 80, 100, 150],
                    name="uparB",
                ),
                *_kin_axes_pass[:2],
                _kin_axis_mll_coarse,
            ],
            _kin_cols("ptll", "uparBosonDeepMETPVRobust"),
        )
    )
    muon_eff_cols = [
        "firstMuons_eta0",
        "firstMuons_pt0",
        "firstMuons_charge0",
        "firstMuons_uTreco0",
        "firstMuons_passID0",
        "firstMuons_passTrigger0",
        "firstMuons_passIso0",
        "mll",
    ]

# extra axes which can be used to label tensor_axes
if args.binnedScaleFactors:
    logger.info("Using binned scale factors and uncertainties")
    # might never use it really anymore, but let's warn the user that this is obsolete
    logger.warning(
        "Only SF with no uT dependence are implemented, and the treatment for trigger is like Wlike"
    )
    # add usePseudoSmoothing=True for tests with Asimov
    muon_efficiency_helper, muon_efficiency_helper_syst, muon_efficiency_helper_stat = (
        muon_efficiencies_binned.make_muon_efficiency_helpers_binned(
            filename=args.sfFile, era=era, max_pt=args.pt[2], is_w_like=True
        )
    )
elif not args.singleMuonUpsilonSkim and (not args.zCompanionVeto or any(not d.is_data for d in datasets)):
    logger.info("Using smoothed scale factors and uncertainties")
    # in-situ mode floats ID/HLT/Iso in the fit, so the external SF keeps only
    # reco+tracking; T&P mode uses the full tag-and-probe steps (defaults)
    insitu_effSteps = (
        dict(baseEff_types=["reco", "tracking"], trigEff_types=[], isoEff_types=[])
        if insituMode
        else {}
    )
    muon_efficiency_helper, muon_efficiency_helper_syst, muon_efficiency_helper_stat = (
        muon_efficiencies_smooth.make_muon_efficiency_helpers_smooth(
            filename=args.sfFile,
            era=era,
            max_pt=args.pt[2],
            what_analysis=thisAnalysis,
            nominal_only=args.zCompanionVeto,
            isoEfficiencySmoothing=args.isoEfficiencySmoothing,
            smooth3D=args.smooth3dsf,
            isoDefinition=args.isolationDefinition,
            **insitu_effSteps,
        )
    )
if relaxedNonTrigMuon and (not args.singleMuonUpsilonSkim or not datasets[0].is_data):
    # scale factors of the triggering muon only, as in the W analysis
    muon_efficiency_helper_trigMuon, _, _ = (
        muon_efficiencies_smooth.make_muon_efficiency_helpers_smooth(
            filename=args.sfFile,
            era=era,
            max_pt=args.pt[2],
            what_analysis=ROOT.wrem.AnalysisType.Wmass,
            isoEfficiencySmoothing=args.isoEfficiencySmoothing,
            smooth3D=args.smooth3dsf,
            isoDefinition=args.isolationDefinition,
            nominal_only=bool(args.singleMuonUpsilonSkim),
        )
    )
logger.info(f"SF file: {args.sfFile}")

# In-situ muon efficiency helpers (ID/HLT/Iso floated as Chebyshev polynomials).
# Built only when the MC-efficiency file is provided; the first pass that
# produces that file (via the effMCprobe_* histograms) runs without it.
(
    muon_insitu_efficiency_helper,
    muon_insitu_central_helper,
    insitu_parameter_labels,
) = muon_efficiencies_insitu.setup_muon_insitu_helpers(
    args.insituEffMCFile,
    args.insituSFFile,
    args.makeInsituEffMC,
)

muon_efficiency_helper_syst_altBkg = {}
for es in ([] if args.singleMuonUpsilonSkim or args.zCompanionVeto else common.muonEfficiency_altBkgSyst_effSteps):
    altSFfile = args.sfFile.replace(".root", "_altBkg.root")
    logger.info(f"Additional SF file for alternate syst with {es}: {altSFfile}")
    muon_efficiency_helper_syst_altBkg[es] = (
        muon_efficiencies_smooth.make_muon_efficiency_helpers_smooth_altSyst(
            filename=altSFfile,
            era=era,
            what_analysis=thisAnalysis,
            max_pt=args.pt[2],
            effStep=es,
        )
    )

pileup_helper = pileup.make_pileup_helper(era=era)
vertex_helper = vertex.make_vertex_helper(era=era)

calib_filepaths = common.calib_filepaths
closure_filepaths = common.closure_filepaths
diff_weights_helper = (
    muon_calibration.make_response_weight_helper(args)
    if (args.muonScaleVariation == "smearingWeightsSplines" or args.validationHists)
    else None
)
(
    mc_jpsi_crctn_helper,
    data_jpsi_crctn_helper,
    mc_jpsi_crctn_unc_helper,
    data_jpsi_crctn_unc_helper,
) = muon_calibration.make_jpsi_crctn_helpers(
    calib_filepaths,
    muon_corr_mc=args.muonCorrMC,
    muon_corr_data=args.muonCorrData,
    scale_var_method=args.muonScaleVariation,
    scale_A=args.scale_A,
    scale_e=args.scale_e,
    scale_M=args.scale_M,
    make_uncertainty_helper=True,
    smearing=not args.noSmearing,
)
z_non_closure_parametrized_helper, z_non_closure_binned_helper = (
    muon_calibration.make_Z_non_closure_helpers(
        args, calib_filepaths, closure_filepaths
    )
)

mc_calibration_helper, data_calibration_helper, calibration_uncertainty_helper = (
    muon_calibration.make_muon_calibration_helpers(args, era=era)
)

closure_unc_helper = muon_calibration.make_closure_uncertainty_helper(
    common.closure_filepaths["parametrized"],
    scale_var_method=args.muonScaleVariation,
    smearing=not args.noSmearing,
)
closure_unc_helper_A = muon_calibration.make_uniform_closure_uncertainty_helper(
    0,
    common.correlated_variation_base_size["A"],
    scale_var_method=args.muonScaleVariation,
    smearing=not args.noSmearing,
)
closure_unc_helper_M = muon_calibration.make_uniform_closure_uncertainty_helper(
    2,
    common.correlated_variation_base_size["M"],
    scale_var_method=args.muonScaleVariation,
    smearing=not args.noSmearing,
)

smearing_helper, smearing_uncertainty_helper = (
    (None, None)
    if args.noSmearing
    else muon_calibration.make_muon_smearing_helpers(
        scale_var_method=args.muonScaleVariation,
    )
)

folded_response_helpers = (
    muon_calibration.make_folded_response_helpers(
        diff_weights_helper,
        resolution_helper=smearing_uncertainty_helper,
        scale_helpers={
            "muonScaleSyst_responseWeights": data_jpsi_crctn_unc_helper,
            "muonScaleClosSyst_responseWeights": closure_unc_helper,
            "muonScaleClosASyst_responseWeights": closure_unc_helper_A,
            "muonScaleClosMSyst_responseWeights": closure_unc_helper_M,
        },
        ipw=args.muonResponseFoldedPWindowFloor > 0,
        pwindow_floor=max(args.muonResponseFoldedPWindowFloor, 0.0),
        n_legs=2,
    )
    if args.muonResponseFolded
    else None
)

smearinggradhelper = muon_calibration.make_smearing_grad_helper()

bias_helper = muon_calibration.make_muon_bias_helpers(args)

(
    pixel_multiplicity_helper,
    pixel_multiplicity_uncertainty_helper,
    pixel_multiplicity_uncertainty_helper_stat,
) = muon_calibration.make_pixel_multiplicity_helpers(
    reverse_variations=args.reweightPixelMultiplicity,
    weights=args.pixelMultiplicityWeights,
    require_pixel_hits=args.requirePixelHits,
)

if args.nToysMC > 0:
    seed_data = 2 * args.randomSeedForToys
    seed_mc = 2 * args.randomSeedForToys + 1
    toy_helper_data = ROOT.wrem.ToyHelper(
        args.nToysMC, seed_data, 1, ROOT.ROOT.GetThreadPoolSize()
    )
    toy_helper_mc = ROOT.wrem.ToyHelper(
        args.nToysMC,
        seed_mc,
        args.varianceScalingForToys,
        ROOT.ROOT.GetThreadPoolSize(),
    )
    axis_toys = hist.axis.Integer(
        0, args.nToysMC, underflow=False, overflow=False, name="toys"
    )
if args.splitSampleInN > 1:
    seed_mc_split = 2 * args.randomSeedForSplit + 2
    rand_helper_mc = ROOT.wrem.RandomUniformHelper(
        args.splitSampleInN, seed_mc_split, ROOT.ROOT.GetThreadPoolSize()
    )
    axis_split = hist.axis.Integer(
        0,
        args.splitSampleInN,
        underflow=False,
        overflow=False,
        name="sample_split",
    )
if args.jackknifeN > 0:
    seed_mc_jackknife = 2 * args.randomSeedForJackknife + 1
    jackknife_helper = ROOT.wrem.JackknifeHelper(
        args.jackknifeN,
        args.jackknifeEfficiency,
        seed_mc_jackknife,
        ROOT.ROOT.GetThreadPoolSize(),
    )
    axis_jackknife = hist.axis.Integer(
        0, args.jackknifeN, underflow=False, overflow=False, name="jackknife_sample"
    )

procs_v = [d.name for d in datasets if d.name in samples.vprocs]
theory_corrs = [*args.theoryCorr, *args.ewTheoryCorr]
corr_helpers = theory_corrections.load_corr_helpers(procs_v, theory_corrs)
if args.quarkMassCorr:
    procs_z = [d.name for d in datasets if d.name in samples.zprocs]
    corr_helpers_quark_mass = theory_corrections.load_corr_helpers(
        procs_z, args.quarkMassCorr
    )
    for proc, helper_map in corr_helpers_quark_mass.items():
        corr_helpers.setdefault(proc, {})
        corr_helpers[proc].update(helper_map)

# recoil calibration inputs and validation histograms (--recoilHists), as in the W-like
recoilHelper = None
if (args.recoilHists or args.zCompanionVeto) and not args.noRecoil:
    from wremnants.production import recoil_tools

    recoilHelper = recoil_tools.Recoil("highPU", args, flavor="mumu")


def book_upsilon_validation(df, results, truth_shape):
    """Book the helicity Jacobian and its fixed contribution in each visible projection."""
    pt_bin = "upsilon_unfolded_gen_pt_bin"
    y_bin = "upsilon_unfolded_gen_absy_bin"
    df = df.Define("upsilonGenSupport", f"{pt_bin} < 0 || {y_bin} < 0 ? 0 : ({pt_bin} == 0 ? 1 : 2)")
    df = df.Define("negativeUpsilonWeight", "upsilon_unfolded_weight < 0")
    df = df.Define(
        "upsilonHelicityDerivatives",
        """
        Eigen::TensorFixedSize<double, Eigen::Sizes<4>> derivatives;
        for (int h = 0; h < 4; ++h)
            derivatives(h) = original_spectrum_weight * upsilon_unfolded_dweight_dH[h];
        return derivatives;
        """,
    )
    truth_axes = [
        hist.axis.Integer(0, n, name=name, underflow=False, overflow=False)
        for n, name in zip(truth_shape, ("genPtBin", "genAbsYBin"))
    ]
    helicity = hist.axis.Integer(0, 4, name="helicity", underflow=False, overflow=False)
    support = hist.axis.Integer(0, 3, name="genSupport", underflow=False, overflow=False)
    negative = hist.axis.Boolean(name="negativeWeight")
    mass = mll_regions_axes[0]
    for observable in mll_regions_axes[1:]:
        # The published stack projections integrate all ptll flows, and the
        # regular bins of yll and cosThetaStarll when projecting those axes out.
        projected = df
        for axis in mll_regions_axes[1:]:
            if axis.name not in (observable.name, "ptll"):
                projected = projected.Filter(f"{axis.name} >= {axis.edges[0]} && {axis.name} < {axis.edges[-1]}")
        axes = [mass, observable]
        cols = [mass.name, observable.name]
        results.append(
            projected.Filter("upsilonGenSupport > 0").HistoBoost(
                f"nominal_mllRegions_dH_{observable.name}", [*axes, *truth_axes],
                [*cols, pt_bin, y_bin, "upsilonHelicityDerivatives"], tensor_axes=[helicity],
                storage=hist.storage.Double(),
            )
        )
        results.append(
            projected.HistoBoost(
                f"nominal_mllRegions_support_{observable.name}", [*axes, support, negative],
                [*cols, "upsilonGenSupport", "negativeUpsilonWeight", "nominal_weight"],
            )
        )


def book_upsilon_rows(df, dataset):
    """Keep the native candidate and weight after all reconstruction filters."""
    sel = df.Filter("mll >= 8.8 && mll < 10.8 && absYll < 2.4")
    # Preserve the branch names consumed by the Upsilon skim readers.
    sel = sel.Define("trigMuons_pt0", "firstMuons_pt0").Define("nonTrigMuons_pt0", "secondMuons_pt0")
    columns = ["run", "luminosityBlock", "event", "mll", "ptll", "absYll",
               "cosThetaStarll", "phiStarll", "nominal_weight", "trigMuons_pt0", "nonTrigMuons_pt0"]
    if not dataset.is_data and args.smooth3dsf:
        # Snapshot canonicalizes aliases. The TnP momentum can alias the tag
        # momentum already in the skim, so give the efficiency inputs distinct columns.
        for output, source in (("singleMuTagEfficiencyPt","firstMuons_tnpPt0"),
                               ("singleMuTagEfficiencySAPt","firstMuons_SApt0"),
                               ("singleMuTagEfficiencyUT","firstMuons_tnpUT0")):
            sel = sel.Define(output, source)
            columns.append(output)
    if sel.HasColumn("singleMuTruthValid"):
        columns.extend("singleMuTruth" + name for name in ("Valid", "Pt", "AbsY", "Mass", "Cos", "Phi"))
    if sel.HasColumn("singleMuDYVariations"):
        columns.append("singleMuDYVariations")
    if not dataset.is_data:
        muons = ["Muon_correctedEta", "Muon_correctedPt", "Muon_correctedPhi",
                 "Muon_correctedCharge", "Muon_looseId", "unity"]
        sel = sel.Define("singleMuPrefireStat", muon_prefiring_helper_stat, muons)
        sel = sel.Define("singleMuPrefireSyst", muon_prefiring_helper_syst, muons)
        sel = sel.Define("singleMuPrefire", """
            ROOT::VecOps::RVec<float> r;
            for (int i = 0; i < singleMuPrefireStat.dimension(0); ++i)
                for (int j = 0; j < 2; ++j) r.push_back(singleMuPrefireStat(i,j));
            r.push_back(singleMuPrefireSyst(0)); r.push_back(singleMuPrefireSyst(1));
            return r;""")
        sel = sel.Define("singleMuEcalPrefire", """
            if (L1PreFiringWeight_ECAL_Nom == 0) return ROOT::VecOps::RVec<float>{1.f,1.f};
            return ROOT::VecOps::RVec<float>{L1PreFiringWeight_ECAL_Dn / L1PreFiringWeight_ECAL_Nom,
                                             L1PreFiringWeight_ECAL_Up / L1PreFiringWeight_ECAL_Nom};""")
        columns.extend(["singleMuPrefire", "singleMuEcalPrefire"])
    opts = ROOT.RDF.RSnapshotOptions()
    opts.fLazy = True
    skim_handles.append(sel.Snapshot("Events", str(Path(skim_job["directory"]) / "events.part.root"), columns, opts))


def build_graph(df, dataset):
    logger.info(f"build graph for dataset: {dataset.name}")
    results = []
    df = nano_compat.define_nano_compat(df, args.nanoVersion)
    isW = dataset.name in samples.wprocs
    isZ = dataset.name in samples.zprocs
    isWorZ = isW or isZ

    if isWorZ:
        helicity_smoothing_helpers = theory_corrections.get_helicity_smoothing_helpers(
            helicity_smoothing_helpers_procs, dataset.name
        )
    else:
        helicity_smoothing_helpers = {}

    cvh_helper = data_calibration_helper if dataset.is_data else mc_calibration_helper
    jpsi_helper = data_jpsi_crctn_helper if dataset.is_data else mc_jpsi_crctn_helper
    if dataset.is_data:
        df = df.DefinePerSample("weight", "1.0")
    else:
        df = df.Define("weight", "std::copysign(1.0, genWeight)")

    df = df.DefinePerSample("unity", "1.0")
    df = df.Define(
        "isEvenEvent", f"event % 2 {'!=' if args.flipEventNumberSplitting else '=='} 0"
    )

    if args.nToysMC > 0:
        if dataset.is_data:
            df = df.Define("toyIdxs", toy_helper_data, ["rdfslot_"])
        else:
            df = df.Define("toyIdxs", toy_helper_mc, ["rdfslot_"])

    if args.splitSampleInN > 1 and not dataset.is_data:
        df = df.Define("sample_n", rand_helper_mc, ["rdfslot_"])

    if args.jackknifeN > 0 and not dataset.is_data:
        df = df.Define("jackknife_sample", jackknife_helper, ["rdfslot_"])

    weightsum = df.SumAndCount("weight")
    if args.singleMuonUpsilonSkim:
        df = book_truth(df, results, dataset, args)

    if args.upsilonUnfolded and dataset.name in UNFOLDED_UPSILON_SAMPLES:
        df = define_upsilon_weight(df, dataset.name, args.upsilonUnfolded)
        # The sample cross section and its inclusive signed normalization refer
        # to the original filtered production. Only histogram fills receive
        # the differential correction, through the nominal theory weight.
        df = df.Alias("extra_weight", "upsilon_unfolded_weight")

    axes = nominal_axes
    cols = nominal_cols

    if args.addRunAxis and dataset.is_data:
        run_edges = binning.run_edges
        axes = [
            *axes,
            hist.axis.Variable(
                run_edges + 0.5, name="run", underflow=False, overflow=False
            ),
        ]
        cols = [*cols, "run"]

    if args.unfolding and dataset.group == "Zmumu":
        df = unfolder_z.add_gen_histograms(
            args,
            df,
            results,
            dataset,
            corr_helpers,
            helicity_smoothing_helpers=helicity_smoothing_helpers,
        )

        if not unfolder_z.poi_as_noi:
            axes = [
                *nominal_axes,
                *unfolder_z.unfolding_axes[unfolder_z.unfolding_levels[-1]],
            ]
            cols = [
                *nominal_cols,
                *unfolder_z.unfolding_cols[unfolder_z.unfolding_levels[-1]],
            ]

    if args.xnormOnly:
        return results, weightsum

    if not args.noAuxiliaryHistograms and isZ and len(auxiliary_gen_axes):
        # gen level variables before selection
        df_gen = df
        df_gen = df_gen.DefinePerSample("exp_weight", "1.0")
        df_gen = theory_corrections.define_theory_weights_and_corrs(
            df_gen,
            dataset.name,
            corr_helpers,
            args,
            helicity_smoothing_helpers=helicity_smoothing_helpers,
        )

        for obs in auxiliary_gen_axes:
            results.append(
                df_gen.HistoBoost(
                    f"gen_{obs}", [all_axes[obs]], [obs, "nominal_weight"]
                )
            )
            systematics.add_theory_hists(
                results,
                df_gen,
                args,
                dataset.name,
                corr_helpers,
                helicity_smoothing_helpers,
                [all_axes[obs]],
                [obs],
                base_name=f"gen_{obs}",
                for_wmass=False,
            )

    if isWorZ:
        # before the selection, for the generator-level normalisation of the parton shower variations
        df_prefsr = generator_level_definitions.define_prefsr_vars(df)

    df = muon_selections.veto_electrons(df)
    df = muon_selections.apply_met_filters(df)

    df = muon_calibration.define_corrected_muons(
        df, cvh_helper, jpsi_helper, args, dataset, smearing_helper, bias_helper
    )

    # Fork for the tag-unbiased effMC (per-charge gen-matched probes) BEFORE the
    # event HLT filter: an unbiased failHLT denominator must not be conditioned
    # on whether the partner muon fired the trigger. The HLT filter is applied
    # to the main flow right below, so the main flow (including the tag-based
    # effMCprobe_* fills) is unchanged: defines are lazy, so moving the filter
    # after define_corrected_muons costs nothing.
    df_unbiased = None
    if args.makeInsituEffMC and not dataset.is_data:
        df_unbiased = df

    if not args.muonEfficiencyHists:
        df = df.Filter(muon_selections.hlt_string(era))
    if args.cvhBadModules == "veto":
        # CVH refit efficiency holes (badly aligned modules, incl. TIB-L2 detId
        # 369141860): remove the affected (eta,phi') rectangles from data and MC
        # alike, so the data-only refit inefficiency needs no correction.
        # Disabled by the checks above when measuring that inefficiency.
        df = muon_efficiencies_cvh.apply_bad_module_veto(df, etaCut=args.vetoRecoEta)

    if relaxedNonTrigMuon:
        # exactly two muons with loose ID above the non-triggering muon threshold
        # (global or tracker muons, no standalone requirement)
        df = muon_selections.select_veto_muons(
            df,
            nMuons=2,
            ptCut=args.nonTrigMuonPt,
            etaCut=args.vetoRecoEta,
            dxybsCut=args.dxybsVeto if args.dxybsVeto > 0 else args.dxybs,
            useGlobalOrTrackerVeto=True,
            tightGlobalOrTracker=False,
        )
    else:
        df = muon_selections.select_veto_muons(
            df,
            nMuons=-1 if insituMode else 2,
            etaCut=args.vetoRecoEta,
            staPtCut=args.vetoRecoStaPt,
            dxybsCut=args.dxybsVeto if args.dxybsVeto > 0 else args.dxybs,
        )
    isoThreshold = args.isolationThreshold
    # Tag-and-probe-aligned probe collection for the in-situ efficiency method:
    # the T&P IDIP denominator (Steve.py BasicProbe_Muons) is the good global
    # muon WITHOUT the looseId / dxybs veto cuts, which belong to the IDIP
    # numerator (mediumId embeds looseId). Muon_correctedCharge != -99 is kept
    # as a technical exception: those muons have no valid corrected kinematics.
    # (Also used by the tag-unbiased effMC branch below.)
    insituProbe_expr = (
        "Muon_isGoodGlobal && Muon_correctedCharge != -99 "
        "&& Muon_correctedPt > 26 && abs(Muon_correctedEta) < 2.4"
    )
    if insituMode:
        df = df.Define("insituProbeMuons", insituProbe_expr)
        df = df.Filter("Sum(insituProbeMuons) == 2")
        # probes may fail the good-muon ID: require >= 1 good (tag) muon and
        # build the two collections from the probe denominator so the probe
        # leg survives
        df = muon_selections.select_good_muons(
            df,
            args.pt[1],
            args.pt[2],
            nMuons=1,
            use_trackerMuons=args.trackerMuons,
            use_isolation=False,
            isoBranch=isoBranch,
            isoThreshold=isoThreshold,
            requirePixelHits=args.requirePixelHits,
            dxybsCut=args.dxybs,
            condition=">=",
        )
        if args.insituMassStudy or fail_mass_axis is not None:
            df = insitu_mass.define_pair(df)
        else:
            df = muon_selections.define_two_muons(
                df,
                dilepton=True,
                muons="insituProbeMuons",
                same_sign_charge=sameSignCharge,
            )
    else:
        passIsoBoth = args.muonIsolation[0] + args.muonIsolation[1] == 2 and not relaxedNonTrigMuon
        df = muon_selections.select_good_muons(
            df,
            args.pt[1],
            args.pt[2],
            nMuons=-1 if relaxedNonTrigMuon else 2,
            use_trackerMuons=args.trackerMuons,
            use_isolation=passIsoBoth,
            isoBranch=isoBranch,
            isoThreshold=isoThreshold,
            requirePixelHits=args.requirePixelHits,
            dxybsCut=args.dxybs,
            requireID=not args.muonEfficiencyHists,
        )
        if relaxedNonTrigMuon:
            # the triggering muon from the good muons, the other one from the veto muons
            # above the lower threshold
            secondSelection = (
                f"vetoMuons && Muon_correctedPt > {args.nonTrigMuonPt} "
                f"&& Muon_correctedPt < {args.pt[2]} && abs(Muon_dxybs) < {args.dxybs}"
            )
            if args.nonTrigMuonId == "medium":
                secondSelection += " && Muon_mediumId"
            df = df.Define("relaxedPartnerMuons", secondSelection)
        df = muon_selections.define_two_muons(
            df,
            dilepton=useDileptonTriggerSelection,
            muons="goodMuons",
            selection_second="relaxedPartnerMuons" if relaxedNonTrigMuon else None,
            same_sign_charge=sameSignCharge,
        )
        # iso cut applied here, if requested, because it needs the muon collections
        if not passIsoBoth:
            df = muon_selections.apply_iso_muons(
                df,
                args.muonIsolation[0],
                args.muonIsolation[1],
                isoBranch,
                isoThreshold,
                name_first="firstMuons",
                name_second="secondMuons",
            )

    # per-leg isolation flags, needed by the full T&P SF helpers and their
    # effStat/effSyst variations; in in-situ mode only by the effMC pre-step
    df = df.Define(
        "firstMuons_passIso0", f"{isoBranch}[firstMuons][0] < {isoThreshold}"
    )
    df = df.Define(
        "secondMuons_passIso0", f"{isoBranch}[secondMuons][0] < {isoThreshold}"
    )

    df = muon_selections.select_z_candidate(
        df, mass_min, mass_max, name_first="firstMuons", name_second="secondMuons"
    )

    df = muon_selections.select_standalone_muons(
        df, dataset, args.trackerMuons, "firstMuons"
    )
    if not relaxedNonTrigMuon:
        df = muon_selections.select_standalone_muons(
            df, dataset, args.trackerMuons, "secondMuons"
        )

    if useDileptonTriggerSelection:
        # both legs trigger-matched (OR), defines per-leg passTrigger0 flags;
        # first = negative muon by construction
        df = muon_selections.apply_triggermatching_muon(
            df, dataset, "firstMuons", "secondMuons", era=era
        )
        df = df.Alias("muonsMinus_pt0", "firstMuons_pt0")
        df = df.Alias("muonsPlus_pt0", "secondMuons_pt0")
        df = df.Alias("muonsMinus_eta0", "firstMuons_eta0")
        df = df.Alias("muonsPlus_eta0", "secondMuons_eta0")
        df = df.Alias("muonsMinus_mom4", "firstMuons_mom4")
        df = df.Alias("muonsPlus_mom4", "secondMuons_mom4")
    else:
        if args.muonEfficiencyHists:
            # the HLT and its match to the muon, recorded instead of required
            df = df.Define(
                "goodTrigObjs",
                f"wrem::goodMuonTriggerCandidate<wrem::Era::Era_{era}>(TrigObj_id,TrigObj_filterBits)",
            )
            df = df.Define(
                "firstMuons_passTrigger0",
                f"({muon_selections.hlt_string(era)}) && wrem::hasTriggerMatch(firstMuons_eta0,firstMuons_phi0,TrigObj_eta[goodTrigObjs],TrigObj_phi[goodTrigObjs])",
            )
            df = df.Define("firstMuons_passID0", "Muon_mediumId[firstMuons][0]")
            df = df.Define(
                "dRll",
                "std::sqrt(wrem::deltaR2(firstMuons_eta0, firstMuons_phi0, secondMuons_eta0, secondMuons_phi0))",
            )
            # hadronic activity in the jet of the muon: the jet pt over the muon pt minus 1
            # (Muon_jetRelIso, PF isolation if there is no matched jet), without the second
            # muon if it is clustered into the same jet
            df = df.Define(
                "firstMuons_jetActivity0",
                """int i = ROOT::VecOps::ArgMax(firstMuons); int j = ROOT::VecOps::ArgMax(secondMuons);
                float act = Muon_jetRelIso[i];
                if (Muon_jetIdx[i] >= 0 && Muon_jetIdx[i] == Muon_jetIdx[j]) act -= Muon_pt[j] / Muon_pt[i];
                return act;""",
            )
            # the same, with the second muon subtracted at the jet energy scale (it enters
            # Muon_jetRelIso times the jet energy correction)
            df = df.Define("firstMuons_idx0", "int(ROOT::VecOps::ArgMax(firstMuons))")
            df = df.Define("secondMuons_idx0", "int(ROOT::VecOps::ArgMax(secondMuons))")
            df = df.Define("firstMuons_jetIdx0", "int(Muon_jetIdx[firstMuons_idx0])")
            df = df.Define(
                "firstMuons_partnerInJet0",
                "firstMuons_jetIdx0 >= 0 && Muon_jetIdx[secondMuons_idx0] == firstMuons_jetIdx0",
            )
            df = df.Define(
                "firstMuons_jetActivityJEC0",
                """float act = Muon_jetRelIso[firstMuons_idx0];
                if (firstMuons_partnerInJet0) act -= Muon_pt[secondMuons_idx0] / (1. - Jet_rawFactor[firstMuons_jetIdx0]) / Muon_pt[firstMuons_idx0];
                return act;""",
            )
            # distance between the muon and the hadronic rest of its jet (raw jet minus the
            # muons); 9 if there is no jet or no rest
            df = df.Define(
                "firstMuons_dRhad0",
                """if (firstMuons_jetIdx0 < 0) return 9.f;
                const int J = firstMuons_jetIdx0;
                const double raw = 1. - Jet_rawFactor[J];
                ROOT::Math::PxPyPzEVector rest(ROOT::Math::PtEtaPhiMVector(Jet_pt[J] * raw, Jet_eta[J], Jet_phi[J], Jet_mass[J] * raw));
                rest -= ROOT::Math::PxPyPzEVector(ROOT::Math::PtEtaPhiMVector(Muon_pt[firstMuons_idx0], Muon_eta[firstMuons_idx0], Muon_phi[firstMuons_idx0], wrem::muon_mass));
                if (firstMuons_partnerInJet0) rest -= ROOT::Math::PxPyPzEVector(ROOT::Math::PtEtaPhiMVector(Muon_pt[secondMuons_idx0], Muon_eta[secondMuons_idx0], Muon_phi[secondMuons_idx0], wrem::muon_mass));
                if (rest.Pt() < 1.) return 9.f;
                return float(std::sqrt(wrem::deltaR2(rest.Eta(), rest.Phi(), Muon_eta[firstMuons_idx0], Muon_phi[firstMuons_idx0])));""",
            )
            # hadronic activity outside the jet of the muon: muon-subtracted raw pt of the other
            # jets within dR < 1 of the muon, over the muon pt
            df = df.Define(
                "firstMuons_outActivity0",
                """float sum = 0;
                const float eta = Muon_eta[firstMuons_idx0], phi = Muon_phi[firstMuons_idx0];
                for (int k = 0; k < int(Jet_pt.size()); ++k) {
                    if (k == firstMuons_jetIdx0) continue;
                    if (wrem::deltaR2(Jet_eta[k], Jet_phi[k], eta, phi) < 1.) sum += Jet_pt[k] * (1. - Jet_rawFactor[k]) * (1. - Jet_muonSubtrFactor[k]);
                }
                for (int k = 0; k < int(CorrT1METJet_rawPt.size()); ++k) {
                    if (wrem::deltaR2(CorrT1METJet_eta[k], CorrT1METJet_phi[k], eta, phi) < 1.) sum += CorrT1METJet_rawPt[k] * (1. - CorrT1METJet_muonSubtrFactor[k]);
                }
                return sum / Muon_pt[firstMuons_idx0];""",
            )
        else:
            df = muon_selections.apply_triggermatching_muon(
                df, dataset, "firstMuons", era=era
            )
        df = df.Define("firstMuon_isNegative", "firstMuons_charge0 == -1")
        df = df.Define(
            "muonsMinus_pt0", "firstMuon_isNegative ? firstMuons_pt0 : secondMuons_pt0"
        )
        df = df.Define(
            "muonsPlus_pt0", "firstMuon_isNegative ? secondMuons_pt0 : firstMuons_pt0"
        )
        df = df.Define(
            "muonsMinus_eta0",
            "firstMuon_isNegative ? firstMuons_eta0 : secondMuons_eta0",
        )
        df = df.Define(
            "muonsPlus_eta0",
            "firstMuon_isNegative ? secondMuons_eta0 : firstMuons_eta0",
        )
        df = df.Define(
            "muonsMinus_mom4",
            "firstMuon_isNegative ? firstMuons_mom4 : secondMuons_mom4",
        )
        df = df.Define(
            "muonsPlus_mom4",
            "firstMuon_isNegative ? secondMuons_mom4 : firstMuons_mom4",
        )

    useTnpMuonVarForSF = args.useTnpMuonVarForSF
    # in principle these are only needed for MC,
    # but one may want to compare tnp and corrected variables also for data
    if useTnpMuonVarForSF:
        df = df.Define("firstMuons_tnpPt0", "Muon_pt[firstMuons][0]")
        df = df.Define("firstMuons_tnpEta0", "Muon_eta[firstMuons][0]")
        df = df.Define("firstMuons_tnpCharge0", "Muon_charge[firstMuons][0]")
        df = df.Define("secondMuons_tnpPt0", "Muon_pt[secondMuons][0]")
        df = df.Define("secondMuons_tnpEta0", "Muon_eta[secondMuons][0]")
        df = df.Define("secondMuons_tnpCharge0", "Muon_charge[secondMuons][0]")
    else:
        df = df.Alias("firstMuons_tnpPt0", "firstMuons_pt0")
        df = df.Alias("firstMuons_tnpEta0", "firstMuons_eta0")
        df = df.Alias("firstMuons_tnpCharge0", "firstMuons_charge0")
        df = df.Alias("secondMuons_tnpPt0", "secondMuons_pt0")
        df = df.Alias("secondMuons_tnpEta0", "secondMuons_eta0")
        df = df.Alias("secondMuons_tnpCharge0", "secondMuons_charge0")

    df = df.Define("ptll", "ll_mom4.pt()")
    if args.muonEfficiencyHists:
        # triggering muon projected on the reconstructed dimuon pt (the boson, or the onium)
        df = df.Define(
            "firstMuons_uTreco0",
            "wrem::zqtproj0_boson(firstMuons_pt0, firstMuons_phi0, ll_mom4.pt(), ll_mom4.phi())",
        )
        # origin of the onium that decays to the muons, from the generator record (the custom
        # NanoAOD keeps the onia, the chi states and the colour-octet states): 0 direct (or no
        # onium), 1 from a chi_c / chi_b decay, 2 from a higher 3S1 state
        if dataset.is_data:
            df = df.DefinePerSample("oniumProd", "0")
        else:
            df = df.Define(
                "oniumProd",
                """for (size_t i = 0; i < GenPart_pdgId.size(); ++i) {
                    if (std::abs(GenPart_pdgId[i]) != 13 || GenPart_status[i] != 1) continue;
                    int j = GenPart_genPartIdxMother[i];
                    if (j < 0) continue;
                    const int id = GenPart_pdgId[j];
                    if (id != 443 && id != 100443 && id != 553 && id != 100553 && id != 200553) continue;
                    while (GenPart_genPartIdxMother[j] >= 0 && GenPart_pdgId[GenPart_genPartIdxMother[j]] == id) j = GenPart_genPartIdxMother[j];
                    const int m = GenPart_genPartIdxMother[j] >= 0 ? std::abs(GenPart_pdgId[GenPart_genPartIdxMother[j]]) : 0;
                    if (m == 10441 || m == 20443 || m == 445 || m == 10551 || m == 20553 || m == 555) return 1;
                    if (m == 100443 || m == 100553 || m == 200553) return 2;
                    return 0;
                }
                return 0;""",
            )
        # the same from the hadronic recoil: boson = -(recoil) = MET + both muons (uncalibrated MET)
        for met in ("DeepMETPVRobust", "RawMET"):
            df = df.Define(
                f"bosonRec{met}",
                f"""TVector2 b, m1, m2;
                b.SetMagPhi({met}_pt, {met}_phi);
                m1.SetMagPhi(firstMuons_pt0, firstMuons_phi0);
                m2.SetMagPhi(secondMuons_pt0, secondMuons_phi0);
                return b + m1 + m2;""",
            )
            df = df.Define(
                f"firstMuons_uTrec{met}0",
                f"wrem::zqtproj0_boson(firstMuons_pt0, firstMuons_phi0, bosonRec{met}.Mod(), bosonRec{met}.Phi())",
            )
        # and its component along the dimuon direction
        df = df.Define(
            "uparBosonDeepMETPVRobust",
            "TVector2 q; q.SetMagPhi(1., ll_mom4.phi()); return float(bosonRecDeepMETPVRobust * q);",
        )
    df = df.Define("yll", "ll_mom4.Rapidity()")
    df = df.Define("absYll", "std::fabs(yll)")
    # reco Z phi for the reco-uT fit axis on failHLT/failIso histograms.
    df = df.Define("phill", "ll_mom4.Phi()")
    # "renaming" to write out corresponding axis
    df = df.Alias("ptMinus", "muonsMinus_pt0")
    df = df.Alias("ptPlus", "muonsPlus_pt0")
    df = df.Alias("etaMinus", "muonsMinus_eta0")
    df = df.Alias("etaPlus", "muonsPlus_eta0")
    df = df.Define("absEtaMinus", "std::fabs(etaMinus)")
    df = df.Define("absEtaPlus", "std::fabs(etaPlus)")
    df = df.Define("etaAbsEta", "absEtaMinus > absEtaPlus ? etaMinus : etaPlus")

    df = df.Define(
        "etaRegionRange",
        "(std::abs(muonsPlus_eta0) > 0.9) + (std::abs(muonsMinus_eta0) > 0.9)",
    )  # eta region: 0: barrel-barrel, 1: endcap-barrel, 2: endcap-endcap
    df = df.Define(
        "etaRegionSign", "(muonsPlus_eta0 > 0) + (muonsMinus_eta0 > 0)"
    )  # eta region: 0: both muons in negative eta, 1: one muon in negative eta, 2: both muons in positive eta

    df = df.Define("etaSum", "muonsPlus_eta0 + muonsMinus_eta0")
    df = df.Define("etaDiff", "muonsPlus_eta0 - muonsMinus_eta0")  # plus - minus

    df = df.Define(
        "csSineCosThetaPhill",
        "wrem::csSineCosThetaPhi(muonsPlus_mom4, muonsMinus_mom4)",
    )
    df = df.Define("cosThetaStarll", "csSineCosThetaPhill.costheta")
    df = df.Define("phiStarll", "csSineCosThetaPhill.phi()")

    if args.csVarsHist:
        for c, h, a in (
            (
                "phiStarll_quantile",
                quantile_helper_csVars[0],
                ["phiStarll", "ptll", "absYll"],
            ),
            (
                "cosThetaStarll_quantile",
                quantile_helper_csVars[1],
                ["cosThetaStarll", "phiStarll", "ptll", "absYll"],
            ),
        ):
            if [a for a in h.axes.name] != a:
                raise RuntimeError(
                    f"Invalid helper axes: {[a for a in h.axes.name]} != {a}"
                )

            df = df.Define(c, h, a)

    # TODO might need to add an explicit cut on firstMuons_pt0 in case nominal pt range
    # extends below 26 GeV e.g. for calibration test purposes
    df = df.Define("firstMuons_abseta0", "std::fabs(firstMuons_eta0)")

    if dataset.is_data:
        df = df.DefinePerSample("nominal_weight", "1.0")
        cvhName = "cvh"
    else:
        cvhName = "cvhideal"

    axis_nvalidpixel = hist.axis.Integer(0, 10, name="nvalidpixel")

    df = df.Define(
        f"firstMuons_{cvhName}NValidPixelHits0",
        f"Muon_{cvhName}NValidPixelHits[firstMuons][0]",
    )
    df = df.Define(
        f"secondMuons_{cvhName}NValidPixelHits0",
        f"Muon_{cvhName}NValidPixelHits[secondMuons][0]",
    )
    logger.debug(f"Define weights and store nominal histograms")

    if insituMode:
        # per-leg ID decision for the in-situ fit categories (in T&P mode both
        # legs are good muons by construction)
        df = df.Define("goodFirstMuons", "goodMuons && firstMuons")
        df = df.Define("goodSecondMuons", "goodMuons && secondMuons")

        df = df.Define("firstMuons_passID0", "Sum(goodFirstMuons) == 1")
        df = df.Define("secondMuons_passID0", "Sum(goodSecondMuons) == 1")

    if not dataset.is_data:
        df = df.Define("weight_pu", pileup_helper, ["Pileup_nTrueInt"])
        df = df.Define("weight_vtx", vertex_helper, ["GenVtx_z", "Pileup_nTrueInt"])

        if era == "2016PostVFP":
            df = df.Define(
                "weight_newMuonPrefiringSF",
                muon_prefiring_helper,
                [
                    "Muon_correctedEta",
                    "Muon_correctedPt",
                    "Muon_correctedPhi",
                    "Muon_correctedCharge",
                    "Muon_looseId",
                ],
            )
            weight_expr = (
                "weight_pu*weight_newMuonPrefiringSF*L1PreFiringWeight_ECAL_Nom"
            )
        else:
            weight_expr = (
                "weight_pu*L1PreFiringWeight_Muon_Nom*L1PreFiringWeight_ECAL_Nom"
            )

        if not args.noVertexWeight:
            weight_expr += "*weight_vtx"

        # The external SF helper carries its exact per-leg operator() inputs
        # (set at construction): reco+tracking-only in in-situ mode, the full
        # T&P set (incl. uT when 3D, passIso, passTrigger for Dilepton) otherwise.
        # careful, first all firstMuon variables, then all secondMuon
        # uT (gen-level projection of the boson onto the muon pT direction):
        # in in-situ mode always defined (needed by the in-situ helper for the
        # (pT, uT) HLT/Iso Chebyshev terms, matching the SMP-23-002 convention,
        # so force smooth3dsf=True to compute the real uT and not the dummy
        # 0.0f fallback); in T&P mode only as the SF input when smooth3D is used.
        for _prefix in ["firstMuons", "secondMuons"]:
            df = muon_selections.define_muon_uT_variable(
                df,
                isWorZ,
                smooth3dsf=True if insituMode else args.smooth3dsf,
                colNamePrefix=_prefix,
                addWithTnpMuonVar=useTnpMuonVarForSF,
                isOnium=dataset.group == "Quarkonia",
            )
        if not useTnpMuonVarForSF:
            # When useTnpMuonVarForSF is False, only _uT0 is defined by
            # define_muon_uT_variable. Alias so _tnpUT0 always exists.
            df = df.Alias("firstMuons_tnpUT0", "firstMuons_uT0")
            df = df.Alias("secondMuons_tnpUT0", "secondMuons_uT0")

        # external scale factors applied to the nominal weight: reco+tracking
        # only in in-situ mode (ID/HLT/Iso are determined in-situ instead),
        # full tag-and-probe set otherwise
        if not args.noScaleFactors:
            sf_helper = muon_efficiency_helper_trigMuon if relaxedNonTrigMuon else muon_efficiency_helper
            sf_legs = ("firstMuons",) if relaxedNonTrigMuon else ("firstMuons", "secondMuons")
            columnsForSF = [f"{leg}_{v}" for leg in sf_legs for v in sf_helper.muon_vars]
            df = df.Define("weight_fullMuonSF_withTrackingReco", sf_helper, columnsForSF)
            weight_expr += "*weight_fullMuonSF_withTrackingReco"

            if args.cvhBadModules == "sf" and not relaxedNonTrigMuon:
                # alternative to the geometric veto applied above: downweight MC
                # in the affected (eta,phi') cells by the measured data/MC
                # efficiency ratio. See muon_efficiencies_cvh.hpp; charge/pt undo
                # the track bending.
                df, _ = muon_efficiencies_cvh.define_cvh_weight(
                    df,
                    [
                        (
                            "firstMuons_eta0",
                            "firstMuons_phi0",
                            "firstMuons_charge0",
                            "firstMuons_pt0",
                        ),
                        (
                            "secondMuons_eta0",
                            "secondMuons_phi0",
                            "secondMuons_charge0",
                            "secondMuons_pt0",
                        ),
                    ],
                )
                weight_expr += "*weight_cvhSF"

        # Both legs can trigger. The correction assigns the first leg to its
        # triggering slot and the second to its non-triggering slot.
        df, pixel_multiplicity_cols = (
            muon_calibration.define_pixel_multiplicity_cols_dimuon(
                df,
                cvhName,
                prob_helper=pixel_multiplicity_helper.prob_helper,
                require_prompt="tau" not in dataset.name,
                trig="firstMuons",
                nontrig="secondMuons",
            )
        )

        if args.reweightPixelMultiplicity:
            df = df.Define(
                "weight_pixel_multiplicity",
                pixel_multiplicity_helper,
                pixel_multiplicity_cols.of(pixel_multiplicity_helper),
            )
            weight_expr += "*weight_pixel_multiplicity"

        # Per-leg prompt-muon flag (NanoAOD Muon_genPartFlav: 1 = prompt,
        # 15 = from prompt tau). Used by the in-situ efficiency helpers so
        # nonprompt/fake muons (heavy flavor, decay-in-flight, unmatched) do
        # not receive prompt scale factors or fail-factor variations.
        df = df.Define(
            "firstMuons_isPrompt0",
            "(Muon_genPartFlav[firstMuons][0] == 1) || (Muon_genPartFlav[firstMuons][0] == 15)",
        )
        df = df.Define(
            "secondMuons_isPrompt0",
            "(Muon_genPartFlav[secondMuons][0] == 1) || (Muon_genPartFlav[secondMuons][0] == 15)",
        )

        # Iterative in-situ SF (iteration >= 1): fold the post-fit central
        # reweight W(theta_central) into the *experimental* weight here -- exactly
        # like the reco/tracking SF above -- so it is part of nominal_weight
        # BEFORE define_theory_weights_and_corrs builds the pdf/scetlib/EW weight
        # tensors. Those tensors bake in nominal_weight, so they must see W too;
        # otherwise syst/nominal (= logk) is distorted by 1/W per bin. Compute the
        # per-event probe/tag + 4-category assignment on the parent df (same logic
        # as the tag-and-probe split below) with insituW_-prefixed columns to
        # avoid colliding with the split's probeMuons_*/firstMuons_tag0. Events
        # with no tag muon (dropped from every category downstream) get W = 1.
        # Gated on --insituSFFile (iteration 0 has theta_central=0 -> W=1, so we
        # skip and stay bit-identical to the un-iterated run).
        if args.insituSFFile is not None and muon_insitu_central_helper is not None:
            _ci = systematics.insitu_category_index
            df = df.Define(
                "insituW_firstTag", "firstMuons_passID0 && firstMuons_passTrigger0"
            )
            df = df.Define(
                "insituW_secondTag", "secondMuons_passID0 && secondMuons_passTrigger0"
            )
            df = df.Define(
                "insituW_firstIso", f"{isoBranch}[firstMuons][0] < {isoThreshold}"
            )
            df = df.Define(
                "insituW_secondIso", f"{isoBranch}[secondMuons][0] < {isoThreshold}"
            )
            # probe leg: 2HLT -> random (isEvenEvent); 1HLT -> the non-tag leg
            df = df.Define(
                "insituW_probeIsFirst",
                "(insituW_firstTag && insituW_secondTag) ? isEvenEvent "
                ": static_cast<bool>(!insituW_firstTag)",
            )
            for _v in ["pt0", "eta0", "charge0", "tnpUT0", "isPrompt0"]:
                df = df.Define(
                    f"insituW_probe_{_v}",
                    f"insituW_probeIsFirst ? firstMuons_{_v} : secondMuons_{_v}",
                )
                df = df.Define(
                    f"insituW_tag_{_v}",
                    f"insituW_probeIsFirst ? secondMuons_{_v} : firstMuons_{_v}",
                )
            # 4-category index (matches systematics.insitu_category_index)
            df = df.Define(
                "insituW_cat",
                "static_cast<int>((insituW_firstTag && insituW_secondTag) ? "
                "((insituW_probeIsFirst ? insituW_firstIso : insituW_secondIso) ? "
                f"{_ci['nominal']} : {_ci['failIso']}) : "
                "((insituW_probeIsFirst ? firstMuons_passID0 : secondMuons_passID0) ? "
                f"{_ci['failHLT']} : {_ci['failID']}))",
            )
            df = df.Define(
                "insituCentralW_raw",
                muon_insitu_central_helper,
                [
                    "insituW_probe_pt0",
                    "insituW_probe_eta0",
                    "insituW_probe_charge0",
                    "insituW_probe_tnpUT0",
                    "insituW_probe_isPrompt0",
                    "insituW_tag_pt0",
                    "insituW_tag_eta0",
                    "insituW_tag_charge0",
                    "insituW_tag_tnpUT0",
                    "insituW_tag_isPrompt0",
                    "insituW_cat",
                ],
            )
            # events with no tag muon are dropped from every category -> W = 1
            df = df.Define(
                "insituCentralW",
                "(insituW_firstTag + insituW_secondTag) >= 1 ? insituCentralW_raw : 1.0",
            )
            weight_expr += "*insituCentralW"

        if dataset.group == "Top":
            # NNLO QCD + NLO EW over POWHEG+Pythia8, applied to the ttbar samples
            df = top_corrections.define_top_pt_weight(df, dataset.name)
            weight_expr += "*topPtWeight"

        logger.debug(f"Experimental weight defined: {weight_expr}")
        df = df.Define("exp_weight", weight_expr)
        df = theory_corrections.define_theory_weights_and_corrs(
            df,
            dataset.name,
            corr_helpers,
            args,
            helicity_smoothing_helpers=helicity_smoothing_helpers,
        )

        if dataset.group == "Top":
            # the size of the top pt reweighting itself is taken as its uncertainty
            df = df.Define("nominal_weight_noTopPt", "nominal_weight/topPtWeight")
            df = top_corrections.define_top_theory_weights(df, dataset.name)

        df = df.Define(
            "Mupluscor_mom4",
            "firstMuons_charge0 == 1 ? firstMuons_mom4 : secondMuons_mom4",
        )
        df = df.Define(
            "Muminuscor_mom4",
            "firstMuons_charge0 == -1 ? firstMuons_mom4 : secondMuons_mom4",
        )

        df = df.Define(
            "parmgrads_k7",
            "wrem::parmgrads_k7_t(Mupluscor_mom4, Muminuscor_mom4, nominal_weight)",
        )
        df = df.Define(
            "parmgradsres_k3",
            smearinggradhelper,
            ["Mupluscor_mom4", "Muminuscor_mom4", "nominal_weight"],
        )

        df = df.Define(
            "etav", "std::array<double, 2>{Mupluscor_mom4.eta(), Muminuscor_mom4.eta()}"
        )
        df = df.Define(
            "phiv", "std::array<double, 2>{Mupluscor_mom4.phi(), Muminuscor_mom4.phi()}"
        )
        df = df.Define(
            "ptv", "std::array<double, 2>{Mupluscor_mom4.pt(), Muminuscor_mom4.pt()}"
        )

    if args.singleMuonUpsilonSkim:
        book_upsilon_rows(df, dataset)
        return results, weightsum

    if args.zCompanionVeto:
        # The companion and W-like recoil helpers use the original charge-ordered leg names.
        for role, leg in (("trigMuons", "firstMuons"), ("nonTrigMuons", "secondMuons")):
            for suffix in ("", "_pt0", "_eta0", "_phi0", "_charge0", "_passTrigger0", "_passIso0"):
                df = df.Alias(role + suffix, leg + suffix)
        return book_z_companion(df, dataset, recoilHelper), weightsum

    if recoilHelper is not None:
        df = recoilHelper.recoil_Z_muons(
            df, results, dataset, first="firstMuons", second="secondMuons"
        )

    if args.cvhEfficiencyHists:
        # Single-muon CVH refit efficiency: kinematics vs refit pass/fail, for data
        # and MC, to look for residual data/MC differences on top of the glued-module
        # hotspot correction (see muon_efficiencies_cvh.hpp).
        # Everything (selection and axes) uses the uncorrected muon kinematics, since
        # the corrected ones are undefined when the refit failed; this is enforced by
        # requiring '--muonCorr{Data,MC} none' above.
        # Filled once per muon, i.e. both muons of the Z candidate enter.
        cvhEffBranch = "cvh" if dataset.is_data else args.cvhEfficiencyBranchMC
        logger.info(
            f"CVH refit efficiency histograms using Muon_{cvhEffBranch}Pt > 0 as pass condition"
        )

        for mu in ["firstMuons", "secondMuons"]:
            df = df.Define(f"{mu}_uncorrPt0", f"Muon_pt[{mu}][0]")
            df = df.Define(f"{mu}_uncorrEta0", f"Muon_eta[{mu}][0]")
            # nanoAOD phi is in [-pi,pi], the tracker modules are naturally in [0,2pi)
            df = df.Define(
                f"{mu}_uncorrPhi0",
                f"static_cast<float>(Muon_phi[{mu}][0] < 0.f ? Muon_phi[{mu}][0] + 2.f*M_PI : Muon_phi[{mu}][0])",
            )
            df = df.Define(f"{mu}_uncorrCharge0", f"Muon_charge[{mu}][0]")
            df = df.Define(
                f"{mu}_passCVH0", f"Muon_{cvhEffBranch}Pt[{mu}][0] > 0.f ? 1 : 0"
            )

        for v, t in (
            ("uncorrPt0", "float"),
            ("uncorrEta0", "float"),
            ("uncorrPhi0", "float"),
            ("uncorrCharge0", "int"),
            ("passCVH0", "int"),
        ):
            df = df.Define(
                f"cvhEffMuons_{v}",
                f"ROOT::VecOps::RVec<{t}>{{firstMuons_{v}, secondMuons_{v}}}",
            )

        if dataset.is_data or args.noScaleFactors or args.cvhBadModules != "sf":
            df = df.Alias("cvhEff_weight", "nominal_weight")
        else:
            # undo the hotspot scale factor, this histogram is meant to measure it
            df = df.Define("cvhEff_weight", "nominal_weight/weight_cvhSF")

        results.append(
            df.HistoBoost(
                "cvhEfficiency",
                [
                    hist.axis.Regular(8, 25.0, 65.0, name="pt"),
                    hist.axis.Regular(96, -2.4, 2.4, name="eta"),
                    hist.axis.Regular(
                        72,
                        0.0,
                        2.0 * math.pi,
                        name="phi",
                        underflow=False,
                        overflow=False,
                    ),
                    axis_charge,
                    hist.axis.Integer(
                        0, 2, name="passCVH", underflow=False, overflow=False
                    ),
                ],
                [
                    "cvhEffMuons_uncorrPt0",
                    "cvhEffMuons_uncorrEta0",
                    "cvhEffMuons_uncorrPhi0",
                    "cvhEffMuons_uncorrCharge0",
                    "cvhEffMuons_passCVH0",
                    "cvhEff_weight",
                ],
            )
        )

    if insituMode:
        df = df.Define(
            "firstMuons_tag0", "firstMuons_passID0 && firstMuons_passTrigger0"
        )
        df = df.Define(
            "secondMuons_tag0", "secondMuons_passID0 && secondMuons_passTrigger0"
        )

        # Select events with exactly one muon that passes ID and HLT
        df_1HLT = df.Filter("firstMuons_tag0 != secondMuons_tag0")

        df_1HLT = df_1HLT.Define(
            "probeMuons", "firstMuons_tag0 ? secondMuons : firstMuons"
        )
        df_1HLT = df_1HLT.Define(
            "probeMuons_passID0",
            "firstMuons_tag0 ? secondMuons_passID0 : firstMuons_passID0",
        )
        df_1HLT = df_1HLT.Define(
            "probeMuons_pt0", "firstMuons_tag0 ? secondMuons_pt0 : firstMuons_pt0"
        )
        df_1HLT = df_1HLT.Define(
            "probeMuons_eta0", "firstMuons_tag0 ? secondMuons_eta0 : firstMuons_eta0"
        )
        df_1HLT = df_1HLT.Define(
            "probeMuons_charge0",
            "firstMuons_tag0 ? secondMuons_charge0 : firstMuons_charge0",
        )
        df_1HLT = df_1HLT.Define(
            "probeMuons_phi0",
            "firstMuons_tag0 ? secondMuons_phi0 : firstMuons_phi0",
        )
        # reco-uT for the probe leg: project probe onto the reco Z (mu1+mu2)
        # direction. Same physical quantity as the gen-level uT used in
        # SMP-23-002 (since p_T_had ~= -p_T(Z)), but computable from reco
        # variables only -> available on Data as well as MC.
        df_1HLT = df_1HLT.Define(
            "probeMuons_recoUT0",
            "static_cast<double>(wrem::zqtproj0_boson(probeMuons_pt0, probeMuons_phi0, ptll, phill))",
        )
        # tag is the other leg (always passes ID & HLT)
        df_1HLT = df_1HLT.Define(
            "tagMuons_pt0", "firstMuons_tag0 ? firstMuons_pt0 : secondMuons_pt0"
        )
        df_1HLT = df_1HLT.Define(
            "tagMuons_eta0", "firstMuons_tag0 ? firstMuons_eta0 : secondMuons_eta0"
        )
        df_1HLT = df_1HLT.Define(
            "tagMuons_charge0",
            "firstMuons_tag0 ? firstMuons_charge0 : secondMuons_charge0",
        )
        if not dataset.is_data:
            # gen-level uT and prompt flag used by the in-situ helper (matches
            # SMP-23-002 SF parameterisation; only prompt MC legs are reweighted)
            df_1HLT = df_1HLT.Define(
                "probeMuons_tnpUT0",
                "firstMuons_tag0 ? secondMuons_tnpUT0 : firstMuons_tnpUT0",
            )
            df_1HLT = df_1HLT.Define(
                "tagMuons_tnpUT0",
                "firstMuons_tag0 ? firstMuons_tnpUT0 : secondMuons_tnpUT0",
            )
            df_1HLT = df_1HLT.Define(
                "probeMuons_isPrompt0",
                "firstMuons_tag0 ? secondMuons_isPrompt0 : firstMuons_isPrompt0",
            )
            df_1HLT = df_1HLT.Define(
                "tagMuons_isPrompt0",
                "firstMuons_tag0 ? firstMuons_isPrompt0 : secondMuons_isPrompt0",
            )

        df_1HLT_passID = df_1HLT.Filter("probeMuons_passID0 == 1")
        df_1HLT_failID = df_1HLT.Filter("probeMuons_passID0 == 0")

        df_2HLT = df.Filter("firstMuons_tag0 && secondMuons_tag0")
        # the two muons are indistinguishable and valid tag muons, take randomly one or the other as probe
        df_2HLT = df_2HLT.Define("probeMuons", "isEvenEvent ? firstMuons : secondMuons")
        df_2HLT = df_2HLT.Define(
            "probeMuons_passIso0", f"{isoBranch}[probeMuons][0] < {isoThreshold}"
        )
        df_2HLT = df_2HLT.Define(
            "probeMuons_pt0", "isEvenEvent ? firstMuons_pt0 : secondMuons_pt0"
        )
        df_2HLT = df_2HLT.Define(
            "probeMuons_eta0", "isEvenEvent ? firstMuons_eta0 : secondMuons_eta0"
        )
        df_2HLT = df_2HLT.Define(
            "probeMuons_charge0",
            "isEvenEvent ? firstMuons_charge0 : secondMuons_charge0",
        )
        df_2HLT = df_2HLT.Define(
            "probeMuons_phi0", "isEvenEvent ? firstMuons_phi0 : secondMuons_phi0"
        )
        df_2HLT = df_2HLT.Define(
            "probeMuons_recoUT0",
            "static_cast<double>(wrem::zqtproj0_boson(probeMuons_pt0, probeMuons_phi0, ptll, phill))",
        )
        # tag is the other leg (also passes ID & HLT in the 2HLT category)
        df_2HLT = df_2HLT.Define(
            "tagMuons_pt0", "isEvenEvent ? secondMuons_pt0 : firstMuons_pt0"
        )
        df_2HLT = df_2HLT.Define(
            "tagMuons_eta0", "isEvenEvent ? secondMuons_eta0 : firstMuons_eta0"
        )
        df_2HLT = df_2HLT.Define(
            "tagMuons_charge0", "isEvenEvent ? secondMuons_charge0 : firstMuons_charge0"
        )
        if not dataset.is_data:
            df_2HLT = df_2HLT.Define(
                "probeMuons_tnpUT0",
                "isEvenEvent ? firstMuons_tnpUT0 : secondMuons_tnpUT0",
            )
            df_2HLT = df_2HLT.Define(
                "tagMuons_tnpUT0",
                "isEvenEvent ? secondMuons_tnpUT0 : firstMuons_tnpUT0",
            )
            df_2HLT = df_2HLT.Define(
                "probeMuons_isPrompt0",
                "isEvenEvent ? firstMuons_isPrompt0 : secondMuons_isPrompt0",
            )
            df_2HLT = df_2HLT.Define(
                "tagMuons_isPrompt0",
                "isEvenEvent ? secondMuons_isPrompt0 : firstMuons_isPrompt0",
            )

        df_2HLT_passIso = df_2HLT.Filter("probeMuons_passIso0 == 1")
        df_2HLT_failIso = df_2HLT.Filter("probeMuons_passIso0 == 0")

        # Per-cell uT quantile column: helper trained on Zmumu MC (eta, pt, [q])
        # CDF of recoUT; applied to *every* event (Data + MC) so that the failIso
        # / failHLT fit histograms are coherent across processes. Same pattern as
        # the cs-quantile helper (see cosThetaStarll_quantile usage upstream),
        # which works directly because its inputs (ptll, phiStarll, ...) are
        # intrinsically `double`. Our probeMuons_*0 columns are `float`/`int`, so
        # wrap them in `_q` columns cast to `double` to match the narf helper
        # signature (one-line, side effect free — the original columns keep their
        # types and downstream consumers are unaffected).
        # The quantile helper (narf make_hist_helper) does *unchecked* axis
        # indexing, and its recoUT axis is flow-less (Regular(130,-30,100)). recoUT
        # is unbounded (high-pt Z tails exceed +/-the window), so clamp it strictly
        # inside [-30, 100) before the lookup to avoid an out-of-bounds segfault.
        # eta/pt are already in range by the good-muon selection.
        _recoUT_clamp = (
            "std::min(std::max(probeMuons_recoUT0, "
            f"{axis_recoUT_fine.edges[0]}), {axis_recoUT_fine.edges[-1]} - 1e-4)"
        )
        if quantile_helper_failIso is not None:
            df_2HLT_failIso = (
                df_2HLT_failIso.Define("probeMuons_recoUT0_q", _recoUT_clamp)
                .Define("probeMuons_eta0_q", "static_cast<double>(probeMuons_eta0)")
                .Define("probeMuons_pt0_q", "static_cast<double>(probeMuons_pt0)")
                .Define(
                    "probeMuons_recoUT_quantile",
                    quantile_helper_failIso,
                    [
                        "probeMuons_recoUT0_q",
                        "probeMuons_eta0_q",
                        "probeMuons_pt0_q",
                    ],
                )
            )
        if quantile_helper_failHLT is not None:
            df_1HLT_passID = (
                df_1HLT_passID.Define("probeMuons_recoUT0_q", _recoUT_clamp)
                .Define("probeMuons_eta0_q", "static_cast<double>(probeMuons_eta0)")
                .Define("probeMuons_pt0_q", "static_cast<double>(probeMuons_pt0)")
                .Define(
                    "probeMuons_charge0_q", "static_cast<double>(probeMuons_charge0)"
                )
                .Define(
                    "probeMuons_recoUT_quantile",
                    quantile_helper_failHLT,
                    [
                        "probeMuons_recoUT0_q",
                        "probeMuons_eta0_q",
                        "probeMuons_pt0_q",
                        "probeMuons_charge0_q",
                    ],
                )
            )

        dfs = {
            "nominal": {"df": df_2HLT_passIso, "axes": axes, "cols": cols},
            "failIso": {
                "df": df_2HLT_failIso,
                "axes": axes_probe_failIso,
                "cols": cols_probe_failIso,
            },
            "failHLT": {
                "df": df_1HLT_passID,
                "axes": axes_probe_failHLT,
                "cols": cols_probe_failHLT,
            },
            "failID": {
                "df": df_1HLT_failID,
                "axes": axes_probe_ID,
                "cols": cols_probe_ID,
            },
        }
        if args.insituMassStudy == "response":
            return insitu_mass.book_response(
                dfs, dataset, all_axes["mll"], axis_pt_failID, isoBranch, isoThreshold
            ), weightsum
        if args.insituMassStudy:
            return insitu_mass.book(
                dfs,
                dataset,
                all_axes["mll"],
                axes_probe_ID,
                cols_probe_ID,
                tags=(isoBranch, isoThreshold) if args.insituMassStudy == "tags" else None,
            ), weightsum
        if args.insituPromptOnlyFails:
            dfs = insitu_mass.prompt_fail_regions(dfs, dataset, fail_mass_axis)
    else:
        # classic tag-and-probe analysis: single nominal channel, no
        # in-situ fit categories
        dfs = {"nominal": {"df": df, "axes": axes, "cols": cols}}

    if args.makeUTQuantileHists and not dataset.is_data:
        # Fine-binned recoUT input hists used by make_quantile_helper to derive
        # per-cell (eta, pt[variable], [charge]) uT CDFs. Order of axes must be
        # (target, *dependent_axes) -- this is what make_quantile_helper expects.
        results.append(
            df_2HLT_failIso.HistoBoost(
                "utQuantileInput_failIso",
                [axis_recoUT_fine, axis_eta, axis_pt_failID],
                [
                    "probeMuons_recoUT0",
                    "probeMuons_eta0",
                    "probeMuons_pt0",
                    "nominal_weight",
                ],
            )
        )
        results.append(
            df_1HLT_passID.HistoBoost(
                "utQuantileInput_failHLT",
                [axis_recoUT_fine, axis_eta, axis_pt_failID, axis_charge],
                [
                    "probeMuons_recoUT0",
                    "probeMuons_eta0",
                    "probeMuons_pt0",
                    "probeMuons_charge0",
                    "nominal_weight",
                ],
            )
        )

    # In-situ effMC measurement (MC only): emit the probe (eta, pt, charge, uT)
    # spectrum of each of the 4 categories. make_insitu_effMC.py recombines
    # these into per-step MC efficiencies (idip/trigger/iso), e.g.
    #   eff_iso     = nominal / (nominal + failIso)
    #   eff_trigger = (nominal + failIso) / (nominal + failIso + failHLT)
    #   eff_idip    = (nominal + failIso + failHLT)
    #                 / (nominal + failIso + failHLT + failID)
    #
    # Dilepton tag-and-probe counting: a 2HLT event provides TWO valid
    # (tag, probe) pairs -- either leg can be the probe (both pass ID &
    # trigger) -- whereas a 1HLT event provides a single valid probe (the
    # non-tag leg; the triggering leg is not a valid probe since its tag would
    # have to pass the trigger, which the other leg fails). We therefore fill
    # BOTH legs of each 2HLT event into the nominal/failIso histograms, each
    # routed by ITS OWN isolation at ITS OWN (eta, pt, charge, uT); 1HLT events
    # fill the single probe leg. The two 2HLT legs always have opposite charge,
    # so they never share a (eta, pt, charge, uT) bin -> clean per-bin stats,
    # and no double-counting factor is needed in the producer.
    if args.makeInsituEffMC and not dataset.is_data:
        # both legs of the 2HLT events, split into iso-pass (nominal) and
        # iso-fail (failIso) probe sets via per-leg isolation masks (the
        # per-leg passIso0 flags are defined upstream with the selection)
        df_2HLT_eff = df_2HLT.Define(
            "effProbe2HLT_isoMask",
            "ROOT::VecOps::RVec<bool>{firstMuons_passIso0, secondMuons_passIso0}",
        )
        df_2HLT_eff = df_2HLT_eff.Define(
            "effProbe2HLT_failIsoMask",
            "ROOT::VecOps::RVec<bool>{!firstMuons_passIso0, !secondMuons_passIso0}",
        )
        df_2HLT_eff = df_2HLT_eff.Define(
            "effProbe2HLT_eta",
            "ROOT::VecOps::RVec<float>{firstMuons_eta0, secondMuons_eta0}",
        )
        df_2HLT_eff = df_2HLT_eff.Define(
            "effProbe2HLT_pt",
            "ROOT::VecOps::RVec<float>{firstMuons_pt0, secondMuons_pt0}",
        )
        df_2HLT_eff = df_2HLT_eff.Define(
            "effProbe2HLT_charge",
            "ROOT::VecOps::RVec<int>{firstMuons_charge0, secondMuons_charge0}",
        )
        # clamp uT into the flow-less genUT axis window so the (fail-enriched)
        # tails land in the edge bins instead of dropping, matching the
        # helper's evaluation-time clamp
        df_2HLT_eff = df_2HLT_eff.Define(
            "effProbe2HLT_uT",
            "ROOT::VecOps::RVec<float>{"
            + muon_efficiencies_insitu.insitu_ut_clamp_expr("firstMuons_tnpUT0")
            + ", "
            + muon_efficiencies_insitu.insitu_ut_clamp_expr("secondMuons_tnpUT0")
            + "}",
        )
        for _cat, _mask in (
            ("nominal", "effProbe2HLT_isoMask"),
            ("failIso", "effProbe2HLT_failIsoMask"),
        ):
            for _v in ("eta", "pt", "charge", "uT"):
                df_2HLT_eff = df_2HLT_eff.Define(
                    f"effProbe_{_cat}_{_v}", f"effProbe2HLT_{_v}[{_mask}]"
                )
            results.append(
                df_2HLT_eff.HistoBoost(
                    f"effMCprobe_{_cat}",
                    axes_insitu_effMC,
                    [
                        f"effProbe_{_cat}_eta",
                        f"effProbe_{_cat}_pt",
                        f"effProbe_{_cat}_charge",
                        f"effProbe_{_cat}_uT",
                        "nominal_weight",
                    ],
                )
            )
        # 1HLT categories: single valid probe (the non-tag leg), scalar fill.
        for _cat, _df in (("failHLT", df_1HLT_passID), ("failID", df_1HLT_failID)):
            if _cat == "failID":
                # the tag-based categorization uses the FIT's goodMuons, whose
                # pt window ends at the analysis cut: an ID-passing probe above
                # it would be misclassified as failID. Restrict the tag-based
                # failID fill to the categorization validity range (the other
                # categories require passID and are bounded automatically); the
                # effMC axis bins beyond the analysis cut are populated only by
                # the gen-based (W / Z-unbiased) spectra.
                _df = _df.Filter(f"probeMuons_pt0 < {args.pt[2]}")
            # clamped uT replaces the last col (genUT), see comment above
            _df = _df.Define(
                "probeMuons_tnpUT0Clamped",
                muon_efficiencies_insitu.insitu_ut_clamp_expr("probeMuons_tnpUT0"),
            )
            results.append(
                _df.HistoBoost(
                    f"effMCprobe_{_cat}",
                    axes_insitu_effMC,
                    [
                        *cols_insitu_effMC[:-1],
                        "probeMuons_tnpUT0Clamped",
                        "nominal_weight",
                    ],
                )
            )

    # Tag-unbiased effMC (MC only): each charge leg is an independent
    # gen-matched probe -- no tag requirement, no OS pairing, no mass window,
    # no event HLT filter (the branch forks before it). This is the Z analog
    # of the W gen-based effMC and isolates the genuine process dependence
    # from the tag-conditioning of the T&P denominators (correlated two-leg
    # failures deplete the tag-based failID/failHLT denominators). Emitted as
    # effMCprobeUnbiased_{cat}_{minus,plus} alongside the tag-based spectra;
    # make_insitu_effMC.py --unbiased sums the charge pair.
    if df_unbiased is not None:
        df_unb = muon_selections.select_veto_muons(
            df_unbiased,
            nMuons=-1,
            etaCut=args.vetoRecoEta,
            staPtCut=args.vetoRecoStaPt,
            dxybsCut=args.dxybsVeto if args.dxybsVeto > 0 else args.dxybs,
        )
        df_unb = df_unb.Define("insituProbeMuons", insituProbe_expr)
        df_unb = generator_level_definitions.define_postfsr_vars(df_unb)
        # event weight built once on the common node (mirrors the mw effMC
        # branch): pileup x prefiring x vertex, then the theory central via
        # define_theory_weights_and_corrs -> nominal_weight. The reco/tracking
        # SF is skipped: per-muon factors cancel in the per-bin category ratio.
        df_unb = df_unb.Define("weight_pu", pileup_helper, ["Pileup_nTrueInt"])
        df_unb = df_unb.Define(
            "weight_vtx", vertex_helper, ["GenVtx_z", "Pileup_nTrueInt"]
        )
        if era == "2016PostVFP":
            df_unb = df_unb.Define(
                "weight_newMuonPrefiringSF",
                muon_prefiring_helper,
                [
                    "Muon_correctedEta",
                    "Muon_correctedPt",
                    "Muon_correctedPhi",
                    "Muon_correctedCharge",
                    "Muon_looseId",
                ],
            )
            unb_weight_expr = (
                "weight_pu*weight_newMuonPrefiringSF*L1PreFiringWeight_ECAL_Nom"
            )
        else:
            unb_weight_expr = (
                "weight_pu*L1PreFiringWeight_Muon_Nom*L1PreFiringWeight_ECAL_Nom"
            )
        if not args.noVertexWeight:
            unb_weight_expr += "*weight_vtx"
        df_unb = df_unb.Define("exp_weight", unb_weight_expr)
        df_unb = theory_corrections.define_theory_weights_and_corrs(
            df_unb,
            dataset.name,
            corr_helpers,
            args,
            helicity_smoothing_helpers=helicity_smoothing_helpers,
        )
        for _q, _ctag in ((-1, "minus"), (1, "plus")):
            d_unb = df_unb.Define(
                "unbProbeMuons",
                f"insituProbeMuons && Muon_correctedCharge == {_q}",
            )
            # exactly one probe of this charge; NO condition on the other leg
            d_unb = d_unb.Filter("Sum(unbProbeMuons) == 1")
            d_unb = muon_calibration.define_corrected_reco_muon_kinematics(
                d_unb, "unbProbeMuons", ["pt", "eta", "phi", "charge"]
            )
            # unbiased denominator: prompt postFSR gen-muon match (W convention)
            d_unb = d_unb.Filter(
                "wrem::hasMatchDR2(unbProbeMuons_eta0,unbProbeMuons_phi0,"
                "GenPart_eta[postfsrMuons],GenPart_phi[postfsrMuons],0.09)"
            )
            d_unb = d_unb.Filter(
                f"unbProbeMuons_pt0 > {effMC_pt_lo} && unbProbeMuons_pt0 < {effMC_pt_hi}"
            )
            # goodMuons MASK only (nMuons=-1 -> no event filter), so the
            # probe's ID decision survives even for failID events; the pt
            # window follows the (wider) effMC axis so passID is a pure ID
            # decision over the full effMC range
            d_unb = muon_selections.select_good_muons(
                d_unb,
                effMC_pt_lo,
                effMC_pt_hi,
                nMuons=-1,
                use_trackerMuons=args.trackerMuons,
                use_isolation=False,
                isoBranch=isoBranch,
                isoThreshold=isoThreshold,
                requirePixelHits=args.requirePixelHits,
                dxybsCut=args.dxybs,
            )
            d_unb = d_unb.Define("unbProbeMuons_passID0", "goodMuons[unbProbeMuons][0]")
            # per-leg trigger decision incl. the HLT bit (the event HLT filter
            # is intentionally absent on this branch)
            d_unb = d_unb.Define(
                "goodTrigObjs",
                f"wrem::goodMuonTriggerCandidate<wrem::Era::Era_{era}>(TrigObj_id,TrigObj_filterBits)",
            )
            d_unb = d_unb.Define(
                "unbProbeMuons_passTrigger0",
                # NB: parentheses around the HLT bits are essential -- the
                # string contains "A || B" and && binds tighter than ||, so
                # without them any probe whose PARTNER fired IsoTkMu24 would
                # count as triggering
                f"({muon_selections.hlt_string(era)}) && wrem::hasTriggerMatch("
                "unbProbeMuons_eta0,unbProbeMuons_phi0,"
                "TrigObj_eta[goodTrigObjs],TrigObj_phi[goodTrigObjs])",
            )
            d_unb = d_unb.Define(
                "unbProbeMuons_passIso0",
                f"{isoBranch}[unbProbeMuons][0] < {isoThreshold}",
            )
            d_unb = muon_selections.define_muon_uT_variable(
                d_unb, isWorZ, smooth3dsf=True, colNamePrefix="unbProbeMuons"
            )
            # clamp uT into the flow-less genUT axis window (see tag-based fills)
            d_unb = d_unb.Define(
                "unbProbeMuons_uT0Clamped",
                muon_efficiencies_insitu.insitu_ut_clamp_expr("unbProbeMuons_uT0"),
            )
            # 0=nominal, 1=failIso, 2=failHLT, 3=failID
            # (matches systematics.insitu_category_index)
            d_unb = d_unb.Define(
                "unbProbeMuons_effMCcat",
                "unbProbeMuons_passID0 ? (unbProbeMuons_passTrigger0 ? "
                "(unbProbeMuons_passIso0 ? 0 : 1) : 2) : 3",
            )
            for _icat, _cat in enumerate(["nominal", "failIso", "failHLT", "failID"]):
                results.append(
                    d_unb.Filter(f"unbProbeMuons_effMCcat == {_icat}").HistoBoost(
                        f"effMCprobeUnbiased_{_cat}_{_ctag}",
                        axes_insitu_effMC,
                        [
                            "unbProbeMuons_eta0",
                            "unbProbeMuons_pt0",
                            "unbProbeMuons_charge0",
                            "unbProbeMuons_uT0Clamped",
                            "nominal_weight",
                        ],
                    )
                )

    # NOTE: the in-situ central reweight W(theta_central) is applied upstream as
    # part of nominal_weight (see the insituCentralW block before exp_weight), so
    # by here every category's templates AND theory/syst tensors already carry it.
    for channel, info in dfs.items():
        df = info["df"]
        axes = info["axes"]
        cols = info["cols"]
        # Avoid multiplying the auxiliary helicity and gradient tensors by
        # the mass bins and pair signs. The in-situ fit uses neither tensor.
        skip_aux = fail_mass_axis is not None and args.noAuxiliaryHistograms and channel != "nominal"

        if channel == "nominal" and (args.muonEfficiencyHists or args.mllRegions):
            diagnostic_weight = [] if dataset.is_data else ["nominal_weight"]
            if args.muonEfficiencyHists:
                results.append(
                    df.HistoBoost(
                        "muonEff_trigMuon",
                        muon_eff_axes,
                        [*muon_eff_cols, *diagnostic_weight],
                    )
                )
                results.append(
                    df.Filter("firstMuons_passID0").HistoBoost(
                        "muonEffActivity_trigMuon",
                        muon_eff_activity_axes,
                        [*muon_eff_activity_cols, *diagnostic_weight],
                    )
                )
                results.append(
                    df.Filter("firstMuons_passID0").HistoBoost(
                        "muonEffLocal_trigMuon",
                        muon_eff_local_axes,
                        [*muon_eff_local_cols, *diagnostic_weight],
                    )
                )
                for name, kin_axes, kin_cols in muon_eff_kin_hists:
                    results.append(
                        df.Filter("firstMuons_passID0").HistoBoost(
                            name, kin_axes, [*kin_cols, *diagnostic_weight]
                        )
                    )
            if args.mllRegions:
                results.append(
                    df.HistoBoost(
                        "nominal_mllRegions",
                        mll_regions_axes,
                        [*mll_regions_cols, *diagnostic_weight],
                    )
                )
                if args.mllRegionsCorrectionControl and not dataset.is_data:
                    excluded = []
                    if df.HasColumn("upsilon_unfolded_weight"):
                        excluded.append("extra_weight")
                    if df.HasColumn("dy_vacuum_polarization_weight"):
                        excluded.append("dy_vacuum_polarization_weight")
                    if excluded:
                        original = theory_corrections.build_weight_expr(df, exclude_weights=excluded)
                        df = df.Define("original_spectrum_weight", original)
                        results.append(df.HistoBoost("nominal_mllRegions_original", mll_regions_axes,
                                                     [*mll_regions_cols, "original_spectrum_weight"]))
                        if df.HasColumn("upsilon_unfolded_weight"):
                            pt, y, _, _ = load_upsilon_payload(args.upsilonUnfolded)
                            book_upsilon_validation(df, results, (len(pt) - 1, len(y) - 1))


        if dataset.is_data:
            if args.nToysMC > 0:
                axes = [*axes, axis_toys]
                cols = [*cols, "toyIdxs"]

            results.append(df.HistoBoost(channel, axes, cols))
        else:
            results.append(
                df.HistoBoost(
                    "weight" if channel == "nominal" else f"{channel}_weight",
                    [hist.axis.Regular(100, -2, 2)],
                    ["nominal_weight"],
                    storage=hist.storage.Double(),
                )
            )

            if args.nToysMC > 0 or args.splitSampleInN > 1 or args.jackknifeN > 1:
                results.append(
                    df.HistoBoost(f"{channel}_asimov", axes, [*cols, "nominal_weight"])
                )
            if args.nToysMC > 0:
                axes = [*axes, axis_toys]
                cols = [*cols, "toyIdxs"]
            if args.splitSampleInN > 1:
                axes = [*axes, axis_split]
                cols = [*cols, "sample_n"]
            if args.jackknifeN > 1:
                axes = [*axes, axis_jackknife]
                cols = [*cols, "jackknife_sample"]

            if args.mcStatFolds > 1:
                df, axes, cols = mcstat_folds.add_mc_stat_fold_axis(
                    df, axes, cols, args.mcStatFolds, args.mcStatFoldSeed
                )

            results.append(df.HistoBoost(channel, axes, [*cols, "nominal_weight"]))

            if args.splitPromptNonprompt and args.insituEffMCFile is not None:
                results.append(
                    df.Filter("tagMuons_isPrompt0 && probeMuons_isPrompt0").HistoBoost(
                        f"{channel}_prompt", axes, [*cols, "nominal_weight"]
                    )
                )
                results.append(
                    df.Filter("!(tagMuons_isPrompt0 && probeMuons_isPrompt0)").HistoBoost(
                        f"{channel}_nonprompt", axes, [*cols, "nominal_weight"]
                    )
                )

            if dataset.group == "Top":
                systematics.add_syst_hist(
                    results,
                    df,
                    f"{channel}_topPtNNLO",
                    axes,
                    [*cols, "nominal_weight_noTopPt"],
                )
                top_corrections.add_top_theory_hists(
                    results, df, axes, cols, base_name=channel
                )

            if isZ and not skip_aux:
                # theory agnostic stuff
                theoryAgnostic_axes, theoryAgnostic_cols = (
                    binning.get_theoryAgnostic_axes(
                        ptV_bins=[],
                        absYV_bins=[],
                        ptV_flow=True,
                        absYV_flow=True,
                        wlike=True,
                    )
                )
                axis_helicity = binning.axis_helicity_multidim

                df_theory_agnostic = theoryAgnostic_tools.define_helicity_weights(
                    df, is_z=True
                )
                noiAsPoiHistName = common.hist_name(
                    channel, syst="yieldsTheoryAgnostic"
                )
                logger.debug(
                    f"Creating special histogram '{noiAsPoiHistName}' for theory agnostic to treat POIs as NOIs"
                )
                results.append(
                    df_theory_agnostic.HistoBoost(
                        noiAsPoiHistName,
                        [*axes, *theoryAgnostic_axes],
                        [*cols, *theoryAgnostic_cols, "nominal_weight_helicity"],
                        tensor_axes=[axis_helicity],
                    )
                )

            if args.unfolding and args.poiAsNoi and dataset.group == "Zmumu":
                unfolder_z.add_poi_as_noi_histograms(
                    df, results, axes, cols, channel=channel
                )

        # histograms for corrections/uncertainties for pixel hit multiplicity

        # valid-pixel-hit spectra per muon leg (inputs to make_pixel_corrections.py).
        # first/second are the negative/positive muon; the pixel correction's
        # triggering/nonTriggering slots are filled positionally from first/second
        # (see make_pixel_corrections.py and the note above).
        hNValidPixelHitsFirst = df.HistoBoost(
            f"{channel}_hNValidPixelHitsFirst",
            [axis_eta, axis_pt, axis_charge, axis_nvalidpixel],
            [
                "firstMuons_eta0",
                "firstMuons_pt0",
                "firstMuons_charge0",
                f"firstMuons_{cvhName}NValidPixelHits0",
                "nominal_weight",
            ],
        )
        results.append(hNValidPixelHitsFirst)

        hNValidPixelHitsSecond = df.HistoBoost(
            f"{channel}_hNValidPixelHitsSecond",
            [axis_eta, axis_pt, axis_charge, axis_nvalidpixel],
            [
                "secondMuons_eta0",
                "secondMuons_pt0",
                "secondMuons_charge0",
                f"secondMuons_{cvhName}NValidPixelHits0",
                "nominal_weight",
            ],
        )
        results.append(hNValidPixelHitsSecond)

        if args.makeCSQuantileHists:
            results.append(
                df.HistoBoost(
                    f"{channel}_csQuantiles",
                    [
                        all_axes[o]
                        for o in ["ptll", "absYll", "phiStarll", "cosThetaStarll"]
                    ],
                    ["ptll", "absYll", "phiStarll", "cosThetaStarll"],
                )
            )

        if not args.noAuxiliaryHistograms:
            for obs in [
                ["ptll", "yll"],
                "mll",
                "cosThetaStarll",
                "phiStarll",
                "etaPlus",
                "etaMinus",
                "ptPlus",
                "ptMinus",
            ]:
                if isinstance(obs, str):
                    obs = [obs]
                obs_name = "_".join([channel, *obs])
                obs_axes = [all_axes[o] for o in obs]

                if dataset.is_data:
                    results.append(df.HistoBoost(obs_name, obs_axes, obs))
                else:
                    results.append(
                        df.HistoBoost(obs_name, obs_axes, [*obs, "nominal_weight"])
                    )
                    if isWorZ and not args.onlyMainHistograms:
                        df = systematics.add_theory_hists(
                            results,
                            df,
                            args,
                            dataset.name,
                            corr_helpers,
                            helicity_smoothing_helpers,
                            obs_axes,
                            obs,
                            base_name=obs_name,
                            for_wmass=False,
                        )

        if not args.noAuxiliaryHistograms and isZ:
            # gen level variables
            for obs in auxiliary_gen_axes:
                results.append(
                    df.HistoBoost(
                        f"{channel}_{obs}", [all_axes[obs]], [obs, "nominal_weight"]
                    )
                )
                if not args.onlyMainHistograms:
                    df = systematics.add_theory_hists(
                        results,
                        df,
                        args,
                        dataset.name,
                        corr_helpers,
                        helicity_smoothing_helpers,
                        [all_axes[obs]],
                        [obs],
                        base_name=f"{channel}_{obs}",
                        for_wmass=False,
                    )

        if not dataset.is_data and not skip_aux:
            fold = common.mc_stat_fold_axis_name
            axes_nofold = [a for a in axes if a.name != fold]
            cols_nofold = [c for c in cols if c != fold]
            parmgrad_axes = [*axes_nofold[:-1], axis_corr_eta, axis_corr_phi]
            parmgrad_cols = [*cols_nofold[:-1], "etav", "phiv", "parmgrads_k7"]

            hparmgrads = df.HistoBoost(
                f"{channel}_hparmgrads",
                parmgrad_axes,
                parmgrad_cols,
                tensor_axes=[axis_corr_parms],
            )
            results.append(hparmgrads)

            parmgradres_axes = parmgrad_axes
            parmgradres_cols = [*cols_nofold[:-1], "etav", "phiv", "parmgradsres_k3"]

            hparmgradsres = df.HistoBoost(
                f"{channel}_hparmgradsres",
                parmgradres_axes,
                parmgradres_cols,
                tensor_axes=[axis_res_parms],
            )
            results.append(hparmgradsres)

        if not dataset.is_data and not args.onlyMainHistograms:

            # external SF efficiency uncertainties: reco/tracking only in
            # in-situ mode (ID/HLT/Iso are handled in-situ instead), all steps
            # in T&P mode
            df = systematics.add_muon_efficiency_unc_hists(
                results,
                df,
                muon_efficiency_helper_stat,
                muon_efficiency_helper_syst,
                axes,
                cols,
                what_analysis=thisAnalysis,
                muonCollections=("firstMuons", "secondMuons"),
                base_name=channel,
            )

            for es in common.muonEfficiency_altBkgSyst_effSteps:
                df = systematics.add_muon_efficiency_unc_hists_altBkg(
                    results,
                    df,
                    muon_efficiency_helper_syst_altBkg[es],
                    axes,
                    cols,
                    what_analysis=thisAnalysis,
                    muonCollections=("firstMuons", "secondMuons"),
                    step=es,
                    base_name=channel,
                )

            if muon_insitu_efficiency_helper is not None:
                # in-situ ID/HLT/Iso efficiency: per-category Chebyshev
                # coefficient variations (unconstrained nuisances in the fit)
                df = systematics.add_muon_insitu_efficiency_hists(
                    results,
                    df,
                    muon_insitu_efficiency_helper,
                    axes,
                    cols,
                    category=info.get("category", channel),
                    base_name=channel,
                )

            df = systematics.add_L1Prefire_unc_hists(
                results,
                df,
                axes,
                cols,
                helper_stat=muon_prefiring_helper_stat,
                helper_syst=muon_prefiring_helper_syst,
                base_name=channel,
            )

            if isWorZ:

                df = systematics.add_theory_hists(
                    results,
                    df,
                    args,
                    dataset.name,
                    corr_helpers,
                    helicity_smoothing_helpers,
                    axes,
                    cols,
                    for_wmass=False,
                    base_name=channel,
                )
                df = systematics.add_ps_weight_hists(
                    results, df, df_prefsr, axes, cols, base_name=channel
                )

                reco_sel = "vetoMuonsPre"
                require_prompt = "tau" not in dataset.name
                df = muon_calibration.define_genFiltered_recoMuonSel(
                    df, reco_sel, require_prompt
                )
                reco_sel_GF = muon_calibration.getColName_genFiltered_recoMuonSel(
                    reco_sel, require_prompt
                )
                df = muon_calibration.define_matched_gen_muons_kinematics(
                    df, reco_sel_GF
                )
                df = muon_calibration.calculate_matched_gen_muon_kinematics(
                    df, reco_sel_GF
                )
                df = muon_calibration.define_matched_reco_muon_kinematics(
                    df, reco_sel_GF
                )

                ####################################################
                # nuisances from the muon momemtum scale calibration
                if args.muonCorrData in ["massfit", "lbl_massfit"]:
                    input_kinematics = [
                        f"{reco_sel_GF}_recoPt",
                        f"{reco_sel_GF}_recoEta",
                        f"{reco_sel_GF}_recoCharge",
                        f"{reco_sel_GF}_genPt",
                        f"{reco_sel_GF}_genEta",
                        f"{reco_sel_GF}_genCharge",
                    ]
                    response_weight_col = f"{reco_sel_GF}_response_weight"
                    if diff_weights_helper:
                        df = df.Define(
                            response_weight_col,
                            diff_weights_helper,
                            [*input_kinematics],
                        )

                    # muon scale variation from stats. uncertainty on the jpsi massfit
                    df, _scale_cols = muon_calibration.jpsi_style_cols(
                        df,
                        data_jpsi_crctn_unc_helper,
                        reco_sel_GF,
                        response_weight_col,
                    )
                    df = df.Define(
                        "nominal_muonScaleSyst_responseWeights_tensor",
                        data_jpsi_crctn_unc_helper,
                        [*_scale_cols, "nominal_weight"],
                    )
                    muonScaleSyst_responseWeights = df.HistoBoost(
                        f"{channel}_muonScaleSyst_responseWeights",
                        axes,
                        [*cols, "nominal_muonScaleSyst_responseWeights_tensor"],
                        tensor_axes=data_jpsi_crctn_unc_helper.tensor_axes,
                        storage=hist.storage.Double(),
                    )
                    results.append(muonScaleSyst_responseWeights)

                    df = muon_calibration.add_resolution_uncertainty(
                        df,
                        axes,
                        results,
                        cols,
                        smearing_uncertainty_helper,
                        reco_sel_GF,
                        base_name=channel,
                    )

                    if channel == "nominal" and folded_response_helpers is not None:
                        df = muon_calibration.add_folded_response_hists_dilepton(
                            df,
                            axes,
                            cols,
                            results,
                            folded_response_helpers,
                            reco_sel_GF,
                            pt_range=(args.pt[1], args.pt[2]),
                            mass_range=(mass_min, mass_max),
                            first_muon="firstMuons",
                            second_muon="secondMuons",
                            iso_branch=isoBranch,
                            iso_modes=(
                                (1, 1)
                                if insituMode
                                else (args.muonIsolation[0], args.muonIsolation[1])
                            ),
                            iso_thresh=isoThreshold,
                            base_name=channel,
                        )

                    # pixel multiplicity uncertainties, only for the v9 CVH refit: the v15
                    # track fit fixes the pixel hit multiplicity
                    if args.nanoVersion == "v9":
                        df = muon_calibration.add_pixel_multiplicity_uncertainty(
                            df,
                            axes,
                            results,
                            cols,
                            pixel_multiplicity_cols,
                            pixel_multiplicity_uncertainty_helper,
                            (
                                pixel_multiplicity_uncertainty_helper_stat
                                if args.pixelMultiplicityStat
                                else None
                            ),
                            base_name=channel,
                        )

                    if args.nonClosureScheme in ["A-M-separated", "A-only"]:
                        # add the ad-hoc Z non-closure nuisances from the jpsi massfit to muon scale unc
                        df = df.DefinePerSample("AFlag", "0x01")
                        df, _znc_cols = muon_calibration.jpsi_style_cols(
                            df,
                            z_non_closure_parametrized_helper,
                            reco_sel_GF,
                            response_weight_col,
                        )
                        df = df.Define(
                            "Z_non_closure_parametrized_A",
                            z_non_closure_parametrized_helper,
                            [*_znc_cols, "nominal_weight", "AFlag"],
                        )
                        hist_Z_non_closure_parametrized_A = df.HistoBoost(
                            f"{channel}_Z_non_closure_parametrized_A",
                            axes,
                            [*cols, "Z_non_closure_parametrized_A"],
                            tensor_axes=z_non_closure_parametrized_helper.tensor_axes,
                            storage=hist.storage.Double(),
                        )
                        results.append(hist_Z_non_closure_parametrized_A)

                    if args.nonClosureScheme in [
                        "A-M-separated",
                        "binned-plus-M",
                        "M-only",
                    ]:
                        df = df.DefinePerSample("MFlag", "0x04")
                        df, _znc_cols = muon_calibration.jpsi_style_cols(
                            df,
                            z_non_closure_parametrized_helper,
                            reco_sel_GF,
                            response_weight_col,
                        )
                        df = df.Define(
                            "Z_non_closure_parametrized_M",
                            z_non_closure_parametrized_helper,
                            [*_znc_cols, "nominal_weight", "MFlag"],
                        )
                        hist_Z_non_closure_parametrized_M = df.HistoBoost(
                            f"{channel}_Z_non_closure_parametrized_M",
                            axes,
                            [*cols, "Z_non_closure_parametrized_M"],
                            tensor_axes=z_non_closure_parametrized_helper.tensor_axes,
                            storage=hist.storage.Double(),
                        )
                        results.append(hist_Z_non_closure_parametrized_M)

                    if args.nonClosureScheme == "A-M-combined":
                        df = df.DefinePerSample("AMFlag", "0x01 | 0x04")
                        df, _znc_cols = muon_calibration.jpsi_style_cols(
                            df,
                            z_non_closure_parametrized_helper,
                            reco_sel_GF,
                            response_weight_col,
                        )
                        df = df.Define(
                            "Z_non_closure_parametrized",
                            z_non_closure_parametrized_helper,
                            [*_znc_cols, "nominal_weight", "AMFlag"],
                        )
                        hist_Z_non_closure_parametrized = df.HistoBoost(
                            (
                                f"{channel}_Z_non_closure_parametrized_gaus"
                                if args.muonScaleVariation == "smearingWeightsGaus"
                                else f"{channel}_Z_non_closure_parametrized"
                            ),
                            axes,
                            [*cols, "Z_non_closure_parametrized"],
                            tensor_axes=z_non_closure_parametrized_helper.tensor_axes,
                            storage=hist.storage.Double(),
                        )
                        results.append(hist_Z_non_closure_parametrized)

                    # extra uncertainties from non-closure stats
                    df, _clos_cols = muon_calibration.jpsi_style_cols(
                        df,
                        closure_unc_helper,
                        reco_sel_GF,
                        response_weight_col,
                    )
                    df = df.Define(
                        "muonScaleClosSyst_responseWeights_tensor_splines",
                        closure_unc_helper,
                        [*_clos_cols, "nominal_weight"],
                    )
                    nominal_muonScaleClosSyst_responseWeights = df.HistoBoost(
                        f"{channel}_muonScaleClosSyst_responseWeights",
                        axes,
                        [*cols, "muonScaleClosSyst_responseWeights_tensor_splines"],
                        tensor_axes=closure_unc_helper.tensor_axes,
                        storage=hist.storage.Double(),
                    )
                    results.append(nominal_muonScaleClosSyst_responseWeights)

                    # extra uncertainties for A (fully correlated)
                    df, _closA_cols = muon_calibration.jpsi_style_cols(
                        df,
                        closure_unc_helper_A,
                        reco_sel_GF,
                        response_weight_col,
                    )
                    df = df.Define(
                        "muonScaleClosASyst_responseWeights_tensor_splines",
                        closure_unc_helper_A,
                        [*_closA_cols, "nominal_weight"],
                    )
                    nominal_muonScaleClosASyst_responseWeights = df.HistoBoost(
                        f"{channel}_muonScaleClosASyst_responseWeights",
                        axes,
                        [*cols, "muonScaleClosASyst_responseWeights_tensor_splines"],
                        tensor_axes=closure_unc_helper_A.tensor_axes,
                        storage=hist.storage.Double(),
                    )
                    results.append(nominal_muonScaleClosASyst_responseWeights)

                    # extra uncertainties for M (fully correlated)
                    df, _closM_cols = muon_calibration.jpsi_style_cols(
                        df,
                        closure_unc_helper_M,
                        reco_sel_GF,
                        response_weight_col,
                    )
                    df = df.Define(
                        "muonScaleClosMSyst_responseWeights_tensor_splines",
                        closure_unc_helper_M,
                        [*_closM_cols, "nominal_weight"],
                    )
                    nominal_muonScaleClosMSyst_responseWeights = df.HistoBoost(
                        f"{channel}_muonScaleClosMSyst_responseWeights",
                        axes,
                        [*cols, "muonScaleClosMSyst_responseWeights_tensor_splines"],
                        tensor_axes=closure_unc_helper_M.tensor_axes,
                        storage=hist.storage.Double(),
                    )
                    results.append(nominal_muonScaleClosMSyst_responseWeights)

                ####################################################

                # Don't think it makes sense to apply the mass weights to scale leptons from tau decays
                if not "tau" in dataset.name:
                    systematics.add_muonscale_hist(
                        results,
                        df,
                        args.muonCorrEtaBins,
                        args.muonCorrMag,
                        isW,
                        axes,
                        cols,
                        muon_eta="firstMuons_eta0",
                        base_name=channel,
                    )  ## FIXME: what muon to choose ?

    if hasattr(dataset, "out_of_acceptance"):
        # Rename dataset to not overwrite the original one
        dataset.name = dataset.name + "OOA"

    return results, weightsum


logger.debug(f"Datasets are {[d.name for d in datasets]}")
channels = list(systematics.insitu_category_index)
if fail_mass_axis is not None:
    channels.extend("ss_" + cat for cat in insitu_mass.FAIL_CATEGORIES)

# The mass axis multiplies the size of every efficiency and theory variation.
# With sequential loops hold only one dataset's tensors at a time.
stream = fail_mass_axis is not None and args.sequentialEventLoops
dataset_sets = ([d] for d in reversed(datasets)) if stream else [datasets]
for batch in dataset_sets:
    resultdict = narf.build_and_run(batch[::-1], build_graph)
    if args.singleMuonUpsilonSkim:
        for handle in skim_handles:
            handle.GetValue()
    for channel in channels:
        systematics.normalize_ps_weight_hists(resultdict, base_name=channel)
    if folded_response_helpers is not None:
        muon_calibration.convert_folded_response_hists(
            resultdict, folded_response_helpers, base_names=("nominal",)
        )
    if not args.noScaleToData:
        scale_to_data(resultdict)
        aggregate_groups(batch, resultdict, args.aggregateGroups)
    if args.insituPromptOnlyFails:
        top_names = ["Top"]
        if fail_mass_axis is not None:
            top_names.extend(d.name for d in batch if d.group == "Top")
        insitu_mass.extract_nonprompt_top(resultdict, top_names)
    if fail_mass_axis is not None:
        for dataset in batch:
            if dataset.is_data:
                insitu_mass.add_mass_volumes(
                    resultdict[dataset.name],
                    {"failIso": quantile_helper_failIso, "failHLT": quantile_helper_failHLT},
                )

    outfile = write_analysis_output(
        resultdict, f"{os.path.basename(__file__).replace('py', 'hdf5')}", args,
        name_append=["upsilonUnfolded"] if args.upsilonUnfolded else [],
    )
    if stream:
        args.appendOutputFile = outfile
        del resultdict
