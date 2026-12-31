"""Selected low-mass DY muon diagnostics, booked beside the nominal histogram.

The input dataframe must already have the nominal W selection and weights. Every
histogram has a weighted and an unweighted (``_raw``) version. No filter is added
to the event denominator. Generator association is deliberately separate from
literal NanoMuon multiplicity; an absent stored match is not proof of a lost or
merged detector track.
"""

from pathlib import Path

import hist

REGIONS = ["Bx: iso<0.15, mT<20", "B: iso<0.15, 20<=mT<40",
           "D: iso<0.15, mT>=40", "Ax: iso>=0.15, mT<20",
           "A: iso>=0.15, 20<=mT<40", "C: iso>=0.15, mT>=40"]
TRUTH_STATUS = ["no selected NanoMuon", "selected muon has no prompt gen match",
                "prompt stable muon count is not two", "prompt pair is not opposite sign",
                "unique pair: direct tag", "unique pair: tag dR<0.1 fallback",
                "unique pair: tag 0.1<=dR<0.3 fallback"]
PARTNER_MATCH = ["no direct or charge-aware geometric match",
                 "unique direct generator index", "multiple direct generator indices",
                 "geometric dR<0.1, relative pT difference<0.5",
                 "geometric dR<0.1, relative pT difference>=0.5",
                 "geometric 0.1<=dR<0.3, relative pT difference<0.5",
                 "geometric 0.1<=dR<0.3, relative pT difference>=0.5"]
CATEGORIES = ["no selected tag truth association", "ambiguous or absent prompt OS pair",
              "multiple direct partner matches", "stored partner passes original veto",
              "stored partner: raw pT>cut and |eta|<cut, fails original veto",
              "stored partner: raw pT<=cut and |eta|<cut",
              "stored partner: raw |eta|>=cut",
              "no stored match: gen pT<3 and |eta|<cut",
              "no stored match: 3<=gen pT<=cut and |eta|<cut",
              "no stored match: gen pT>cut and |eta|<cut",
              "no stored match: gen |eta|>=cut"]
FAILURE_BITS = ["raw pT<=cut (diagnostic)", "corrected pT<=cut", "invalid corrected charge",
                "corrected |eta|>=cut", "fails loose ID", "|dxyBS|>=cut",
                "not global (diagnostic for tracker-or-global veto)", "not high purity",
                "standalone pT<=cut", "too few standalone hits",
                "standalone/corrected dR>=0.3", "fails configured reconstruction category"]
OBJECT_CATEGORIES = ["exactly one stored NanoMuon", "extra stored muon in raw pT/eta acceptance",
                     "extra stored muons all outside raw pT/eta acceptance"]
PARTNER_PT_EDGES = [0, .5, 1, 2, 3, 5, 8, 10, 15, 20, 30, 50, 100, 200, 1000]
PAIR_DR_EDGES = [0, .01, .02, .05, .1, .2, .3, .5, 1, 2, 5, 10]
PARTNER_ETA_EDGES = [-10, -5, -3, -2.4, -2, -1.5, -1, -.5, 0,
                     .5, 1, 1.5, 2, 2.4, 3, 5, 10]

# Keep lazy Snapshot actions alive until the histogram event loop executes.
_SNAPSHOTS = []
_DECLARED = False
_PREFIX = "lmdy_"

_INPUTS = [
    "goodMuons", "Muon_pt", "Muon_eta", "Muon_phi", "Muon_charge",
    "Muon_correctedPt", "Muon_correctedEta", "Muon_correctedPhi", "Muon_correctedCharge",
    "Muon_genPartIdx", "Muon_looseId", "Muon_isGlobal", "Muon_isTracker",
    "Muon_isPFcand", "Muon_highPurity", "Muon_dxybs", "Muon_standalonePt",
    "Muon_standaloneEta", "Muon_standalonePhi", "Muon_standaloneNumberOfValidHits",
    "vetoMuonsPre2", "lmdy_recoCategory", "GenPart_pt", "GenPart_eta", "GenPart_phi",
    "GenPart_pdgId", "GenPart_status", "GenPart_statusFlags", "lmdy_leakIndex",
]

_FIELDS = """
selectedIndex nSelected nMuon nExtra nExtraTracker nExtraGlobal nExtraPF
nExtraRawInAcc nExtraRawOutEta nExtraRawLowPt objectCategory
nExtraDR01 nExtraDR03 nClosebyOS nClosebySS nClosebyOSPartnerDirect nClosebyOSOther
nPromptMuon tagGenIndex partnerGenIndex truthStatus tagMatch tagChargeFlip
directCount directIndex candidateIndex geoIndex nearestAnyIndex geoCount01 geoCount03
partnerMatch candidateChargeFlip nearestAnyChargeFlip directCategory candidateCategory
candidatePassVeto failureMask cvhLeak cvhLeakIndex candidateIsCvhLeak
failRawPt failCorrectedPt failCorrectedCharge failCorrectedEta failLooseId failDxy
failGlobal failHighPurity failStaPt failStaHits failStaDR failRecoCategory
partnerPt partnerEta pairDR genPairMass tagGenPt tagRecoPtOverGen
candidatePt candidateCorrectedPt candidateStaPt candidateEta candidateDR candidateRelPt
geoDR geoRelPt nearestAnyDR closebyOSMinMass closebyOSMinDR
""".split()


def book_reco_diagnostics(df, results, args):
    """Book small scalar diagnostics without changing the nominal event selection."""
    import ROOT
    from wremnants.utilities import common

    global _DECLARED
    if not _DECLARED:
        header = Path(__file__).with_suffix(".hpp")
        if not ROOT.gInterpreter.Declare(f'#include "{header}"'):
            raise RuntimeError(f"Could not compile low-mass DY diagnostic helper {header}")
        _DECLARED = True

    existing = {str(c) for c in df.GetColumnNames()}
    required = set(_INPUTS) - {"lmdy_leakIndex", "lmdy_recoCategory"}
    missing = required - existing
    if missing:
        raise ValueError(f"Low-mass DY diagnostics require columns: {sorted(missing)}")
    reco_category = "Muon_isGoodGlobal"
    if getattr(args, "useGlobalOrTrackerVeto", False):
        reco_category += " || Muon_isGoodTracker"
    df = df.Define("lmdy_recoCategory", reco_category)
    df = df.Define("lmdy_leakIndex", "int(cvhVetoLeak_index)" if "cvhVetoLeak_index" in existing else "int(-1)")
    dxy = args.dxybsVeto if args.dxybsVeto > 0 else args.dxybs
    cfg = (f"wrem::lowmass_dy::Config{{{float(args.vetoRecoPt)}, {float(args.vetoRecoStaPt)}, "
           f"{float(args.vetoRecoEta)}, {float(dxy)}, {int(common.muonEfficiency_standaloneNumberOfValidHits)}}}")
    df = df.Define("lmdy_result", f"wrem::lowmass_dy::analyze(std::tie({', '.join(_INPUTS)}), {cfg})")
    df = df.Define("lmdy_region", "int(goodMuons_relIso0 >= 0.15)*3 + (transverseMass < 20. ? 0 : (transverseMass < 40. ? 1 : 2))")
    for field in _FIELDS:
        df = df.Define(_PREFIX + field, f"lmdy_result.{field}")

    region = hist.axis.Integer(0, 6, name="region", flow=False)
    category = hist.axis.Integer(0, len(CATEGORIES), name="category", flow=False)
    match = hist.axis.Integer(0, len(PARTNER_MATCH), name="match", flow=False)
    truth = hist.axis.Integer(0, len(TRUTH_STATUS), name="truth", flow=False)
    boolean = hist.axis.Integer(0, 2, name="flag", flow=False)
    pt = hist.axis.Variable(PARTNER_PT_EDGES, name="partner_pt")
    eta = hist.axis.Variable(PARTNER_ETA_EDGES, name="partner_eta")
    dr = hist.axis.Variable(PAIR_DR_EDGES, name="pair_dr")
    count = hist.axis.Integer(0, 13, name="count")
    relpt = hist.axis.Variable([0, .05, .1, .2, .3, .5, 1, 2, 5, 10, 100], name="relative_pt_difference")

    def book(name, axes=(), fields=(), node=None):
        node = df if node is None else node
        columns = ["lmdy_region", *[_PREFIX + c for c in fields]]
        axes = [region, *axes]
        for suffix, weight in (("", ["nominal_weight"]), ("_raw", [])):
            results.append(node.HistoBoost("reco_" + name + suffix, axes, columns + weight,
                                          storage=hist.storage.Weight()))

    book("events")
    book("truth_status", [truth], ["truthStatus"])
    book("direct_category", [category], ["directCategory"])
    book("candidate_category", [category, match], ["candidateCategory", "partnerMatch"])
    book("partner_match", [match], ["partnerMatch"])
    book("category_cvh_leak", [category, boolean], ["directCategory", "cvhLeak"])
    book("object_category", [hist.axis.Integer(0, 3, name="object_category", flow=False), boolean],
         ["objectCategory", "cvhLeak"])
    book("partner_pt", [pt, category], ["partnerPt", "directCategory"])
    book("partner_eta", [eta, category], ["partnerEta", "directCategory"])
    book("pair_dr", [dr, category], ["pairDR", "directCategory"])
    book("partner_pt_pair_dr", [pt, dr, match], ["partnerPt", "pairDR", "partnerMatch"])
    book("partner_eta_pair_dr", [eta, dr, match], ["partnerEta", "pairDR", "partnerMatch"])
    one_muon = df.Filter("lmdy_nMuon == 1", "lowmassDiagnosticExactlyOneStoredMuon")
    book("oneMuon_events", node=one_muon)
    book("oneMuon_direct_category", [category], ["directCategory"], node=one_muon)
    book("oneMuon_partner_pt", [pt], ["partnerPt"], node=one_muon)
    book("oneMuon_partner_eta", [eta], ["partnerEta"], node=one_muon)
    book("oneMuon_pair_dr", [dr], ["pairDR"], node=one_muon)
    book("gen_pair_mass", [hist.axis.Regular(100, 0, 20, name="mass"), truth], ["genPairMass", "truthStatus"])
    book("tag_response_pair_dr", [hist.axis.Variable([0, .5, .8, 1, 1.2, 1.5, 2, 3, 5, 10], name="tag_response"), dr],
         ["tagRecoPtOverGen", "pairDR"])
    for field in ["nSelected", "nMuon", "nExtra", "nExtraTracker", "nExtraGlobal", "nExtraPF",
                  "nExtraRawInAcc", "nExtraRawOutEta", "nExtraRawLowPt",
                  "nExtraDR01", "nExtraDR03", "nClosebyOS", "nClosebySS", "nPromptMuon"]:
        book(field, [count, boolean], [field, "cvhLeak"])

    resolved = df.Filter("lmdy_partnerGenIndex >= 0", "lowmassDiagnosticTruthPair")
    for threshold in (3, 15):
        accepted = resolved.Filter(
            f"lmdy_partnerPt > {threshold}. && std::abs(lmdy_partnerEta) < {float(args.vetoRecoEta)}",
            f"lowmassDiagnosticPartnerPt{threshold}Accepted",
        )
        book(f"pair_dr_pt{threshold}_accepted", [dr, match], ["pairDR", "partnerMatch"], node=accepted)
    for field in ["directCount", "geoCount01", "geoCount03", "nClosebyOSPartnerDirect", "nClosebyOSOther"]:
        book(field, [count], [field], node=resolved)
    book("matching_audit", [hist.axis.Variable(PAIR_DR_EDGES, name="match_dr"), relpt, match],
         ["candidateDR", "candidateRelPt", "partnerMatch"], node=resolved)
    book("geometric_audit", [hist.axis.Variable(PAIR_DR_EDGES, name="match_dr"), relpt, match],
         ["geoDR", "geoRelPt", "partnerMatch"], node=resolved)
    book("nearest_any_charge", [hist.axis.Variable(PAIR_DR_EDGES, name="match_dr"), boolean, match],
         ["nearestAnyDR", "nearestAnyChargeFlip", "partnerMatch"], node=resolved)
    book("tag_charge_flip", [boolean, truth], ["tagChargeFlip", "truthStatus"], node=resolved)
    candidate = df.Filter("lmdy_candidateIndex >= 0", "lowmassDiagnosticStoredCandidate")
    book("candidate_charge_flip", [boolean, match], ["candidateChargeFlip", "partnerMatch"], node=candidate)
    book("candidate_cvh_leak", [boolean, match], ["candidateIsCvhLeak", "partnerMatch"], node=candidate)
    book("candidate_pass_veto", [boolean, match], ["candidatePassVeto", "partnerMatch"], node=candidate)
    book("veto_failure_mask", [hist.axis.Integer(0, 4096, name="failure_mask", flow=False), match],
         ["failureMask", "partnerMatch"], node=candidate)
    direct_accepted = candidate.Filter(
        f"lmdy_directCount == 1 && lmdy_candidatePt > {float(args.vetoRecoPt)} "
        f"&& std::abs(lmdy_candidateEta) < {float(args.vetoRecoEta)}",
        "lowmassDiagnosticDirectPartnerRawAcceptance",
    )
    direct_accepted_failed = direct_accepted.Filter(
        "lmdy_candidatePassVeto == 0", "lowmassDiagnosticDirectPartnerFailsVeto"
    )
    for name, node in (("veto_failure_mask_in_acceptance", direct_accepted),
                       ("veto_failure_mask_in_acceptance_failed", direct_accepted_failed)):
        book(name, [hist.axis.Integer(0, 4096, name="failure_mask", flow=False), match],
             ["failureMask", "partnerMatch"], node=node)
    for field in ["candidatePt", "candidateCorrectedPt", "candidateStaPt"]:
        book(field, [hist.axis.Variable(PARTNER_PT_EDGES, name="reco_pt"), match], [field, "partnerMatch"], node=candidate)
    for field in ["failRawPt", "failCorrectedPt", "failCorrectedCharge", "failCorrectedEta", "failLooseId", "failDxy",
                  "failGlobal", "failHighPurity", "failStaPt", "failStaHits", "failStaDR", "failRecoCategory"]:
        book(field, [boolean, match], [field, "partnerMatch"], node=candidate)
    closeby = df.Filter("lmdy_nClosebyOS > 0", "lowmassDiagnosticClosebyOS")
    book("closeby_os_mass", [hist.axis.Regular(120, 0, 12, name="mass")], ["closebyOSMinMass"], node=closeby)
    book("closeby_os_dr", [hist.axis.Variable(PAIR_DR_EDGES, name="reco_pair_dr")], ["closebyOSMinDR"], node=closeby)

    snapshot = getattr(args, "lowMassMuonRecoSnapshot", "")
    if snapshot:
        path = Path(snapshot).expanduser()
        if path.exists():
            raise FileExistsError(f"Diagnostic snapshot already exists: {path}")
        path.parent.mkdir(parents=True, exist_ok=True)
        options = ROOT.RDF.RSnapshotOptions()
        options.fLazy = True
        columns = ["run", "luminosityBlock", "event", "nominal_weight", "transverseMass", "goodMuons_relIso0",
                   "goodMuons_pt0", "goodMuons_eta0", "lmdy_region", *[_PREFIX + f for f in _FIELDS],
                   *[c for c in _INPUTS if c.startswith("Muon_") or c.startswith("GenPart_")],
                   "GenPart_genPartIdxMother", "goodMuons", "vetoMuons"]
        columns = list(dict.fromkeys(columns))
        available = {str(c) for c in df.GetColumnNames()}
        columns = [c for c in columns if c in available]
        snapshot_df = df
        snapshot_filter = getattr(args, "lowMassMuonRecoSnapshotFilter", "")
        if snapshot_filter:
            snapshot_df = snapshot_df.Filter(snapshot_filter, "lowmassDiagnosticSnapshotOnly")
        _SNAPSHOTS.append(snapshot_df.Snapshot("Events", str(path), columns, options))

    return df
