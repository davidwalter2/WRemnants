"""Content/throughput test only. Candidate rows before deduplication and matching."""
import os
import FWCore.ParameterSet.Config as cms
from PhysicsTools.NanoAOD.common_cff import Var
from PhysicsTools.NanoAOD.NanoAODEDMEventContent_cff import NANOAODEventContent

process = cms.Process("PROBES")
process.load("FWCore.MessageService.MessageLogger_cfi")
process.load("Configuration.StandardSequences.Services_cff")
process.options.numberOfThreads = 4
process.options.numberOfStreams = 4
process.options.wantSummary = True
process.maxEvents = cms.untracked.PSet(input=cms.untracked.int32(3000))
process.source = cms.Source("PoolSource", fileNames=cms.untracked.vstring("file:"+os.environ["MINIFILE"]))
process.pfTable = cms.EDProducer("SimplePATCandidateFlatTableProducer",
    src=cms.InputTag("packedPFCandidates"),
    cut=cms.string("charge != 0 && hasTrackDetails && ptTrk > 2.0"),
    name=cms.string("PF"), doc=cms.string("charged candidates with tracks"),
    singleton=cms.bool(False), extension=cms.bool(False),
    variables=cms.PSet(pt=Var("ptTrk",float), eta=Var("etaAtVtx",float),
                       phi=Var("phiAtVtx",float), charge=Var("charge",int),
                       dz=Var("dz(0)",float), hp=Var("trackHighPurity",bool)))
process.lostTable = process.pfTable.clone(name="Lost",src="lostTracks")
process.muTable = cms.EDProducer("SimplePATMuonFlatTableProducer",
    src=cms.InputTag("slimmedMuons"), cut=cms.string(""),
    name=cms.string("Muon"), doc=cms.string("slimmed muons"),
    singleton=cms.bool(False), extension=cms.bool(False),
    variables=cms.PSet(pt=Var("pt",float), eta=Var("eta",float), phi=Var("phi",float),
                       charge=Var("charge",int), looseId=Var("isLooseMuon",bool)))
process.out = cms.OutputModule("NanoAODOutputModule",
    compressionAlgorithm=cms.untracked.string("LZMA"), compressionLevel=cms.untracked.int32(9),
    fileName=cms.untracked.string("file:probe.root"),outputCommands=NANOAODEventContent.outputCommands)
process.p = cms.Path(process.pfTable + process.lostTable + process.muTable)
process.e = cms.EndPath(process.out)
from Configuration.DataProcessing.Utils import addMonitoring
process = addMonitoring(process)
