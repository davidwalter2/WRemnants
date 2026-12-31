# Diagnostic for the 2016 MuOnia menu, appended to the 1 GeV TnP config.
# Bits and track ID are local to this test. Preserve the existing muon bits.
from PhysicsTools.NanoAOD.triggerObjects_cff import mksel
sels = process.triggerObjectTable.selections
sels.UpsilonTrack = cms.PSet(
    doc=cms.string("HLT track in the 2016 muon plus track Upsilon mass filter"),
    id=cms.int32(91), sel=cms.string("type(91)"),
    skipObjectsNotPassingQualityBits=cms.bool(True), qualityBits=cms.VPSet(),
)
for bit, threshold in enumerate(("2", "3p5", "7"), 11):
    filt = f"filter('hltMu7p5Track{threshold}UpsilonTrackMassFiltered')"
    label = f"Mu7p5_Track{threshold}_Upsilon"
    sels.Muon.qualityBits.append(mksel(filt, label + " muon", bit=bit))
    sels.UpsilonTrack.qualityBits.append(mksel(filt, label + " track", bit=bit))
