#!/bin/bash
# Run in a small Slurm allocation with x86-64-v3 support.
set -e
base=/work/submit/david_w/ZMass/tnp_261222
source /cvmfs/cms.cern.ch/cmsset_default.sh
export SCRAM_ARCH=el9_amd64_gcc13
mkdir -p "$base/test"
cd "$base/test"
test -d CMSSW_16_0_11 || scramv1 project CMSSW_16_0_11
cd CMSSW_16_0_11/src
d=PhysicsTools/TnPTest/plugins
mkdir -p "$d"
f=TnPImpactParameterProducer.cc
test -L "$d/$f" || ln -s "$base/CMSSW_16_0_11/src/PhysicsTools/NanoAOD/plugins/$f" "$d/$f"
cat > "$d/BuildFile.xml" <<'XML'
<library file="*.cc" name="PhysicsToolsTnPTestPlugins">
  <use name="FWCore/Framework"/>
  <use name="FWCore/ParameterSet"/>
  <use name="FWCore/Utilities"/>
  <use name="DataFormats/BeamSpot"/>
  <use name="DataFormats/Common"/>
  <use name="DataFormats/VertexReco"/>
  <use name="DataFormats/TrackReco"/>
  <use name="DataFormats/PatCandidates"/>
  <flags EDM_PLUGIN="1"/>
</library>
XML
eval "$(scramv1 runtime -sh)"
scram b -j 2
edmPluginHelp -p TnPTrackImpactParameterProducer
