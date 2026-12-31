#!/bin/bash
# On a SubMIT compute node: run inside cmssw-el7. Use build once, then
# run TASK NEVENTS for task 0..27 (four independent replicas, seven pTHat strata).
set -eo pipefail
ups_gen_mode=$1
ups_gen_outdir=$(realpath "$2")
ups_gen_here=$(cd "$(dirname "$0")" && pwd)
ups_gen_release=/cvmfs/cms.cern.ch/slc7_amd64_gcc700/cms/cmssw-patch/CMSSW_10_6_30_patch1
source /cvmfs/cms.cern.ch/cmsset_default.sh
cd "$ups_gen_release/src"
export SCRAM_ARCH=slc7_amd64_gcc700
eval "$(scram runtime -sh)"
ups_gen_pythia_base=$(scram tool info pythia8 | sed -n 's/^PYTHIA8_BASE=//p')
test -d "$ups_gen_pythia_base/include"
cd "$ups_gen_outdir"
if [[ $ups_gen_mode == build ]]; then
    g++ -std=c++14 -O2 -I"$ups_gen_pythia_base/include" "$ups_gen_here/generate_upsilon_prefsr.cc" -L"$ups_gen_pythia_base/lib" -lpythia8 -o generate
else
    edges=(0 8 13 20 30 50 100 -1)
    task=$3
    bin=$((task%7))
    ./generate "$ups_gen_here/upsilon_ul16.cmnd" "gen_${task}.csv.part" "$((872141+task))" "$4" "${edges[bin]}" "${edges[bin+1]}"
    mv "gen_${task}.csv.part" "gen_${task}.csv"
    mv "gen_${task}.csv.part.json" "gen_${task}.csv.json"
fi
